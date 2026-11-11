//! Implicit time integration and steady state (spec 02 §3).
//!
//! Variable-step BDF2 on `y' = f(y)`:
//! ```text
//! ω = Δt_n/Δt_{n−1}
//! [(1+2ω)/(1+ω)] yⁿ⁺¹ − (1+ω) yⁿ + [ω²/(1+ω)] yⁿ⁻¹ = Δt_n f(yⁿ⁺¹)
//! ```
//! (first step backward Euler), solved by Newton with a sparse Jacobian from
//! colored finite differences and `faer` sparse LU. Closed branches are
//! algebraic rows `ṁ = 0`.
//!
//! Steady state: pseudo-transient continuation with backward Euler and
//! `Δt_{k+1} = Δt_k ‖R_{k−1}‖/‖R_k‖`, then pure Newton once `‖R‖` has
//! dropped by 1e-3.

use std::collections::BTreeSet;

use faer::linalg::solvers::SolveCore;
use faer::sparse::linalg::solvers::{Lu, SymbolicLu};
use faer::sparse::{Pair, SparseColMat, SymbolicSparseColMat};
use faer::{Conj, Mat};

use crate::net::{End, Link, Network, NodeKind};
use crate::rhs::{Ctx, Work};
use crate::{NetError, Result};

/// Newton convergence `‖Δy/y_scale‖∞` (spec 02 §3).
pub const NEWTON_TOL: f64 = 1e-8;
/// Maximum Newton iterations per step (spec 02 §3).
pub const NEWTON_MAX_ITER: usize = 12;

/// Sparse finite-difference Jacobian of `f` with a fixed pattern.
pub struct SparseJac {
    n: usize,
    /// Per column: `(row, index into the value array)`.
    col_rows: Vec<Vec<(usize, usize)>>,
    /// Per row: `(col, index)`.
    row_cols: Vec<Vec<(usize, usize)>>,
    colors: Vec<Vec<usize>>,
    symbolic: SymbolicSparseColMat<usize>,
    argsort: faer::sparse::Argsort<usize>,
    sym_lu: SymbolicLu<usize>,
    /// `∂f/∂y` values.
    jf: Vec<f64>,
    m: Vec<f64>,
    lu: Option<Lu<usize, f64>>,
    ypert: Vec<f64>,
    fpert: Vec<f64>,
    /// Number of `f` evaluations spent on Jacobians.
    pub n_evals: u64,
    pub n_factorizations: u64,
}

impl Network {
    /// State variables of the objects near a link (for the sparsity pattern).
    fn link_vars(&self, link: Link, out: &mut BTreeSet<usize>) {
        match link {
            Link::PipeEnd { pipe, end } => {
                let p = &self.pipes[pipe];
                let cells: Vec<usize> = match end {
                    End::A => (0..p.n.min(2)).collect(),
                    End::B => (p.n.saturating_sub(2)..p.n).collect(),
                };
                for i in cells {
                    out.extend(p.off + 3 * i..p.off + 3 * i + 3);
                }
            }
            Link::Node { node, .. } => {
                let n = &self.nodes[node];
                out.extend(n.off..n.off + n.n_states());
            }
            Link::Branch { branch, .. } => {
                let b = &self.branches[branch];
                out.insert(b.off);
                for s in b.sides {
                    if let Link::Node { node, .. } = s {
                        let n = &self.nodes[node];
                        out.extend(n.off..n.off + n.n_states());
                    } else {
                        self.link_vars(s, out);
                    }
                }
            }
            Link::Unset => {}
        }
    }

    /// Rows → columns of `∂f/∂y`.
    pub fn sparsity(&self) -> Vec<BTreeSet<usize>> {
        let mut rows = vec![BTreeSet::new(); self.n_state];
        for p in &self.pipes {
            for i in 0..p.n {
                let mut cols = BTreeSet::new();
                let lo = i.saturating_sub(2);
                let hi = (i + 2).min(p.n - 1);
                cols.extend(p.off + 3 * lo..p.off + 3 * hi + 3);
                if i <= 1 {
                    self.link_vars(p.ends[0], &mut cols);
                }
                if i + 2 >= p.n {
                    self.link_vars(p.ends[1], &mut cols);
                }
                for v in 0..3 {
                    rows[p.off + 3 * i + v] = cols.clone();
                }
            }
        }
        for n in &self.nodes {
            if n.n_states() == 0 {
                continue;
            }
            let mut cols: BTreeSet<usize> = (n.off..n.off + n.n_states()).collect();
            for &(_, l) in &n.links {
                self.link_vars(l, &mut cols);
            }
            for v in 0..n.n_states() {
                rows[n.off + v] = cols.clone();
            }
        }
        for b in &self.branches {
            let mut cols = BTreeSet::from([b.off]);
            for s in b.sides {
                self.link_vars(s, &mut cols);
            }
            rows[b.off] = cols;
        }
        for (r, cols) in rows.iter_mut().enumerate() {
            cols.insert(r);
        }
        rows
    }
}

impl SparseJac {
    pub fn new(net: &Network) -> Result<Self> {
        let n = net.n_state;
        let rows = net.sparsity();
        let mut cols_of: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (r, cs) in rows.iter().enumerate() {
            for &c in cs {
                cols_of[c].push(r);
            }
        }
        let mut pairs = Vec::new();
        let mut col_rows = vec![Vec::new(); n];
        let mut row_cols = vec![Vec::new(); n];
        for (c, rs) in cols_of.iter().enumerate() {
            for &r in rs {
                col_rows[c].push((r, pairs.len()));
                row_cols[r].push((c, pairs.len()));
                pairs.push(Pair::new(r, c));
            }
        }
        // greedy distance-2 coloring: columns sharing a row get different colors
        let mut color = vec![usize::MAX; n];
        let mut colors: Vec<Vec<usize>> = Vec::new();
        let mut forbidden: Vec<usize> = Vec::new();
        for c in 0..n {
            forbidden.clear();
            for &(r, _) in &col_rows[c] {
                for &(c2, _) in &row_cols[r] {
                    if color[c2] != usize::MAX {
                        forbidden.push(color[c2]);
                    }
                }
            }
            forbidden.sort_unstable();
            forbidden.dedup();
            let mut k = 0;
            for &f in &forbidden {
                if f == k {
                    k += 1;
                } else if f > k {
                    break;
                }
            }
            color[c] = k;
            if k == colors.len() {
                colors.push(Vec::new());
            }
            colors[k].push(c);
        }
        let (symbolic, argsort) = SymbolicSparseColMat::<usize>::try_new_from_indices(n, n, &pairs)
            .map_err(|e| NetError::Solver(format!("sparse pattern: {e:?}")))?;
        let sym_lu = SymbolicLu::try_new(symbolic.as_ref())
            .map_err(|e| NetError::Solver(format!("symbolic LU: {e:?}")))?;
        let nnz = pairs.len();
        Ok(Self {
            n,
            col_rows,
            row_cols,
            colors,
            symbolic,
            argsort,
            sym_lu,
            jf: vec![0.0; nnz],
            m: vec![0.0; nnz],
            lu: None,
            ypert: vec![0.0; n],
            fpert: vec![0.0; n],
            n_evals: 0,
            n_factorizations: 0,
        })
    }

    pub fn n_colors(&self) -> usize {
        self.colors.len()
    }

    /// `∂f/∂y` at `y` by colored forward differences; `f0 = f(y)`.
    pub fn evaluate(
        &mut self,
        net: &Network,
        ctx: &Ctx,
        y: &[f64],
        f0: &[f64],
        scales: &[f64],
        ws: &mut Work,
    ) -> Result<()> {
        for k in 0..self.colors.len() {
            self.ypert.copy_from_slice(y);
            for &c in &self.colors[k] {
                let h0 = 1.49e-8 * scales[c].max(y[c].abs());
                self.ypert[c] = y[c] + h0;
            }
            net.rhs(ctx, &self.ypert, &mut self.fpert, ws)?;
            self.n_evals += 1;
            for &c in &self.colors[k] {
                let h = self.ypert[c] - y[c];
                for &(r, idx) in &self.col_rows[c] {
                    self.jf[idx] = (self.fpert[r] - f0[r]) / h;
                }
            }
        }
        Ok(())
    }

    /// Factor `M = (a0/Δt) I − ∂f/∂y` (`inv_dt_a0 = a0/Δt`, 0 for pure Newton),
    /// with rows in `alg` replaced by identity rows, in scaled variables
    /// `M̃ = S⁻¹ M S` (`S = diag(scales)`).
    pub fn factor(&mut self, inv_dt_a0: f64, alg: &[bool], scales: &[f64]) -> Result<()> {
        for r in 0..self.n {
            for &(c, idx) in &self.row_cols[r] {
                let v = if alg[r] {
                    if c == r {
                        1.0
                    } else {
                        0.0
                    }
                } else {
                    let d = if c == r { inv_dt_a0 } else { 0.0 };
                    (d - self.jf[idx]) * scales[c] / scales[r]
                };
                self.m[idx] = v;
            }
        }
        let mat = SparseColMat::<usize, f64>::new_from_argsort(
            self.symbolic.clone(),
            &self.argsort,
            &self.m,
        )
        .map_err(|e| NetError::Solver(format!("sparse matrix: {e:?}")))?;
        self.lu = Some(
            Lu::try_new_with_symbolic(self.sym_lu.clone(), mat.as_ref())
                .map_err(|e| NetError::Solver(format!("sparse LU: {e:?}")))?,
        );
        self.n_factorizations += 1;
        Ok(())
    }

    /// Solve `M Δ = rhs` (unscaled `rhs`, unscaled result) with the last factorization.
    pub fn solve(&self, rhs: &[f64], scales: &[f64], out: &mut [f64]) -> Result<()> {
        let lu = self
            .lu
            .as_ref()
            .ok_or_else(|| NetError::Solver("no factorization".into()))?;
        let mut b = Mat::<f64>::from_fn(self.n, 1, |i, _| rhs[i] / scales[i]);
        lu.solve_in_place_with_conj(Conj::No, b.as_mut());
        for i in 0..self.n {
            out[i] = b[(i, 0)] * scales[i];
            if !out[i].is_finite() {
                return Err(NetError::Solver(
                    "linear solve produced a non-finite value".into(),
                ));
            }
        }
        Ok(())
    }
}

/// Rows of closed branches (algebraic `ṁ = 0`) for strokes `x`.
pub fn algebraic_rows(net: &Network, x: &[f64]) -> Vec<bool> {
    let mut alg = vec![false; net.n_state];
    for (b, br) in net.branches.iter().enumerate() {
        let capped = br.sides.iter().any(|s| {
            matches!(s, Link::Node { node, .. } if matches!(net.nodes[*node].kind, NodeKind::Cap))
        });
        if !(br.cda(x[b]) > 0.0) || capped {
            alg[br.off] = true;
        }
    }
    alg
}

/// Outcome of one implicit step attempt.
#[derive(Debug)]
pub enum StepOutcome {
    Converged { iterations: usize },
    Failed(String),
}

/// Variable-step BDF2 state.
pub struct Bdf2 {
    pub jac: SparseJac,
    /// `(yⁿ⁻¹, Δt_{n−1})` of the previous accepted step; `None`: next step is backward Euler.
    pub history: Option<(Vec<f64>, f64)>,
    f: Vec<f64>,
    g: Vec<f64>,
    dy: Vec<f64>,
    pub newton_iterations: u64,
}

impl Bdf2 {
    pub fn new(net: &Network) -> Result<Self> {
        let n = net.n_state;
        Ok(Self {
            jac: SparseJac::new(net)?,
            history: None,
            f: vec![0.0; n],
            g: vec![0.0; n],
            dy: vec![0.0; n],
            newton_iterations: 0,
        })
    }

    /// BDF coefficients `(a0, a1, a2)` for a step `dt`.
    pub fn coefficients(&self, dt: f64) -> (f64, f64, f64) {
        match &self.history {
            Some((_, dtm1)) => {
                let w = dt / dtm1;
                ((1.0 + 2.0 * w) / (1.0 + w), 1.0 + w, w * w / (1.0 + w))
            }
            None => (1.0, 1.0, 0.0),
        }
    }

    /// Solve one step: `y` holds the predictor on entry and the solution on
    /// success. `ctx` is evaluated at the end of the step.
    pub fn solve_step(
        &mut self,
        net: &Network,
        ctx: &Ctx,
        dt: f64,
        y_n: &[f64],
        y: &mut [f64],
        scales: &[f64],
        ws: &mut Work,
    ) -> Result<StepOutcome> {
        let n = y.len();
        let (a0, a1, a2) = self.coefficients(dt);
        let alg = algebraic_rows(net, ctx.x);
        for r in 0..n {
            if alg[r] {
                y[r] = 0.0;
            }
        }
        let mut prev_conv = f64::INFINITY;
        let mut need_jac = true;
        for it in 0..NEWTON_MAX_ITER {
            if let Err(e) = net.rhs(ctx, y, &mut self.f, ws) {
                return Ok(StepOutcome::Failed(e.to_string()));
            }
            for r in 0..n {
                self.g[r] = if alg[r] {
                    y[r]
                } else {
                    let hist = self.history.as_ref().map_or(0.0, |(ym1, _)| a2 * ym1[r]);
                    (a0 * y[r] - a1 * y_n[r] + hist) / dt - self.f[r]
                };
                self.g[r] = -self.g[r];
            }
            if need_jac {
                if let Err(e) = self.jac.evaluate(net, ctx, y, &self.f, scales, ws) {
                    return Ok(StepOutcome::Failed(e.to_string()));
                }
                self.jac.factor(a0 / dt, &alg, scales)?;
                need_jac = false;
                // restore ws to the unperturbed evaluation
                net.rhs(ctx, y, &mut self.f, ws)?;
            }
            if let Err(e) = self.jac.solve(&self.g, scales, &mut self.dy) {
                return Ok(StepOutcome::Failed(e.to_string()));
            }
            let mut conv: f64 = 0.0;
            for r in 0..n {
                y[r] += self.dy[r];
                conv = conv.max(self.dy[r].abs() / scales[r]);
            }
            self.newton_iterations += 1;
            if !conv.is_finite() {
                return Ok(StepOutcome::Failed(
                    "Newton diverged (non-finite update)".into(),
                ));
            }
            if conv < NEWTON_TOL {
                // leave ws consistent with the converged state
                if let Err(e) = net.rhs(ctx, y, &mut self.f, ws) {
                    return Ok(StepOutcome::Failed(e.to_string()));
                }
                return Ok(StepOutcome::Converged { iterations: it + 1 });
            }
            if conv > 0.5 * prev_conv {
                need_jac = true;
            }
            prev_conv = conv;
        }
        Ok(StepOutcome::Failed(format!(
            "Newton did not converge in {NEWTON_MAX_ITER} iterations"
        )))
    }
}

/// Steady-state solve report.
#[derive(Clone, Debug, Default)]
pub struct SteadyReport {
    pub iterations: usize,
    /// Scaled residual norm per iteration.
    pub residuals: Vec<f64>,
    pub converged: bool,
}

/// Pseudo-transient continuation to steady state. `ctx` should have
/// `freeze_tanks` set; `dt0` is the first pseudo step.
pub fn steady(
    net: &Network,
    ctx: &Ctx,
    y: &mut [f64],
    dt0: f64,
    max_iter: usize,
    ws: &mut Work,
) -> Result<SteadyReport> {
    let n = y.len();
    let mut jac = SparseJac::new(net)?;
    let alg = algebraic_rows(net, ctx.x);
    let mut f = vec![0.0; n];
    let mut dy = vec![0.0; n];
    let mut y_old = y.to_vec();
    let mut report = SteadyReport::default();
    let mut dt = dt0;
    let mut newton = false;
    for r in 0..n {
        if alg[r] {
            y[r] = 0.0;
        }
    }
    // residual norm, made dimensionless with the first pseudo step
    let norm = |f: &[f64], scales: &[f64]| -> f64 {
        (0..n)
            .filter(|&r| !alg[r])
            .map(|r| (f[r] * dt0 / scales[r]).powi(2))
            .sum::<f64>()
            .sqrt()
    };
    net.rhs(ctx, y, &mut f, ws)?;
    let mut scales = net.scales(y);
    let mut res = norm(&f, &scales);
    report.residuals.push(res);
    let r0 = res;
    for k in 0..max_iter {
        report.iterations = k + 1;
        jac.evaluate(net, ctx, y, &f, &scales, ws)?;
        jac.factor(if newton { 0.0 } else { 1.0 / dt }, &alg, &scales)?;
        net.rhs(ctx, y, &mut f, ws)?;
        let rhs: Vec<f64> = (0..n).map(|r| if alg[r] { -y[r] } else { f[r] }).collect();
        y_old.copy_from_slice(y);
        if jac.solve(&rhs, &scales, &mut dy).is_err() {
            newton = false;
            dt *= STEADY_SHRINK;
            continue;
        }
        let mut conv: f64 = 0.0;
        for r in 0..n {
            y[r] += dy[r];
            conv = conv.max(dy[r].abs() / scales[r]);
        }
        let new_res = match net.rhs(ctx, y, &mut f, ws) {
            Ok(()) => norm(&f, &net.scales(y)),
            Err(_) => f64::NAN,
        };
        // a step that leaves the property range or multiplies the residual is
        // rejected and retried with a smaller pseudo step
        if !(new_res <= STEADY_REJECT * res) {
            y.copy_from_slice(&y_old);
            net.rhs(ctx, y, &mut f, ws)?;
            newton = false;
            dt *= STEADY_SHRINK;
            continue;
        }
        report.residuals.push(new_res);
        scales = net.scales(y);
        if newton && (conv < 1e-10 || new_res < 1e-14 * r0) {
            report.converged = true;
            break;
        }
        if !newton {
            // switched evolution relaxation, Δt_{k+1} = Δt_k ‖R_{k−1}‖/‖R_k‖ (spec 02 §3)
            let mut fac = (res / new_res).clamp(STEADY_SHRINK, STEADY_GROWTH);
            if new_res <= res {
                // SER stalls when a slow mode dominates the residual
                fac = fac.max(STEADY_MIN_GROWTH);
            }
            dt *= fac;
            if new_res < 1e-3 * r0 {
                newton = true;
            }
        }
        res = new_res;
    }
    Ok(report)
}

/// Pseudo-step safeguards of the steady solver: the SER ratio is clamped to
/// `[STEADY_SHRINK, STEADY_GROWTH]` per iteration, at least `STEADY_MIN_GROWTH`
/// when the residual did not rise, and a step that raises the residual by more
/// than `STEADY_REJECT` is rejected (ERRATA E-020).
pub const STEADY_GROWTH: f64 = 4.0;
/// Minimum growth of the pseudo step after a step that did not raise the residual.
pub const STEADY_MIN_GROWTH: f64 = 2.0;
pub const STEADY_SHRINK: f64 = 0.25;
pub const STEADY_REJECT: f64 = 10.0;
