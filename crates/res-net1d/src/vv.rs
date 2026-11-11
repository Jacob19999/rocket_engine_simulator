//! Phase 1 verification cases V1–V6 (spec 09 §1). Each case builds its
//! network, runs it, compares with its reference and returns a report.
//! Inputs and references are described in `cases/vv/<id>/case.md`.

use std::path::Path;
use std::sync::Arc;

use res_props::{Fluid, FluidLibrary, IdealGas};
use res_valve::actuator::{defaults, Model, Pneumatic, Servo};
use res_valve::restriction::{hem_flux, Law, RestrictionOpts};
use res_valve::{Actuator, Characteristic, Inputs};

use crate::net::{
    Branch, BranchKind, End, Network, NodeKind, NodePort, Pipe, PipeSpec, Side, Tank,
};
use crate::sim::{Mode, Sim, SolverOptions};
use crate::{NetError, Result};

#[derive(Clone, Debug)]
pub struct Check {
    pub name: String,
    pub value: f64,
    pub limit: f64,
    pub pass: bool,
    pub detail: String,
}

#[derive(Clone, Debug)]
pub struct CaseReport {
    pub id: String,
    pub title: String,
    pub checks: Vec<Check>,
    /// Extra markdown (tables) for the record.
    pub notes: Vec<String>,
}

impl CaseReport {
    fn new(id: &str, title: &str) -> Self {
        Self {
            id: id.into(),
            title: title.into(),
            checks: Vec::new(),
            notes: Vec::new(),
        }
    }

    /// `value ≤ limit` passes.
    fn check(&mut self, name: &str, value: f64, limit: f64, detail: String) {
        self.checks.push(Check {
            name: name.into(),
            value,
            limit,
            pass: value <= limit,
            detail,
        });
    }

    /// `value ≥ limit` passes.
    fn check_min(&mut self, name: &str, value: f64, limit: f64, detail: String) {
        self.checks.push(Check {
            name: name.into(),
            value,
            limit,
            pass: value >= limit,
            detail,
        });
    }

    pub fn pass(&self) -> bool {
        !self.checks.is_empty() && self.checks.iter().all(|c| c.pass)
    }

    pub fn markdown(&self) -> String {
        let mut s = format!(
            "### {} — {}\n\n| Check | Value | Limit | Result | Detail |\n|---|---|---|---|---|\n",
            self.id, self.title
        );
        for c in &self.checks {
            s += &format!(
                "| {} | {:.4e} | {:.1e} | {} | {} |\n",
                c.name,
                c.value,
                c.limit,
                if c.pass { "pass" } else { "FAIL" },
                c.detail
            );
        }
        for n in &self.notes {
            s += "\n";
            s += n;
            s += "\n";
        }
        s
    }
}

pub const CASES: [&str; 6] = ["V1", "V2", "V3", "V4", "V5", "V6"];

pub fn run_case(id: &str, tables: &Path) -> Result<CaseReport> {
    match id.to_ascii_uppercase().as_str() {
        "V1" => v1_sod(),
        "V2" => v2_hydrostatic(tables),
        "V3" => v3_friction(tables),
        "V4" => v4_water_hammer(tables),
        "V5" => v5_blowdown(),
        "V6" => v6_restrictions_valves(tables),
        other => Err(NetError::Build(format!("unknown V&V case '{other}'"))),
    }
}

fn no_ambient<'a>() -> crate::sim::AmbientFn<'a> {
    Box::new(|_| 0.0)
}

fn explicit_opts() -> SolverOptions {
    SolverOptions {
        mode: Mode::Explicit,
        ..SolverOptions::default()
    }
}

fn capped_pipe(net: &mut Network, pipe: Pipe, fluid: &Fluid) -> usize {
    let k = net.add_pipe(pipe, None);
    let a = net.add_node("cap_a", fluid.clone(), NodeKind::Cap);
    let b = net.add_node("cap_b", fluid.clone(), NodeKind::Cap);
    net.connect_pipe_node(k, End::A, a, NodePort::Plain);
    net.connect_pipe_node(k, End::B, b, NodePort::Plain);
    k
}

/// Primitive `(ρ, u, p)` of every cell of pipe `k`.
fn primitives(net: &Network, y: &[f64], k: usize) -> Result<Vec<(f64, f64, f64)>> {
    let p = &net.pipes[k];
    (0..p.n)
        .map(|i| {
            let o = p.off + 3 * i;
            let rho = y[o];
            let u = y[o + 1] / rho;
            let e = y[o + 2] / rho - 0.5 * u * u;
            let st = p.fluid.state(rho, e)?;
            Ok((rho, u, st.p))
        })
        .collect()
}

// ---------------------------------------------------------------------------- V1

/// Exact solution of the ideal-gas Riemann problem (Toro, ch. 4).
pub struct Riemann {
    pub gamma: f64,
    pub l: (f64, f64, f64),
    pub r: (f64, f64, f64),
    pub p_star: f64,
    pub u_star: f64,
}

impl Riemann {
    pub fn new(gamma: f64, l: (f64, f64, f64), r: (f64, f64, f64)) -> Self {
        let g = gamma;
        let f = |p: f64, (rho, _u, pk): (f64, f64, f64)| -> (f64, f64) {
            let c = (g * pk / rho).sqrt();
            if p > pk {
                let a = 2.0 / ((g + 1.0) * rho);
                let b = (g - 1.0) / (g + 1.0) * pk;
                let q = (a / (p + b)).sqrt();
                ((p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (b + p)))
            } else {
                let pr = p / pk;
                (
                    2.0 * c / (g - 1.0) * (pr.powf((g - 1.0) / (2.0 * g)) - 1.0),
                    1.0 / (rho * c) * pr.powf(-(g + 1.0) / (2.0 * g)),
                )
            }
        };
        let mut p = 0.5 * (l.2 + r.2);
        for _ in 0..100 {
            let (fl, dl) = f(p, l);
            let (fr, dr) = f(p, r);
            let dp = (fl + fr + r.1 - l.1) / (dl + dr);
            p = (p - dp).max(1e-12);
            if dp.abs() < 1e-15 * p {
                break;
            }
        }
        let u = 0.5 * (l.1 + r.1) + 0.5 * (f(p, r).0 - f(p, l).0);
        Self {
            gamma,
            l,
            r,
            p_star: p,
            u_star: u,
        }
    }

    pub fn rho_star(&self) -> (f64, f64) {
        let g = self.gamma;
        let star = |(rho, _u, pk): (f64, f64, f64)| {
            let pr = self.p_star / pk;
            if pr > 1.0 {
                rho * (pr + (g - 1.0) / (g + 1.0)) / ((g - 1.0) / (g + 1.0) * pr + 1.0)
            } else {
                rho * pr.powf(1.0 / g)
            }
        };
        (star(self.l), star(self.r))
    }

    /// Shock speed of the right wave (if it is a shock).
    pub fn right_shock_speed(&self) -> f64 {
        let g = self.gamma;
        let (rho, u, p) = self.r;
        let c = (g * p / rho).sqrt();
        u + c * ((g + 1.0) / (2.0 * g) * self.p_star / p + (g - 1.0) / (2.0 * g)).sqrt()
    }

    /// `(ρ, u, p)` at similarity coordinate `s = x/t` (left rarefaction, right shock).
    pub fn sample(&self, s: f64) -> (f64, f64, f64) {
        let g = self.gamma;
        let (rl, ul, pl) = self.l;
        let cl = (g * pl / rl).sqrt();
        let (rsl, rsr) = self.rho_star();
        if s <= self.u_star {
            // left of the contact: rarefaction
            let cs = cl * (self.p_star / pl).powf((g - 1.0) / (2.0 * g));
            let (head, tail) = (ul - cl, self.u_star - cs);
            if s <= head {
                self.l
            } else if s >= tail {
                (rsl, self.u_star, self.p_star)
            } else {
                let c = 2.0 / (g + 1.0) * (cl + 0.5 * (g - 1.0) * (ul - s));
                let u = 2.0 / (g + 1.0) * (cl + 0.5 * (g - 1.0) * ul + s);
                let rho = rl * (c / cl).powf(2.0 / (g - 1.0));
                (rho, u, pl * (c / cl).powf(2.0 * g / (g - 1.0)))
            }
        } else if s < self.right_shock_speed() {
            (rsr, self.u_star, self.p_star)
        } else {
            self.r
        }
    }
}

/// Crossing of `level` between consecutive samples, searching from `start`
/// in direction `step` (±1); linear interpolation in x.
fn crossing(x: &[f64], v: &[f64], level: f64, start: usize, step: isize) -> Option<f64> {
    let mut i = start as isize;
    while i + step >= 0 && ((i + step) as usize) < v.len() {
        let j = (i + step) as usize;
        let a = v[i as usize] - level;
        let b = v[j] - level;
        if a == 0.0 {
            return Some(x[i as usize]);
        }
        if a * b < 0.0 {
            let w = a / (a - b);
            return Some(x[i as usize] + w * (x[j] - x[i as usize]));
        }
        i += step;
    }
    None
}

pub fn v1_sod() -> Result<CaseReport> {
    let mut rep = CaseReport::new("V1", "Sod shock tube, ideal gas, vs exact Riemann solution");
    let gas = IdealGas::new("ideal gas (γ = 1.4)", 1.4, 287.05);
    let fluid = Fluid::Ideal(Arc::new(gas.clone()));
    let (l, r): ((f64, f64, f64), (f64, f64, f64)) = ((1.0, 0.0, 1.0e5), (0.125, 0.0, 1.0e4));
    let length = 1.0;
    let x0 = 0.5;
    let t_end = 0.2 * length / (l.2 / l.0).sqrt();
    let exact = Riemann::new(1.4, l, r);
    let mut errs = Vec::new();
    let mut table = String::from("| cells | L1(ρ) | L1(u) | L1(p) | min ρ | min p | steps | mass err | energy err |\n|---|---|---|---|---|---|---|---|---|\n");
    let mut pos_checks = None;
    for n in [100usize, 200, 400, 800] {
        let mut net = Network::new(0.0);
        let mut spec = PipeSpec::straight(length, 0.1, n);
        spec.friction = false;
        let pipe = Pipe::new("tube", fluid.clone(), &spec)?;
        let k = capped_pipe(&mut net, pipe, &fluid);
        net.finalize()?;
        let mut y = vec![0.0; net.n_state];
        let xc = net.pipes[k].x_centres();
        for (i, &x) in xc.iter().enumerate() {
            let (rho, u, p) = if x < x0 { l } else { r };
            let st = gas.state(rho, p / ((gas.gamma - 1.0) * rho))?;
            net.set_cell(&mut y, k, i, &st, u);
        }
        let mut sim = Sim::new(&net, y, Vec::new(), no_ambient(), explicit_opts());
        let (mut min_rho, mut min_p) = (f64::INFINITY, f64::INFINITY);
        sim.run(t_end, &mut |s, _, _| {
            for (rho, _, p) in primitives(s.net, &s.y, k)? {
                min_rho = min_rho.min(rho);
                min_p = min_p.min(p);
            }
            Ok(())
        })?;
        let prim = primitives(&net, &sim.y, k)?;
        let dx = length / n as f64;
        let mut e = [0.0; 3];
        for (i, &x) in xc.iter().enumerate() {
            let ex = exact.sample((x - x0) / t_end);
            e[0] += dx * (prim[i].0 - ex.0).abs();
            e[1] += dx * (prim[i].1 - ex.1).abs();
            e[2] += dx * (prim[i].2 - ex.2).abs();
        }
        // relative to the jump sizes
        let e = [e[0] / (l.0 - r.0), e[1] / exact.u_star, e[2] / (l.2 - r.2)];
        table += &format!(
            "| {n} | {:.4e} | {:.4e} | {:.4e} | {:.4} | {:.1} | {} | {:.1e} | {:.1e} |\n",
            e[0],
            e[1],
            e[2],
            min_rho,
            min_p,
            sim.stats.steps,
            sim.stats.max_mass_error,
            sim.stats.max_energy_error
        );
        rep.check(
            &format!("no negative ρ/p ({n} cells)"),
            if min_rho > 0.0 && min_p > 0.0 {
                0.0
            } else {
                1.0
            },
            0.0,
            format!("min ρ = {min_rho:.4} kg/m³, min p = {min_p:.1} Pa"),
        );
        rep.check(
            &format!("conservation per step ({n} cells)"),
            sim.stats.max_mass_error.max(sim.stats.max_energy_error),
            crate::sim::CONSERVATION_TOL_EXPLICIT,
            "max relative mass/energy change per step (closed tube)".into(),
        );
        if n == 400 {
            let rho: Vec<f64> = prim.iter().map(|q| q.0).collect();
            let pr: Vec<f64> = prim.iter().map(|q| q.2).collect();
            let xs_exact = x0 + exact.right_shock_speed() * t_end;
            let xc_exact = x0 + exact.u_star * t_end;
            let xs = crossing(&xc, &pr, 0.5 * (exact.p_star + r.2), n - 1, -1);
            let (rsl, rsr) = exact.rho_star();
            // contact: search left from the shock
            let i_s = xc
                .iter()
                .position(|&x| x >= xs.unwrap_or(1.0))
                .unwrap_or(n - 1);
            let xcn = crossing(&xc, &rho, 0.5 * (rsl + rsr), i_s.saturating_sub(3), -1);
            pos_checks = Some((xs, xs_exact, xcn, xc_exact, dx));
        }
        errs.push((n, e));
    }
    let mut order_line =
        String::from("| refinement | order ρ | order u | order p |\n|---|---|---|---|\n");
    let mut orders = Vec::new();
    for w in errs.windows(2) {
        let o: [f64; 3] = std::array::from_fn(|q| (w[0].1[q] / w[1].1[q]).log2());
        order_line += &format!(
            "| {} → {} | {:.3} | {:.3} | {:.3} |\n",
            w[0].0, w[1].0, o[0], o[1], o[2]
        );
        orders.push(o);
    }
    // observed order over the whole sequence (least squares in log-log)
    let fit = |q: usize| -> f64 {
        let pts: Vec<(f64, f64)> = errs
            .iter()
            .map(|(n, e)| ((*n as f64).ln(), e[q].ln()))
            .collect();
        let m = pts.len() as f64;
        let (sx, sy) = pts.iter().fold((0.0, 0.0), |a, p| (a.0 + p.0, a.1 + p.1));
        let (sxx, sxy) = pts
            .iter()
            .fold((0.0, 0.0), |a, p| (a.0 + p.0 * p.0, a.1 + p.0 * p.1));
        -(m * sxy - sx * sy) / (m * sxx - sx * sx)
    };
    // u and p are continuous across the contact: their errors are shock-dominated.
    // ρ also jumps at the contact, which caps its order below 1 (ERRATA E-019).
    for (q, name) in [(1, "u"), (2, "p")] {
        rep.check_min(
            &format!("L1 convergence order of {name} (shock-dominated)"),
            fit(q),
            0.9,
            "least-squares slope over 100–800 cells".into(),
        );
    }
    rep.notes.push(format!(
        "L1 order of ρ (contact-limited, informative): {:.3}",
        fit(0)
    ));
    if let Some((xs, xse, xcn, xce, dx)) = pos_checks {
        let xs = xs.unwrap_or(f64::NAN);
        let xcn = xcn.unwrap_or(f64::NAN);
        rep.check(
            "shock position error at 400 cells (cells)",
            ((xs - xse) / dx).abs(),
            1.0,
            format!("numerical {xs:.5} m, exact {xse:.5} m"),
        );
        rep.check(
            "contact position error at 400 cells (cells)",
            ((xcn - xce) / dx).abs(),
            1.0,
            format!("numerical {xcn:.5} m, exact {xce:.5} m"),
        );
    }
    rep.notes.push(format!(
        "Exact solution: p* = {:.6} Pa, u* = {:.6} m/s, t = {:.6e} s. L1 errors are normalized by the jump in each variable.\n\n{table}\n{order_line}",
        exact.p_star, exact.u_star, t_end
    ));
    Ok(rep)
}

// ---------------------------------------------------------------------------- V2

/// Discrete hydrostatic equilibrium of a pipe: `p_{i+1} = p_i − g (ρ_i + ρ_{i+1}) Δx/2`
/// with the table pressure, solved to round-off at fixed internal energy.
pub fn hydrostatic_state(net: &Network, k: usize, y: &mut [f64], p0: f64, t0: f64) -> Result<()> {
    let p = &net.pipes[k];
    let g = net.accel * p.sin_theta;
    let mut st = p.fluid.state_pt(p0, t0)?;
    net.set_cell(y, k, 0, &st, 0.0);
    for i in 1..p.n {
        let guess = p
            .fluid
            .state_pt_near(st.p - g * st.rho * p.dx, t0, Some((st.rho, st.e)))?;
        let e = guess.e;
        let mut rho = guess.rho;
        let target = |r: f64| -> Result<(f64, f64)> {
            let s = p.fluid.state(r, e)?;
            Ok((
                s.p - st.p + 0.5 * g * (st.rho + r) * p.dx,
                s.dp_drho + 0.5 * g * p.dx,
            ))
        };
        for _ in 0..30 {
            let (f, df) = target(rho)?;
            let step = f / df;
            rho -= step;
            if step.abs() <= 1e-16 * rho {
                break;
            }
        }
        st = p.fluid.state(rho, e)?;
        net.set_cell(y, k, i, &st, 0.0);
    }
    Ok(())
}

pub fn v2_hydrostatic(tables: &Path) -> Result<CaseReport> {
    let mut rep = CaseReport::new(
        "V2",
        "Fluid at rest in a variable-area, inclined pipe with hydrostatic gradient",
    );
    let mut lib = FluidLibrary::new(tables);
    let mut rows = String::from("| fluid | integrator | steps | max abs u (m/s) | Δp hydrostatic (Pa) |\n|---|---|---|---|---|\n");
    for (name, p0, t0) in [("O2", 1.0e6, 90.0), ("N2", 5.0e6, 300.0)] {
        let fluid = lib.get(name)?;
        for mode in [Mode::Explicit, Mode::Implicit] {
            let mut net = Network::new(res_core::units::G0);
            let spec = PipeSpec {
                length: 4.0,
                d_a: 0.04,
                d_b: 0.08,
                roughness: 1e-5,
                n_cells: 80,
                inclination: 30f64.to_radians(),
                ..PipeSpec::straight(4.0, 0.04, 80)
            };
            let pipe = Pipe::new("riser", fluid.clone(), &spec)?;
            let k = capped_pipe(&mut net, pipe, &fluid);
            net.finalize()?;
            let mut y = vec![0.0; net.n_state];
            hydrostatic_state(&net, k, &mut y, p0, t0)?;
            let prim0 = primitives(&net, &y, k)?;
            let dp_hydro = prim0[0].2 - prim0[prim0.len() - 1].2;
            let opts = SolverOptions {
                mode,
                dt_init: Some(1e-4),
                dt_max: 1e-3,
                ..SolverOptions::default()
            };
            let mut sim = Sim::new(&net, y, Vec::new(), no_ambient(), opts);
            let mut umax: f64 = 0.0;
            let n_steps = 10_000;
            for _ in 0..n_steps {
                sim.step(f64::INFINITY)?;
                for (_, u, _) in primitives(&net, &sim.y, k)? {
                    umax = umax.max(u.abs());
                }
            }
            let label = if mode == Mode::Explicit {
                "SSP-RK3"
            } else {
                "BDF2"
            };
            rows += &format!("| {name} | {label} | {n_steps} | {umax:.3e} | {dp_hydro:.1} |\n");
            rep.check(
                &format!("max abs u, {name}, {label}"),
                umax,
                1e-10,
                format!("{n_steps} steps, t = {:.3e} s", sim.t),
            );
        }
    }
    rep.notes.push(format!(
        "Pipe 4 m, diameter 40 → 80 mm (linear), 30° above horizontal, 80 cells, capped ends, g = 9.80665 m/s². Initial state: discrete hydrostatic balance with the table pressure.\n\n{rows}"
    ));
    Ok(rep)
}

// ---------------------------------------------------------------------------- V3

pub fn v3_friction(tables: &Path) -> Result<CaseReport> {
    let mut rep = CaseReport::new(
        "V3",
        "Steady pipe friction, liquid and gas, vs Darcy–Weisbach with the Churchill f",
    );
    let mut lib = FluidLibrary::new(tables);
    let mut rows = String::from("| fluid | ṁ (kg/s) | u (m/s) | Re | f | Δp solver (Pa) | Δp Darcy–Weisbach (Pa) | error |\n|---|---|---|---|---|---|---|---|\n");
    for (name, p0, t0, pb) in [("RP1", 2.0e6, 300.0, 1.9e6), ("N2", 1.0e6, 300.0, 0.99e6)] {
        let fluid = lib.get(name)?;
        let (length, d, n) = (10.0, 0.02, 100);
        let mut net = Network::new(0.0);
        let mut spec = PipeSpec::straight(length, d, n);
        spec.roughness = 1.5e-5;
        let pipe = Pipe::new("line", fluid.clone(), &spec)?;
        let k = net.add_pipe(pipe, Some((0.5 * (p0 + pb), t0, 0.0)));
        let a = net.add_node("supply", fluid.clone(), NodeKind::Reservoir { p0, t0 });
        let b = net.add_node(
            "outlet",
            fluid.clone(),
            NodeKind::Outlet { p: pb, t_back: t0 },
        );
        net.connect_pipe_node(k, End::A, a, NodePort::Plain);
        net.connect_pipe_node(k, End::B, b, NodePort::Plain);
        net.finalize()?;
        let y0 = net.initial_state()?;
        let mut sim = Sim::new(&net, y0, Vec::new(), no_ambient(), SolverOptions::default());
        let report = sim.solve_steady(400)?;
        if !report.converged {
            return Err(NetError::Solver(format!(
                "V3 {name}: steady state did not converge"
            )));
        }
        sim.evaluate(false)?;
        let pw = &sim.ws.pipes[k];
        let (i1, i2) = (20, 80);
        let p = &net.pipes[k];
        let g_flux = pw.st[i1].rho * pw.u[i1];
        let dp_num = pw.st[i1].p - pw.st[i2].p;
        let inv_rho_mean = (i1..=i2)
            .map(|i| {
                let w = if i == i1 || i == i2 { 0.5 } else { 1.0 };
                w / pw.st[i].rho
            })
            .sum::<f64>()
            / (i2 - i1) as f64;
        let st_mid = pw.st[(i1 + i2) / 2];
        let mu = fluid.transport(&st_mid)?.mu;
        let re = g_flux * d / mu;
        let f = crate::closure::churchill(re, p.roughness / d);
        let l_tap = (i2 - i1) as f64 * p.dx;
        let dp_ref = f * l_tap / d * 0.5 * g_flux * g_flux * inv_rho_mean
            + g_flux * g_flux * (1.0 / pw.st[i2].rho - 1.0 / pw.st[i1].rho);
        let err = (dp_num / dp_ref - 1.0).abs();
        rows += &format!(
            "| {name} | {:.5} | {:.4} | {:.4e} | {:.5} | {:.3} | {:.3} | {:.2e} |\n",
            g_flux * p.area[0],
            pw.u[i1],
            re,
            f,
            dp_num,
            dp_ref,
            err
        );
        rep.check(
            &format!("Δp error, {name}"),
            err,
            5e-3,
            format!("steady state in {} iterations", report.iterations),
        );
    }
    rep.notes.push(format!(
        "Reservoir → 10 m × 20 mm pipe (ε = 15 µm, 100 cells) → static-pressure outlet; steady state by pseudo-transient continuation + Newton. Δp between the centres of cells 20 and 80 (6 m); reference `f(Re) (L/D) ṁ''² ⟨1/ρ⟩/2 + ṁ''² Δ(1/ρ)`.\n\n{rows}"
    ));
    Ok(rep)
}

// ---------------------------------------------------------------------------- V4

pub fn v4_water_hammer(tables: &Path) -> Result<CaseReport> {
    let mut rep = CaseReport::new(
        "V4",
        "Water hammer: instant valve closure at the end of a liquid line",
    );
    let mut lib = FluidLibrary::new(tables);
    let fluid = lib.get("O2")?;
    let (p0, t0, pb) = (2.0e6, 90.0, 1.0e6);
    let (length, d, n) = (20.0, 0.05, 200);
    let mut net = Network::new(0.0);
    let mut spec = PipeSpec::straight(length, d, n);
    spec.roughness = 1e-5;
    let pipe = Pipe::new("line", fluid.clone(), &spec)?;
    let k = net.add_pipe(pipe, Some((p0, t0, 0.0)));
    let a = net.add_node("supply", fluid.clone(), NodeKind::Reservoir { p0, t0 });
    let b = net.add_node(
        "outlet",
        fluid.clone(),
        NodeKind::Outlet { p: pb, t_back: t0 },
    );
    net.connect_pipe_node(k, End::A, a, NodePort::Plain);
    let cda = 4.69e-5;
    let v = net.add_branch(Branch {
        id: "valve".into(),
        kind: BranchKind::Valve,
        fluid: fluid.clone(),
        cda_max: cda,
        cda_leak: 0.0,
        characteristic: Characteristic::Linear,
        opts: RestrictionOpts::default(),
        inertance: Branch::default_inertance(cda),
        sides: [crate::net::Link::Unset; 2],
        off: 0,
        actuator: Some(0),
    });
    net.connect_branch_pipe(v, Side::A, k, End::B);
    net.connect_branch_node(v, Side::B, b, NodePort::Plain);
    net.finalize()?;
    let act = Actuator::new(Model::Ideal, 1.0, 0.0)?;
    let y0 = net.initial_state()?;
    let mut sim = Sim::new(&net, y0, vec![act], no_ambient(), explicit_opts());
    let st_rep = sim.solve_steady(400)?;
    if !st_rep.converged {
        return Err(NetError::Solver(format!(
            "V4: initial steady state did not converge: {:?}",
            st_rep.residuals.iter().step_by(10).collect::<Vec<_>>()
        )));
    }
    sim.evaluate(true)?;
    let last = n - 1;
    let (rho0, c0, u0) = {
        let pw = &sim.ws.pipes[k];
        (pw.st[last].rho, pw.st[last].c, pw.u[last])
    };
    let p_valve0 = sim.ws.pipes[k].p_end[1];
    let c_mean = fluid.state_pt(p0, t0)?.c;
    let dp_j = rho0 * c0 * u0;
    let period_ref = 4.0 * length / c_mean;
    sim.actuators[0].cmd.set(0.0, 0.0);
    let t_end = 4.5 * period_ref;
    let mut trace: Vec<(f64, f64)> = vec![(0.0, p_valve0)];
    sim.run(t_end, &mut |s, _, _| {
        trace.push((s.t, s.ws.pipes[k].p_end[1]));
        Ok(())
    })?;
    // the face pressure in ws is from the last stage; re-evaluate along the trace is not needed for peaks
    let half = 0.5 * period_ref;
    let peak = trace
        .iter()
        .filter(|(t, _)| *t <= half)
        .map(|q| q.1)
        .fold(f64::NEG_INFINITY, f64::max);
    let dp_num = peak - p_valve0;
    let err_peak = (dp_num / dp_j - 1.0).abs();
    // period from upward crossings of the supply pressure
    let mut ups = Vec::new();
    for w in trace.windows(2) {
        let (a, b) = (w[0].1 - p0, w[1].1 - p0);
        if a < 0.0 && b >= 0.0 {
            ups.push(w[0].0 + (w[1].0 - w[0].0) * a / (a - b));
        }
    }
    let period = if ups.len() >= 2 {
        (ups[ups.len() - 1] - ups[0]) / (ups.len() - 1) as f64
    } else {
        f64::NAN
    };
    let err_period = (period / period_ref - 1.0).abs();
    rep.check(
        "first peak Δp vs ρcΔu",
        err_peak,
        0.02,
        format!(
            "Δp = {:.4e} Pa, ρcΔu = {:.4e} Pa (ρ = {rho0:.2}, c = {c0:.2}, Δu = {u0:.4})",
            dp_num, dp_j
        ),
    );
    rep.check(
        "period vs 4L/c",
        err_period,
        0.01,
        format!(
            "{period:.6} s vs {period_ref:.6} s over {} cycles",
            ups.len().saturating_sub(1)
        ),
    );
    rep.check(
        "conservation per step",
        sim.stats.max_mass_error.max(sim.stats.max_energy_error),
        crate::sim::CONSERVATION_TOL_EXPLICIT,
        "relative mass/energy balance per step incl. boundary fluxes".into(),
    );
    rep.notes.push(format!(
        "LOX at 90 K: reservoir {p0:.2e} Pa → 20 m × 50 mm line (200 cells) → valve → outlet {pb:.2e} Pa. Initial steady flow, then instant closure (ideal actuator). c = {c_mean:.2} m/s at the supply state; {} explicit steps.",
        sim.stats.steps
    ));
    Ok(rep)
}

// ---------------------------------------------------------------------------- V5

pub fn v5_blowdown() -> Result<CaseReport> {
    let mut rep = CaseReport::new(
        "V5",
        "Adiabatic tank blowdown through a choked orifice, ideal gas",
    );
    let gas = IdealGas::air();
    let fluid = Fluid::Ideal(Arc::new(gas.clone()));
    let (vol, p0, t0, cda) = (0.1, 2.0e6, 300.0, 2.0e-5);
    let c0 = (gas.gamma * gas.r * t0).sqrt();
    let t_c = vol / (cda * c0 * gas.choke_factor());
    let mut rows = String::from(
        "| integrator | steps | max rel. error of p | at t/t_c | mass err |\n|---|---|---|---|---|\n",
    );
    for mode in [Mode::Explicit, Mode::Implicit] {
        let mut net = Network::new(0.0);
        let tank = Tank::new(vol, 1.0, None, fluid.clone(), 0.0, t0, p0, t0)?;
        let tk = net.add_node("bottle", fluid.clone(), NodeKind::Tank(tank));
        let amb = net.add_node("ambient", fluid.clone(), NodeKind::Ambient { t_back: t0 });
        let o = net.add_branch(Branch {
            id: "orifice".into(),
            kind: BranchKind::Orifice,
            fluid: fluid.clone(),
            cda_max: cda,
            cda_leak: 0.0,
            characteristic: Characteristic::Linear,
            opts: RestrictionOpts::default(),
            inertance: Branch::default_inertance(cda),
            sides: [crate::net::Link::Unset; 2],
            off: 0,
            actuator: None,
        });
        net.connect_branch_node(o, Side::A, tk, NodePort::TankOut);
        net.connect_branch_node(o, Side::B, amb, NodePort::Plain);
        net.finalize()?;
        let y0 = net.initial_state()?;
        let opts = SolverOptions {
            mode,
            dt_init: Some(1e-4),
            dt_max: if mode == Mode::Explicit {
                2e-3 * t_c
            } else {
                0.01 * t_c
            },
            ..SolverOptions::default()
        };
        let mut sim = Sim::new(&net, y0, Vec::new(), Box::new(|_| 1.0e3), opts);
        let mut worst = (0.0f64, 0.0);
        sim.run(3.0 * t_c, &mut |s, _, _| {
            let nw = &s.ws.nodes[tk];
            let _ = nw;
            let off = s.net.nodes[tk].off;
            let (m, u) = (s.y[off + 2], s.y[off + 3]);
            let st = gas.state(m / vol, u / m)?;
            let refp = p0
                * (1.0 + 0.5 * (gas.gamma - 1.0) * s.t / t_c)
                    .powf(-2.0 * gas.gamma / (gas.gamma - 1.0));
            let err = (st.p / refp - 1.0).abs();
            if err > worst.0 {
                worst = (err, s.t / t_c);
            }
            Ok(())
        })?;
        let label = if mode == Mode::Explicit {
            "SSP-RK3"
        } else {
            "BDF2"
        };
        rows += &format!(
            "| {label} | {} | {:.3e} | {:.3} | {:.1e} |\n",
            sim.stats.steps, worst.0, worst.1, sim.stats.max_mass_error
        );
        rep.check(
            &format!("max rel. error of p, {label}"),
            worst.0,
            5e-3,
            format!("0 ≤ t ≤ 3 t_c, {} steps", sim.stats.steps),
        );
        let tol = if mode == Mode::Explicit {
            crate::sim::CONSERVATION_TOL_EXPLICIT
        } else {
            crate::sim::CONSERVATION_TOL_IMPLICIT
        };
        rep.check(
            &format!("mass conservation per step, {label}"),
            sim.stats.max_mass_error,
            tol,
            "tank mass + outflow".into(),
        );
    }
    rep.notes.push(format!(
        "Air (γ = 1.4) bottle V = {vol} m³ at {p0:.1e} Pa, {t0} K, orifice C_dA = {cda:.1e} m² to 1 kPa ambient (choked throughout). t_c = {t_c:.4} s.\n\n{rows}"
    ));
    Ok(rep)
}

// ---------------------------------------------------------------------------- V6

pub fn v6_restrictions_valves(tables: &Path) -> Result<CaseReport> {
    let mut rep = CaseReport::new("V6", "Restrictions and valves");
    v6a_venturi(tables, &mut rep)?;
    v6b_hem(tables, &mut rep)?;
    v6c_servo(&mut rep)?;
    v6d_pneumatic(&mut rep)?;
    Ok(rep)
}

fn v6a_venturi(tables: &Path, rep: &mut CaseReport) -> Result<()> {
    let mut lib = FluidLibrary::new(tables);
    let fluid = lib.get("O2")?;
    let (p0, t0) = (3.0e6, 90.0);
    let d_t: f64 = 0.006;
    let a_t = std::f64::consts::FRAC_PI_4 * d_t * d_t;
    let cc = 0.95;
    let cda = cc * a_t / 0.15f64.sqrt();
    let mut flows = Vec::new();
    let mut rows = String::from("| p_b (MPa) | ṁ (kg/s) | p_a (MPa) |\n|---|---|---|\n");
    for pb in [0.5e6, 1.0e6, 1.5e6, 2.0e6, 2.4e6] {
        let mut net = Network::new(0.0);
        let mut spec = PipeSpec::straight(1.0, 0.02, 20);
        spec.roughness = 1e-5;
        let up = net.add_pipe(
            Pipe::new("upstream", fluid.clone(), &spec)?,
            Some((p0, t0, 0.0)),
        );
        let dn = net.add_pipe(
            Pipe::new("downstream", fluid.clone(), &spec)?,
            Some((pb, t0, 0.0)),
        );
        let a = net.add_node("supply", fluid.clone(), NodeKind::Reservoir { p0, t0 });
        let b = net.add_node(
            "outlet",
            fluid.clone(),
            NodeKind::Outlet { p: pb, t_back: t0 },
        );
        net.connect_pipe_node(up, End::A, a, NodePort::Plain);
        net.connect_pipe_node(dn, End::B, b, NodePort::Plain);
        let v = net.add_branch(Branch {
            id: "venturi".into(),
            kind: BranchKind::Orifice,
            fluid: fluid.clone(),
            cda_max: cda,
            cda_leak: 0.0,
            characteristic: Characteristic::Linear,
            opts: RestrictionOpts {
                law: Law::Liquid,
                cc,
                area: Some(a_t),
            },
            inertance: Branch::default_inertance(cda),
            sides: [crate::net::Link::Unset; 2],
            off: 0,
            actuator: None,
        });
        net.connect_branch_pipe(v, Side::A, up, End::B);
        net.connect_branch_pipe(v, Side::B, dn, End::A);
        net.finalize()?;
        let y0 = net.initial_state()?;
        let mut sim = Sim::new(&net, y0, Vec::new(), no_ambient(), SolverOptions::default());
        let r = sim.solve_steady(400)?;
        if !r.converged {
            return Err(NetError::Solver(format!(
                "V6a: steady state at p_b = {pb} did not converge after {} iterations: {:?}",
                r.iterations,
                r.residuals.iter().rev().take(12).collect::<Vec<_>>()
            )));
        }
        sim.evaluate(false)?;
        let m = sim.y[net.branches[v].off];
        rows += &format!(
            "| {:.2} | {:.6} | {:.5} |\n",
            pb / 1e6,
            m,
            sim.ws.branches[v].p_side[0] / 1e6
        );
        flows.push(m);
    }
    let mean = flows.iter().sum::<f64>() / flows.len() as f64;
    let var = (flows.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        - flows.iter().cloned().fold(f64::INFINITY, f64::min))
        / mean;
    rep.check(
        "(a) cavitating venturi: flow variation over back pressure",
        var,
        5e-3,
        format!("ṁ = {mean:.5} kg/s, p_b 0.5–2.4 MPa"),
    );
    rep.notes.push(format!(
        "(a) LOX 3 MPa / 90 K → 1 m line → venturi (throat 6 mm, C_c = {cc}, overall C_dA = {cda:.3e} m², 85 % recovery) → 1 m line → back pressure; steady states.\n\n{rows}"
    ));
    Ok(())
}

#[derive(serde::Deserialize)]
struct HemRef {
    coolprop_version: String,
    cases: Vec<HemCase>,
}

#[derive(serde::Deserialize)]
struct HemCase {
    fluid: String,
    label: String,
    p_a: f64,
    /// Upstream temperature (single phase) or null
    #[serde(default)]
    t_a: Option<f64>,
    /// Upstream quality (two phase) or null
    #[serde(default)]
    x_a: Option<f64>,
    p_b: f64,
    g_max: f64,
    p_throat: f64,
}

fn v6b_hem(tables: &Path, rep: &mut CaseReport) -> Result<()> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../cases/vv/V6/hem_reference.json");
    let text = std::fs::read_to_string(&path)
        .map_err(|e| NetError::Build(format!("{}: {e}", path.display())))?;
    let r: HemRef = serde_json::from_str(&text)
        .map_err(|e| NetError::Build(format!("{}: {e}", path.display())))?;
    let mut lib = FluidLibrary::new(tables);
    let mut worst: f64 = 0.0;
    let mut rows = String::from("| fluid | upstream | p_b (Pa) | G CoolProp | G res | error | p_t CoolProp | p_t res |\n|---|---|---|---|---|---|---|---|\n");
    for c in &r.cases {
        let fluid = lib.get(&c.fluid)?;
        let tab = fluid.table().expect("table fluid");
        let up = match (c.t_a, c.x_a) {
            (Some(t), None) => fluid.state_pt(c.p_a, t)?,
            (None, Some(x)) => {
                let (_, rl, rv, hl, hv) = tab
                    .saturation_p(c.p_a)
                    .ok_or_else(|| NetError::Build(format!("no saturation at {}", c.p_a)))?;
                let h = hl + x * (hv - hl);
                let _ = (rl, rv);
                fluid.state_ph(c.p_a, h)?
            }
            _ => {
                return Err(NetError::Build(format!(
                    "HEM case {}: give t_a or x_a",
                    c.label
                )))
            }
        };
        let res = hem_flux(&fluid, &up, c.p_b)?;
        let err = (res.g_max / c.g_max - 1.0).abs();
        worst = worst.max(err);
        rows += &format!(
            "| {} | {} | {:.3e} | {:.2} | {:.2} | {:.2e} | {:.4e} | {:.4e} |\n",
            c.fluid, c.label, c.p_b, c.g_max, res.g_max, err, c.p_throat, res.p_throat
        );
    }
    rep.check(
        "(b) HEM flux vs CoolProp",
        worst,
        0.01,
        format!("{} cases, CoolProp {}", r.cases.len(), r.coolprop_version),
    );
    rep.notes.push(format!("(b) HEM maximum mass flux against `tools/gen_vv_hem.py` (independent CoolProp evaluation).\n\n{rows}"));
    Ok(())
}

fn v6c_servo(rep: &mut CaseReport) -> Result<()> {
    let servo = Servo {
        omega_n: 50.0,
        zeta: 0.5,
        t_delay: 0.01,
        rate_max: f64::INFINITY,
        accel_max: f64::INFINITY,
        backlash: 0.0,
        quantization: 0.0,
    };
    let (x0, x1, t_cmd) = (0.2, 0.6, 0.05);
    let mut a = Actuator::new(Model::Servo(servo), x0, 0.0)?;
    a.cmd.set(t_cmd, x1);
    let inp = Inputs::default();
    let (wn, z) = (servo.omega_n, servo.zeta);
    let wd = wn * (1.0 - z * z).sqrt();
    let mut worst: f64 = 0.0;
    let dt = 1e-3;
    let mut t = 0.0;
    while t < 0.6 {
        a.advance(t, dt, &inp, &|_| 0.0);
        t += dt;
        let tau = t - t_cmd - servo.t_delay;
        let r = if tau <= 0.0 {
            x0
        } else {
            x0 + (x1 - x0)
                * (1.0
                    - (-z * wn * tau).exp()
                        * ((wd * tau).cos() + z / (1.0 - z * z).sqrt() * (wd * tau).sin()))
        };
        worst = worst.max((a.position() - r).abs() / (x1 - x0));
    }
    rep.check(
        "(c) servo step vs analytic 2nd-order response",
        worst,
        5e-3,
        format!(
            "ω_n = {wn} rad/s, ζ = {z}, delay {} s, step {x0} → {x1}; max error / step",
            servo.t_delay
        ),
    );
    Ok(())
}

/// Quasi-static hand calculation of the pneumatic opening time: delay + pilot
/// time constant + fill at choked supply flow to the breakaway pressure +
/// stroke against spring and Coulomb friction with the gas energy balance.
pub fn pneumatic_hand_opening_time(p: &Pneumatic, p_amb: f64) -> f64 {
    let rt = p.r_gas * p.t_gas;
    let g = p.gamma;
    let gamma_f = (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0)));
    let mdot = p.cda_pilot * p.p_supply * (g / rt).sqrt() * gamma_f;
    let (a, k, f_c, x_pre, xm, v0) = (
        p.piston_area,
        p.spring_rate,
        p.friction.f_coulomb,
        p.preload,
        p.stroke,
        p.v_dead,
    );
    let p_crack = p_amb + (k * x_pre + f_c) / a;
    let t_fill = (p_crack - p_amb) * v0 / (g * rt * mdot);
    let work = (p_amb * a + k * x_pre + f_c) * xm
        + 0.5 * k * xm * xm
        + k / (g * a) * (v0 * xm + 0.5 * a * xm * xm);
    let t_stroke = work / (rt * mdot);
    p.t_delay + p.tau_sol + t_fill + t_stroke
}

/// Pneumatic actuator configuration of V6(d) (see `cases/vv/V6/case.md`).
pub fn v6d_config() -> Pneumatic {
    let mut p = defaults::pneumatic();
    p.cda_pilot = 5.0e-7;
    p.mass = 0.1;
    p.friction.f_static = p.friction.f_coulomb;
    p.friction.sigma2 = 0.0;
    p
}

fn v6d_pneumatic(rep: &mut CaseReport) -> Result<()> {
    let p = v6d_config();
    let p_amb = 1.0e5;
    let mut a = Actuator::new(Model::Pneumatic(p), 0.0, p_amb)?;
    a.cmd.set(0.0, 1.0);
    let inp = Inputs {
        p_a: p_amb,
        p_b: p_amb,
        p_amb,
    };
    let dt = 1e-5;
    let mut t = 0.0;
    let mut t_open = f64::NAN;
    while t < 1.0 {
        a.advance(t, dt, &inp, &|_| 0.0);
        t += dt;
        if a.position() >= 1.0 {
            t_open = t;
            break;
        }
    }
    let hand = pneumatic_hand_opening_time(&p, p_amb);
    rep.check(
        "(d) pneumatic opening time vs hand calculation",
        (t_open / hand - 1.0).abs(),
        0.05,
        format!(
            "simulated {:.2} ms, hand {:.2} ms",
            1e3 * t_open,
            1e3 * hand
        ),
    );
    Ok(())
}
