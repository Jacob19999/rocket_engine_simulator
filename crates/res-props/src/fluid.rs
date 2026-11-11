//! One handle for every equation of state the solvers use.
//!
//! [`Fluid`] wraps the real-fluid table (spec 01 §3.1) and the calorically
//! perfect ideal gas behind the same `(ρ, e)` lookup, so the flow solver has a
//! single code path. It also provides warm-started local Newton solves for
//! boundary conditions, which are evaluated every stage: starting from the
//! previous solution they converge in one or two lookups, and fall back to the
//! global (seeded) inverse lookups of the table when the guess is poor.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{PropsError, Result};
use crate::ideal::IdealGas;
use crate::table::{FluidTable, Phase, State, Transport};

#[derive(Clone)]
pub enum Fluid {
    Table(Arc<FluidTable>),
    Ideal(Arc<IdealGas>),
}

impl std::fmt::Debug for Fluid {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Fluid({})", self.name())
    }
}

/// Second target of a local Newton solve.
#[derive(Clone, Copy, Debug)]
enum Target {
    /// pressure and temperature
    Pt(f64, f64),
    /// enthalpy and entropy
    Hs(f64, f64),
}

impl Fluid {
    pub fn ideal(gas: IdealGas) -> Self {
        Fluid::Ideal(Arc::new(gas))
    }

    pub fn name(&self) -> &str {
        match self {
            Fluid::Table(t) => &t.meta.fluid,
            Fluid::Ideal(g) => &g.name,
        }
    }

    pub fn table(&self) -> Option<&FluidTable> {
        match self {
            Fluid::Table(t) => Some(t),
            Fluid::Ideal(_) => None,
        }
    }

    pub fn as_ideal(&self) -> Option<&IdealGas> {
        match self {
            Fluid::Ideal(g) => Some(g),
            Fluid::Table(_) => None,
        }
    }

    /// SHA-256 of the table file (recorded in result manifests); `None` for an ideal gas.
    pub fn sha256(&self) -> Option<&str> {
        self.table().map(|t| t.meta.sha256.as_str())
    }

    #[inline]
    pub fn state(&self, rho: f64, e: f64) -> Result<State> {
        match self {
            Fluid::Table(t) => t.state(rho, e),
            Fluid::Ideal(g) => g.state(rho, e),
        }
    }

    pub fn transport(&self, st: &State) -> Result<Transport> {
        match self {
            Fluid::Table(t) => t.transport(st),
            Fluid::Ideal(g) => Ok(g.transport()),
        }
    }

    pub fn state_pt(&self, p: f64, t: f64) -> Result<State> {
        match self {
            Fluid::Table(tab) => tab.state_pt(p, t),
            Fluid::Ideal(g) => g.state_pt(p, t),
        }
    }

    pub fn state_ph(&self, p: f64, h: f64) -> Result<State> {
        match self {
            Fluid::Table(t) => t.state_ph(p, h),
            Fluid::Ideal(g) => g.state_ph(p, h),
        }
    }

    pub fn state_ps(&self, p: f64, s: f64) -> Result<State> {
        match self {
            Fluid::Table(t) => t.state_ps(p, s),
            Fluid::Ideal(g) => g.state_ps(p, s),
        }
    }

    /// Saturation pressure at `t`; `None` for an ideal gas or outside triple..critical.
    pub fn p_sat(&self, t: f64) -> Option<f64> {
        self.table().and_then(|tab| tab.p_sat(t))
    }

    /// `(T_sat, ρ_l, ρ_v, h_l, h_v)` at `p`; `None` for an ideal gas or outside triple..critical.
    pub fn saturation_p(&self, p: f64) -> Option<(f64, f64, f64, f64, f64)> {
        self.table().and_then(|tab| tab.saturation_p(p))
    }

    /// State at `(p, T)`, Newton from `guess = (ρ, e)` first, then the global solve.
    pub fn state_pt_near(&self, p: f64, t: f64, guess: Option<(f64, f64)>) -> Result<State> {
        if let Fluid::Ideal(g) = self {
            return g.state_pt(p, t);
        }
        if let Some((rho, e)) = guess {
            if let Some(st) = self.newton_local(Target::Pt(p, t), rho, e) {
                if st.phase != Phase::TwoPhase {
                    return Ok(st);
                }
            }
        }
        self.state_pt(p, t)
    }

    /// Static state with stagnation enthalpy `h0`, entropy `s0` and speed `u`:
    /// `h = h0 − u²/2`, `s = s0` (an isentropic stagnation inlet). Newton from
    /// `guess = (ρ, e)`, falling back to `(p, s)` and `(p, h)` searches.
    pub fn static_from_total(&self, h0: f64, s0: f64, u: f64, guess: (f64, f64)) -> Result<State> {
        let h = h0 - 0.5 * u * u;
        if let Fluid::Ideal(g) = self {
            let t = h / g.cp();
            let p = g.r * ((g.cp() * t.ln() - s0) / g.r).exp();
            return g.state_pt(p, t);
        }
        if let Some(st) = self.newton_local(Target::Hs(h, s0), guess.0, guess.1) {
            return Ok(st);
        }
        // global fallback: find p on the isentrope with h(p, s0) = h by bisection in ln p
        let st0 = self.state(guess.0, guess.1)?;
        let (mut lo, mut hi) = (st0.p * 0.5, st0.p * 2.0);
        let f = |p: f64| self.state_ps(p, s0).map(|st| st.h - h);
        let (mut flo, mut fhi) = (f(lo)?, f(hi)?);
        for _ in 0..60 {
            if flo <= 0.0 && fhi >= 0.0 {
                break;
            }
            if flo > 0.0 {
                lo *= 0.5;
                flo = f(lo)?;
            }
            if fhi < 0.0 {
                hi *= 2.0;
                fhi = f(hi)?;
            }
        }
        if !(flo <= 0.0 && fhi >= 0.0) {
            return Err(PropsError::NoConvergence {
                what: format!("{}: static state at h = {h} J/kg, s = {s0}", self.name()),
            });
        }
        for _ in 0..200 {
            let mid = (lo * hi).sqrt();
            if f(mid)? < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi / lo - 1.0 < 1e-14 {
                break;
            }
        }
        let st = self.state_ps((lo * hi).sqrt(), s0)?;
        // polish on the primary table
        Ok(self
            .newton_local(Target::Hs(h, s0), st.rho, st.e)
            .unwrap_or(st))
    }

    /// Damped Newton in `(ln ρ, e)` on the primary lookup. `None` if it does
    /// not converge to round-off.
    fn newton_local(&self, target: Target, rho0: f64, e0: f64) -> Option<State> {
        let eval = |rho: f64, e: f64| -> Option<(State, [f64; 2], [[f64; 2]; 2])> {
            let st = self.state(rho, e).ok()?;
            let c2 = st.c * st.c;
            let (r, j) = match target {
                Target::Pt(p, t) => {
                    let ps = p.abs() + rho * c2;
                    (
                        [(st.p - p) / ps, (st.t - t) / t],
                        [
                            [rho * st.dp_drho / ps, st.dp_de / ps],
                            [rho * st.dt_drho / t, st.dt_de / t],
                        ],
                    )
                }
                Target::Hs(h, s) => {
                    let hs = c2 + h.abs();
                    let ss = c2 / st.t;
                    (
                        [(st.h - h) / hs, (st.s - s) / ss],
                        [
                            [(st.dp_drho - st.p / rho) / hs, (1.0 + st.dp_de / rho) / hs],
                            [-st.p / (rho * st.t) / ss, 1.0 / st.t / ss],
                        ],
                    )
                }
            };
            Some((st, r, j))
        };
        let norm = |r: &[f64; 2]| r[0].abs().max(r[1].abs());
        let (mut y, mut e) = (rho0.ln(), e0);
        let (mut st, mut r, mut jac) = eval(rho0, e0)?;
        for _ in 0..40 {
            if norm(&r) < 1e-14 {
                return Some(st);
            }
            let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
            if !(det.abs() > 0.0) {
                return None;
            }
            let dy = (-r[0] * jac[1][1] + r[1] * jac[0][1]) / det;
            let de = (-r[1] * jac[0][0] + r[0] * jac[1][0]) / det;
            let mut lambda = 1.0_f64.min(0.5 / dy.abs().max(1e-300));
            let mut accepted = false;
            for _ in 0..20 {
                if let Some((sn, rn, jn)) = eval((y + lambda * dy).exp(), e + lambda * de) {
                    if norm(&rn) < norm(&r) {
                        y += lambda * dy;
                        e += lambda * de;
                        (st, r, jac) = (sn, rn, jn);
                        accepted = true;
                        break;
                    }
                }
                lambda *= 0.5;
            }
            if !accepted {
                return (norm(&r) < 1e-11).then_some(st);
            }
        }
        (norm(&r) < 1e-11).then_some(st)
    }
}

/// Loads property tables by name on first use and shares them.
pub struct FluidLibrary {
    dir: PathBuf,
    loaded: HashMap<String, Fluid>,
}

impl FluidLibrary {
    pub fn new(dir: &Path) -> Self {
        Self {
            dir: dir.to_path_buf(),
            loaded: HashMap::new(),
        }
    }

    pub fn dir(&self) -> &Path {
        &self.dir
    }

    /// Register a fluid under a name (e.g. an ideal gas for a V&V case).
    pub fn insert(&mut self, name: &str, fluid: Fluid) {
        self.loaded.insert(name.to_string(), fluid);
    }

    /// The fluid called `name`: a registered fluid or `<dir>/<name>.rft`.
    pub fn get(&mut self, name: &str) -> Result<Fluid> {
        if let Some(f) = self.loaded.get(name) {
            return Ok(f.clone());
        }
        let table = FluidTable::load_named(&self.dir, name)?;
        let f = Fluid::Table(Arc::new(table));
        self.loaded.insert(name.to_string(), f.clone());
        Ok(f)
    }
}
