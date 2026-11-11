//! Restriction laws for an effective area `C_d A` (spec 02 §4).
//!
//! All functions take the upstream state `a` and the downstream pressure
//! `p_b ≤ p_a` and return a non-negative mass flow; callers handle reverse
//! flow by swapping the roles of the two sides.
//!
//! 1. single-phase liquid with a cavitation limit,
//! 2. ideal gas (subcritical and choked),
//! 3. homogeneous-equilibrium isentropic flux maximized over the throat
//!    pressure (real fluid, two-phase),
//! 4. Dyer blend of 1 and 3 for flashing injectors.

use res_props::{Fluid, Phase, State};
use serde::{Deserialize, Serialize};

use crate::{Result, ValveError};

/// Default contraction coefficient of a sharp-edged orifice for the
/// cavitation limit (spec 02 §4, `[VERIFY]`; see `data/valves/restriction_defaults.json`).
pub const CC_SHARP_EDGED: f64 = 0.62;

/// A state is "near saturation" for law selection if its pressure is within
/// this fraction of the saturation pressure (liquid) or its temperature within
/// this fraction of the saturation temperature (vapour) (spec 02 §4.3).
pub const NEAR_SATURATION: f64 = 0.05;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Law {
    /// Chosen from the upstream phase (spec 02 §4 and §6.1).
    #[default]
    Auto,
    /// 1: incompressible liquid with the cavitation limit.
    Liquid,
    /// 2: ideal gas.
    Gas,
    /// 3: homogeneous-equilibrium isentropic flux.
    Hem,
    /// 4: Dyer blend of 1 and 3.
    Dyer,
}

/// Geometry and options of a restriction.
#[derive(Clone, Copy, Debug)]
pub struct RestrictionOpts {
    pub law: Law,
    /// Contraction coefficient for the cavitation limit.
    pub cc: f64,
    /// Geometric area for the cavitation limit, m²; `None` disables the limit.
    pub area: Option<f64>,
}

impl Default for RestrictionOpts {
    fn default() -> Self {
        Self {
            law: Law::Auto,
            cc: CC_SHARP_EDGED,
            area: None,
        }
    }
}

/// Law 1 without the cavitation limit: `C_d A √(2 ρ_a Δp)`.
#[inline]
pub fn spi(cda: f64, rho_a: f64, dp: f64) -> f64 {
    cda * (2.0 * rho_a * dp.max(0.0)).sqrt()
}

/// Cavitation limit `C_c A √(2 ρ_a (p_a − p_sat))`.
#[inline]
pub fn cavitation_limit(cc_area: f64, rho_a: f64, p_a: f64, p_sat: f64) -> f64 {
    cc_area * (2.0 * rho_a * (p_a - p_sat).max(0.0)).sqrt()
}

/// Law 2, ideal gas with ratio of specific heats `gamma`; `rt_a = R T_a = p_a/ρ_a`.
pub fn ideal_gas(cda: f64, p_a: f64, rt_a: f64, gamma: f64, p_b: f64) -> f64 {
    if !(p_b < p_a) {
        return 0.0;
    }
    let g = gamma;
    let r = p_b / p_a;
    let r_crit = (2.0 / (g + 1.0)).powf(g / (g - 1.0));
    if r > r_crit {
        cda * p_a
            * (2.0 * g / ((g - 1.0) * rt_a) * (r.powf(2.0 / g) - r.powf((g + 1.0) / g)))
                .max(0.0)
                .sqrt()
    } else {
        cda * p_a * (g / rt_a).sqrt() * (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0)))
    }
}

/// Result of the HEM flux maximization.
#[derive(Clone, Copy, Debug)]
pub struct HemFlux {
    /// Maximum isentropic mass flux, kg/(m²·s).
    pub g_max: f64,
    /// Throat pressure at the maximum, Pa.
    pub p_throat: f64,
    /// Whether the maximum lies above `p_b` (choked).
    pub choked: bool,
}

/// Law 3: `G(p_t) = ρ(p_t, s_a) √(2 (h_a − h(p_t, s_a)))`, maximized over
/// `p_b ≤ p_t ≤ p_a`.
///
/// The isentrope through the upstream state is traced on the primary `(ρ, e)`
/// table: in single-phase regions by integrating `dρ/d ln p = p/c²`,
/// `de/d ln p = p²/(ρ² c²)` (RK4), inside the dome in closed form from the
/// saturation line (`x = (s_a − s_l)/(s_v − s_l)`), with the entry point into
/// the dome located exactly. No secondary table is used (ERRATA E-004).
pub fn hem_flux(fluid: &Fluid, a: &State, p_b: f64) -> Result<HemFlux> {
    match fluid {
        Fluid::Ideal(g) => {
            let (gm, pa) = (g.gamma, a.p);
            let r_crit = (2.0 / (gm + 1.0)).powf(gm / (gm - 1.0));
            let pt = p_b.max(pa * r_crit).min(pa);
            let r = pt / pa;
            let rho = a.rho * r.powf(1.0 / gm);
            let dh = g.cp() * a.t * (1.0 - r.powf((gm - 1.0) / gm));
            Ok(HemFlux {
                g_max: rho * (2.0 * dh.max(0.0)).sqrt(),
                p_throat: pt,
                choked: pt > p_b,
            })
        }
        Fluid::Table(_) => Isentrope::trace(fluid, a, p_b)?.maximize(),
    }
}

/// Law 4 (Dyer): `κ = √((p_a − p_b)/(p_sat − p_b))`,
/// `ṁ = κ/(1+κ) ṁ_SPI + 1/(1+κ) ṁ_HEM`. Pure SPI when `p_sat ≤ p_b`.
pub fn dyer(spi_flow: f64, hem_flow: f64, p_a: f64, p_b: f64, p_sat: f64) -> f64 {
    if !(p_sat > p_b) {
        return spi_flow;
    }
    let kappa = ((p_a - p_b) / (p_sat - p_b)).max(0.0).sqrt();
    kappa / (1.0 + kappa) * spi_flow + hem_flow / (1.0 + kappa)
}

/// The law `Auto` resolves to for an upstream state.
pub fn auto_law(fluid: &Fluid, a: &State) -> Law {
    let Some(tab) = fluid.table() else {
        return Law::Gas;
    };
    match a.phase {
        Phase::TwoPhase | Phase::Supercritical => Law::Hem,
        Phase::Liquid => match tab.p_sat(a.t) {
            Some(ps) if a.p - ps < NEAR_SATURATION * a.p => Law::Hem,
            _ => Law::Liquid,
        },
        Phase::Gas => match tab.saturation_p(a.p) {
            Some((t_sat, ..)) if a.t < (1.0 + NEAR_SATURATION) * t_sat => Law::Hem,
            _ => Law::Gas,
        },
    }
}

/// Mass flow through `cda` from upstream state `a` to downstream pressure
/// `p_b`, with the law resolved. Returns `(ṁ ≥ 0, law used)`.
pub fn mass_flow(
    fluid: &Fluid,
    a: &State,
    p_b: f64,
    cda: f64,
    opts: &RestrictionOpts,
) -> Result<(f64, Law)> {
    if !(cda > 0.0) || !(p_b < a.p) {
        return Ok((0.0, opts.law));
    }
    let law = match opts.law {
        Law::Auto => auto_law(fluid, a),
        l => l,
    };
    let mdot = match law {
        Law::Liquid => {
            let m = spi(cda, a.rho, a.p - p_b);
            match (opts.area, fluid.p_sat(a.t)) {
                (Some(area), Some(ps)) => m.min(cavitation_limit(opts.cc * area, a.rho, a.p, ps)),
                _ => m,
            }
        }
        Law::Gas => {
            // For a table fluid: the ideal-gas law with the local isentropic
            // exponent κ = ρc²/p and RT = p/ρ (ERRATA E-016).
            let gamma = match fluid {
                Fluid::Ideal(g) => g.gamma,
                Fluid::Table(_) => a.rho * a.c * a.c / a.p,
            };
            ideal_gas(cda, a.p, a.p / a.rho, gamma, p_b)
        }
        Law::Hem => cda * hem_flux(fluid, a, p_b)?.g_max,
        Law::Dyer => {
            let s = spi(cda, a.rho, a.p - p_b);
            let h = cda * hem_flux(fluid, a, p_b)?.g_max;
            match fluid.p_sat(a.t) {
                Some(ps) => dyer(s, h, a.p, p_b, ps),
                None => s,
            }
        }
        Law::Auto => unreachable!(),
    };
    Ok((mdot, law))
}

// ---------------------------------------------------------------------------- isentrope

/// Nodes per unit of ln p in single-phase segments.
const STEP_LN_P: f64 = 0.05;
/// Samples of the dome segment used to bracket the maximum.
const DOME_SAMPLES: usize = 64;

struct Isentrope<'a> {
    fluid: &'a Fluid,
    s: f64,
    h_ref: f64,
    p_a: f64,
    p_lo: f64,
    /// Single-phase nodes `(ln p, ρ, e)`, descending in p, starting at `p_a`.
    nodes: Vec<(f64, f64, f64)>,
    /// Pressure below which the isentrope is inside the dome.
    p_dome: Option<f64>,
}

impl<'a> Isentrope<'a> {
    fn trace(fluid: &'a Fluid, a: &State, p_b: f64) -> Result<Self> {
        let tab = fluid.table().expect("table fluid");
        let p_lo = p_b.max(tab.meta.p_min * (1.0 + 1e-6));
        let mut iso = Isentrope {
            fluid,
            s: a.s,
            h_ref: a.h,
            p_a: a.p,
            p_lo,
            nodes: vec![(a.p.ln(), a.rho, a.e)],
            p_dome: None,
        };
        if !(p_lo < a.p) {
            return Ok(iso);
        }
        if a.phase == Phase::TwoPhase {
            iso.p_dome = Some(a.p);
            iso.nodes.clear();
            // enthalpy of the closed form at p_a, so that G(p_a) = 0 exactly
            iso.h_ref = iso.dome_point(a.p).map(|(_, h)| h).unwrap_or(a.h);
            return Ok(iso);
        }
        let (q_end, mut q) = (p_lo.ln(), a.p.ln());
        let (mut rho, mut e) = (a.rho, a.e);
        while q > q_end {
            let q_next = (q - STEP_LN_P).max(q_end);
            let next = iso.rk4(q, rho, e, q_next)?;
            if iso.in_dome(q_next.exp()) {
                // locate the entry into the dome by bisection on the saturation line
                let (mut hi, mut lo) = (q, q_next);
                for _ in 0..60 {
                    let mid = 0.5 * (hi + lo);
                    if iso.in_dome(mid.exp()) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let (r_x, e_x) = iso.rk4(q, rho, e, hi)?;
                iso.nodes.push((hi, r_x, e_x));
                iso.p_dome = Some(lo.exp());
                return Ok(iso);
            }
            (rho, e) = next;
            q = q_next;
            iso.nodes.push((q, rho, e));
        }
        Ok(iso)
    }

    fn in_dome(&self, p: f64) -> bool {
        let tab = self.fluid.table().expect("table fluid");
        let sat = &tab.sat;
        match sat.theta_of_p(p) {
            Some(th) => {
                let (sl, sv) = (sat.ev(&sat.s_l, th).0, sat.ev(&sat.s_v, th).0);
                sl <= self.s && self.s <= sv
            }
            None => false,
        }
    }

    /// `(ρ, h)` on the isentrope inside the dome at pressure `p`.
    fn dome_point(&self, p: f64) -> Option<(f64, f64)> {
        let sat = &self.fluid.table()?.sat;
        let th = sat.theta_of_p(p)?;
        let (sl, sv) = (sat.ev(&sat.s_l, th).0, sat.ev(&sat.s_v, th).0);
        let x = ((self.s - sl) / (sv - sl)).clamp(0.0, 1.0);
        let (rl, rv) = (sat.ev(&sat.rho_l, th).0, sat.ev(&sat.rho_v, th).0);
        let (hl, hv) = (sat.ev(&sat.h_l, th).0, sat.ev(&sat.h_v, th).0);
        Some((1.0 / ((1.0 - x) / rl + x / rv), hl + x * (hv - hl)))
    }

    fn deriv(&self, q: f64, rho: f64, e: f64) -> Result<(f64, f64)> {
        let st = self.fluid.state(rho, e)?;
        let p = q.exp();
        let c2 = st.c * st.c;
        Ok((p / c2, p * p / (rho * rho * c2)))
    }

    fn rk4(&self, q0: f64, rho: f64, e: f64, q1: f64) -> Result<(f64, f64)> {
        let h = q1 - q0;
        let k1 = self.deriv(q0, rho, e)?;
        let k2 = self.deriv(q0 + 0.5 * h, rho + 0.5 * h * k1.0, e + 0.5 * h * k1.1)?;
        let k3 = self.deriv(q0 + 0.5 * h, rho + 0.5 * h * k2.0, e + 0.5 * h * k2.1)?;
        let k4 = self.deriv(q1, rho + h * k3.0, e + h * k3.1)?;
        Ok((
            rho + h / 6.0 * (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0),
            e + h / 6.0 * (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1),
        ))
    }

    /// Mass flux at throat pressure `p`.
    fn g(&self, p: f64) -> Result<f64> {
        let (rho, h) =
            match self.p_dome {
                Some(pd) if p <= pd => self.dome_point(p).ok_or_else(|| ValveError::Hem {
                    msg: format!("no saturation state at {p} Pa"),
                })?,
                _ => {
                    let q = p.ln();
                    // last node at or above p
                    let k = self.nodes.iter().rposition(|n| n.0 >= q).ok_or_else(|| {
                        ValveError::Hem {
                            msg: format!("throat pressure {p} Pa above the upstream pressure"),
                        }
                    })?;
                    let (q0, r0, e0) = self.nodes[k];
                    let (rho, e) = if q0 == q {
                        (r0, e0)
                    } else {
                        self.rk4(q0, r0, e0, q)?
                    };
                    let st = self.fluid.state(rho, e)?;
                    (rho, e + st.p / rho)
                }
            };
        Ok(rho * (2.0 * (self.h_ref - h).max(0.0)).sqrt())
    }

    fn maximize(&self) -> Result<HemFlux> {
        if !(self.p_lo < self.p_a) {
            return Ok(HemFlux {
                g_max: 0.0,
                p_throat: self.p_a,
                choked: false,
            });
        }
        // samples, descending in p
        let mut ps: Vec<f64> = self.nodes.iter().map(|n| n.0.exp()).collect();
        if let Some(pd) = self.p_dome {
            let (q0, q1) = (pd.ln(), self.p_lo.ln());
            ps.extend(
                (0..=DOME_SAMPLES).map(|k| (q0 + (q1 - q0) * k as f64 / DOME_SAMPLES as f64).exp()),
            );
        }
        // clamp: exp(ln p) can land an ulp outside the interval
        for p in &mut ps {
            *p = p.clamp(self.p_lo, self.p_a);
        }
        ps.sort_by(|a, b| b.total_cmp(a));
        ps.dedup();
        let gs: Vec<f64> = ps.iter().map(|&p| self.g(p)).collect::<Result<_>>()?;
        let j = (0..gs.len())
            .max_by(|&a, &b| gs[a].total_cmp(&gs[b]))
            .expect("at least one sample");
        if j + 1 == ps.len() {
            return Ok(HemFlux {
                g_max: gs[j],
                p_throat: ps[j],
                choked: false,
            });
        }
        // golden-section search in ln p on the bracket around the best sample
        let (mut a, mut b) = (ps[j + 1].ln(), ps[j.saturating_sub(1)].ln());
        let r = 0.5 * (5f64.sqrt() - 1.0);
        let mut x1 = b - r * (b - a);
        let mut x2 = a + r * (b - a);
        let (mut f1, mut f2) = (self.g(x1.exp())?, self.g(x2.exp())?);
        for _ in 0..80 {
            if f1 < f2 {
                a = x1;
                x1 = x2;
                f1 = f2;
                x2 = a + r * (b - a);
                f2 = self.g(x2.exp())?;
            } else {
                b = x2;
                x2 = x1;
                f2 = f1;
                x1 = b - r * (b - a);
                f1 = self.g(x1.exp())?;
            }
            if b - a < 1e-12 {
                break;
            }
        }
        let (gx, px) = if f1 > f2 {
            (f1, x1.exp())
        } else {
            (f2, x2.exp())
        };
        let (g_max, p_t) = if gx >= gs[j] {
            (gx, px)
        } else {
            (gs[j], ps[j])
        };
        Ok(HemFlux {
            g_max,
            p_throat: p_t,
            choked: p_t > self.p_lo * (1.0 + 1e-9),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use res_props::IdealGas;

    #[test]
    fn ideal_gas_law_is_continuous_at_choking() {
        let g: f64 = 1.4;
        let r_crit = (2.0 / (g + 1.0)).powf(g / (g - 1.0));
        let (pa, rt) = (1.0e6, 287.0 * 300.0);
        let below = ideal_gas(1e-4, pa, rt, g, pa * r_crit * (1.0 - 1e-9));
        let above = ideal_gas(1e-4, pa, rt, g, pa * r_crit * (1.0 + 1e-9));
        assert!((below / above - 1.0).abs() < 1e-6);
        assert_eq!(ideal_gas(1e-4, pa, rt, g, pa), 0.0);
    }

    #[test]
    fn hem_of_an_ideal_gas_is_the_gas_law() {
        let gas = IdealGas::air();
        let f = Fluid::ideal(gas.clone());
        let a = gas.state_pt(1.0e6, 300.0).unwrap();
        for pb in [0.9e6, 0.6e6, 0.2e6] {
            let hem = hem_flux(&f, &a, pb).unwrap().g_max;
            let law = ideal_gas(1.0, a.p, a.p / a.rho, gas.gamma, pb);
            assert!((hem / law - 1.0).abs() < 1e-12, "{pb}: {hem} vs {law}");
        }
    }

    #[test]
    fn dyer_limits() {
        assert_eq!(dyer(2.0, 1.0, 10.0, 1.0, 0.5), 2.0);
        // p_a = p_sat: κ = 1, equal weights
        assert!((dyer(2.0, 1.0, 5.0, 1.0, 5.0) - 1.5).abs() < 1e-15);
    }
}
