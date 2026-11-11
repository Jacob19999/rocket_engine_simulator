//! Saturation line and homogeneous-equilibrium (HEM) mixture relations.
//!
//! The line is tabulated on a uniform grid in `θ = √(1 − T/T_c)`: θ = 0 is the
//! critical point, θ = θ_max the triple point. In θ the coexistence densities
//! are regular at the critical point, which a grid in T is not.
//!
//! HEM inside the dome (spec 01 §3.1):
//! ```text
//! v = (1−x) v_l + x v_g        e = (1−x) e_l + x e_g        at T = T_sat(p)
//! ```

use crate::container::Container;
use crate::error::Result;

/// A 1D cubic-Hermite function on the uniform θ grid.
pub struct Herm1 {
    pub y: Vec<f64>,
    pub d: Vec<f64>,
}

/// HEM mixture evaluated at `(θ, v)`; the quality may lie outside [0, 1]
/// (analytic continuation used for the table's dome sheet).
#[derive(Clone, Copy, Debug)]
pub struct Hem {
    pub x: f64,
    /// Mixture internal energy.
    pub e: f64,
    /// `(∂e/∂θ)_v`; negative everywhere inside the dome.
    pub de_dtheta: f64,
    pub p: f64,
    pub dp_dtheta: f64,
    /// `e_lg / v_lg = T dp/dT − p` (Clapeyron).
    pub elg_vlg: f64,
}

pub struct Sat {
    n: usize,
    h: f64,
    pub theta_max: f64,
    /// Below this θ (closer to the critical point) CoolProp's saturation solver
    /// was not reliable and the table is an interpolation to the critical point.
    pub theta_reliable: f64,
    pub t_crit: f64,
    pub rho_crit: f64,
    pub p: Herm1,
    pub rho_l: Herm1,
    pub rho_v: Herm1,
    pub e_l: Herm1,
    pub e_v: Herm1,
    pub h_l: Herm1,
    pub h_v: Herm1,
    pub s_l: Herm1,
    pub s_v: Herm1,
    pub cp_l: Vec<f64>,
    pub cp_v: Vec<f64>,
    pub mu_l: Vec<f64>,
    pub mu_v: Vec<f64>,
    pub k_l: Vec<f64>,
    pub k_v: Vec<f64>,
}

impl Sat {
    pub fn from_container(c: &Container, t_crit: f64, rho_crit: f64) -> Result<Self> {
        let herm = |name: &str| -> Result<Herm1> {
            Ok(Herm1 {
                y: c.array(&format!("sat_{name}"))?,
                d: c.array(&format!("sat_d_{name}"))?,
            })
        };
        let sat = &c.header["sat"];
        let get = |k: &str| sat.get(k).and_then(serde_json::Value::as_f64);
        let (Some(theta_max), Some(theta_reliable)) = (get("theta_max"), get("theta_reliable"))
        else {
            return Err(crate::PropsError::Format {
                path: c.path.clone(),
                msg: "header.sat is incomplete".into(),
            });
        };
        let p = herm("p")?;
        let n = p.y.len();
        Ok(Self {
            n,
            h: theta_max / (n - 1) as f64,
            theta_max,
            theta_reliable,
            t_crit,
            rho_crit,
            p,
            rho_l: herm("rho_l")?,
            rho_v: herm("rho_v")?,
            e_l: herm("e_l")?,
            e_v: herm("e_v")?,
            h_l: herm("h_l")?,
            h_v: herm("h_v")?,
            s_l: herm("s_l")?,
            s_v: herm("s_v")?,
            cp_l: c.array("sat_cp_l")?,
            cp_v: c.array("sat_cp_v")?,
            mu_l: c.array("sat_mu_l")?,
            mu_v: c.array("sat_mu_v")?,
            k_l: c.array("sat_k_l")?,
            k_v: c.array("sat_k_v")?,
        })
    }

    #[inline]
    fn locate(&self, theta: f64) -> (usize, f64) {
        let s = theta.clamp(0.0, self.theta_max) / self.h;
        let k = (s as usize).min(self.n - 2);
        (k, s - k as f64)
    }

    /// Value and `d/dθ` of a Hermite function (θ clamped to the table).
    #[inline]
    pub fn ev(&self, f: &Herm1, theta: f64) -> (f64, f64) {
        let (k, t) = self.locate(theta);
        let (y0, y1, d0, d1) = (f.y[k], f.y[k + 1], f.d[k] * self.h, f.d[k + 1] * self.h);
        let (t2, t3) = (t * t, t * t * t);
        let val = (2.0 * t3 - 3.0 * t2 + 1.0) * y0
            + (t3 - 2.0 * t2 + t) * d0
            + (-2.0 * t3 + 3.0 * t2) * y1
            + (t3 - t2) * d1;
        let der = ((6.0 * t2 - 6.0 * t) * (y0 - y1)
            + (3.0 * t2 - 4.0 * t + 1.0) * d0
            + (3.0 * t2 - 2.0 * t) * d1)
            / self.h;
        (val, der)
    }

    /// Linear interpolation of a node array (transport properties).
    #[inline]
    pub fn lin(&self, f: &[f64], theta: f64) -> f64 {
        let (k, t) = self.locate(theta);
        (1.0 - t) * f[k] + t * f[k + 1]
    }

    #[inline]
    pub fn theta_of_t(&self, t: f64) -> f64 {
        (1.0 - t / self.t_crit).max(0.0).sqrt()
    }

    #[inline]
    pub fn t_of_theta(&self, theta: f64) -> f64 {
        self.t_crit * (1.0 - theta * theta)
    }

    /// Triple-point temperature end of the table.
    pub fn t_min(&self) -> f64 {
        self.t_of_theta(self.theta_max)
    }

    /// Solve `f(θ) = target` for a function monotone in θ. `None` if the
    /// target is outside the tabulated values.
    pub fn invert(&self, f: &Herm1, target: f64) -> Option<f64> {
        let increasing = f.y[self.n - 1] > f.y[0];
        let below = |y: f64| if increasing { y < target } else { y > target };
        if below(f.y[self.n - 1]) || !below(f.y[0]) && f.y[0] != target {
            return None;
        }
        // last node whose value is still "below" the target
        let (mut lo, mut hi) = (0usize, self.n - 1);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if below(f.y[mid]) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (mut a, mut b) = (lo as f64 * self.h, hi as f64 * self.h);
        let mut th = 0.5 * (a + b);
        for _ in 0..60 {
            let (y, d) = self.ev(f, th);
            if below(y) {
                a = th;
            } else {
                b = th;
            }
            let mut next = th - (y - target) / d;
            if !(next > a && next < b) {
                next = 0.5 * (a + b);
            }
            if (next - th).abs() <= 1e-15 * self.theta_max {
                return Some(next);
            }
            th = next;
        }
        Some(th)
    }

    /// θ of the saturation state at pressure `p` (`None` outside triple..critical).
    pub fn theta_of_p(&self, p: f64) -> Option<f64> {
        self.invert(&self.p, p)
    }

    /// θ*(ρ) at which the dome boundary has density ρ: saturated liquid for
    /// ρ ≥ ρ_c, saturated vapour below. `None` outside the coexistence range.
    pub fn theta_of_rho(&self, rho: f64) -> Option<f64> {
        if rho >= self.rho_crit {
            self.invert(&self.rho_l, rho)
        } else {
            self.invert(&self.rho_v, rho)
        }
    }

    /// Internal energy of the dome boundary at density ρ: a state `(ρ, e)` is
    /// two-phase iff `e < e_dome(ρ)`. `-∞` outside the coexistence densities.
    pub fn e_dome(&self, rho: f64) -> f64 {
        match self.theta_of_rho(rho) {
            Some(th) if rho >= self.rho_crit => self.ev(&self.e_l, th).0,
            Some(th) => self.ev(&self.e_v, th).0,
            None => f64::NEG_INFINITY,
        }
    }

    /// HEM mixture at `(θ, v)`.
    pub fn hem(&self, theta: f64, v: f64) -> Hem {
        let (rl, drl) = self.ev(&self.rho_l, theta);
        let (rv, drv) = self.ev(&self.rho_v, theta);
        let (el, del) = self.ev(&self.e_l, theta);
        let (ev, dev) = self.ev(&self.e_v, theta);
        let (p, dp) = self.ev(&self.p, theta);
        let (vl, vv) = (1.0 / rl, 1.0 / rv);
        let (dvl, dvv) = (-drl / (rl * rl), -drv / (rv * rv));
        let (vlg, elg) = (vv - vl, ev - el);
        let x = (v - vl) / vlg;
        let ratio = elg / vlg;
        Hem {
            x,
            e: el + x * elg,
            de_dtheta: (del + x * (dev - del)) - ratio * (dvl + x * (dvv - dvl)),
            p,
            dp_dtheta: dp,
            elg_vlg: ratio,
        }
    }

    /// Vapour quality of a two-phase state at `(θ, v)`.
    pub fn quality(&self, theta: f64, v: f64) -> f64 {
        let vl = 1.0 / self.ev(&self.rho_l, theta).0;
        let vv = 1.0 / self.ev(&self.rho_v, theta).0;
        (v - vl) / (vv - vl)
    }
}
