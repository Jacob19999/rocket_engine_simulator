//! Calorically perfect ideal gas behind the same `(ρ, e)` interface as the
//! real-fluid table.
//!
//! Spec 09 V1 (Sod shock tube) and V5 (tank blowdown) are stated for an ideal
//! gas with constant γ. The reference state is `e = c_v T` (e = 0 at T = 0),
//! and the entropy is `s = c_v ln T − R ln ρ`; only differences of `s` are
//! meaningful. Transport properties are constants supplied by the caller.

use crate::error::{PropsError, RangeReason, Result};
use crate::table::{Phase, State, Transport};

#[derive(Clone, Debug, PartialEq)]
pub struct IdealGas {
    pub name: String,
    /// Ratio of specific heats.
    pub gamma: f64,
    /// Specific gas constant, J/(kg·K).
    pub r: f64,
    /// Dynamic viscosity, Pa·s (constant).
    pub mu: f64,
    /// Thermal conductivity, W/(m·K) (constant).
    pub k: f64,
}

impl IdealGas {
    /// A gas with air-like transport properties (μ = 1.8e-5 Pa·s, k = 0.026 W/(m·K)).
    pub fn new(name: &str, gamma: f64, r: f64) -> Self {
        Self {
            name: name.to_string(),
            gamma,
            r,
            mu: 1.8e-5,
            k: 0.026,
        }
    }

    /// Dry air, γ = 1.4, R = 287.05 J/(kg·K).
    pub fn air() -> Self {
        Self::new("air (ideal)", 1.4, 287.05)
    }

    pub fn cv(&self) -> f64 {
        self.r / (self.gamma - 1.0)
    }

    pub fn cp(&self) -> f64 {
        self.gamma * self.cv()
    }

    pub fn state(&self, rho: f64, e: f64) -> Result<State> {
        if !(rho > 0.0) || !rho.is_finite() {
            return Err(PropsError::OutOfRange {
                rho,
                e,
                reason: RangeReason::Density,
            });
        }
        if !(e > 0.0) || !e.is_finite() {
            return Err(PropsError::OutOfRange {
                rho,
                e,
                reason: RangeReason::Energy,
            });
        }
        let g1 = self.gamma - 1.0;
        let p = g1 * rho * e;
        let t = e / self.cv();
        Ok(State {
            rho,
            e,
            p,
            t,
            c: (self.gamma * p / rho).sqrt(),
            x: 2.0,
            s: self.cv() * t.ln() - self.r * rho.ln(),
            h: self.gamma * e,
            phase: Phase::Gas,
            dp_drho: g1 * e,
            dp_de: g1 * rho,
            dt_drho: 0.0,
            dt_de: 1.0 / self.cv(),
        })
    }

    pub fn transport(&self) -> Transport {
        Transport {
            mu: self.mu,
            k: self.k,
            cp: self.cp(),
        }
    }

    pub fn state_pt(&self, p: f64, t: f64) -> Result<State> {
        self.state(p / (self.r * t), self.cv() * t)
    }

    pub fn state_ph(&self, p: f64, h: f64) -> Result<State> {
        let e = h / self.gamma;
        self.state(p / ((self.gamma - 1.0) * e), e)
    }

    pub fn state_ps(&self, p: f64, s: f64) -> Result<State> {
        // s = c_p ln T − R ln(p/R)
        let t = ((s + self.r * (p / self.r).ln()) / self.cp()).exp();
        self.state_pt(p, t)
    }

    /// `(2/(γ+1))^((γ+1)/(2(γ−1)))`, the choked-flow function.
    pub fn choke_factor(&self) -> f64 {
        let g = self.gamma;
        (2.0 / (g + 1.0)).powf((g + 1.0) / (2.0 * (g - 1.0)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identities_hold() {
        let g = IdealGas::air();
        let st = g.state_pt(1.0e5, 300.0).unwrap();
        assert!((st.p - 1.0e5).abs() < 1e-9);
        assert!((st.t - 300.0).abs() < 1e-12);
        let c2 = st.dp_drho + st.p / (st.rho * st.rho) * st.dp_de;
        assert!((c2.sqrt() / st.c - 1.0).abs() < 1e-14);
        let back = g.state_ps(3.0e4, st.s).unwrap();
        // isentropic: T2/T1 = (p2/p1)^((γ−1)/γ)
        let expect = 300.0 * (0.3f64).powf(0.4 / 1.4);
        assert!((back.t / expect - 1.0).abs() < 1e-12);
        let ph = g.state_ph(2.0e5, st.h).unwrap();
        assert!((ph.t - 300.0).abs() < 1e-9);
        assert!(g.state(1.0, -1.0).is_err());
    }
}
