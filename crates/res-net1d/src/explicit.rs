//! Explicit time integration: SSP-RK3 (spec 02 §3).
//!
//! ```text
//! U¹   = Uⁿ + Δt L(Uⁿ)
//! U²   = ¾ Uⁿ + ¼ (U¹ + Δt L(U¹))
//! Uⁿ⁺¹ = ⅓ Uⁿ + ⅔ (U² + Δt L(U²))
//! Δt   = CFL · min_i Δx_i/(|u_i| + c_i)
//! ```
//! Inside each Euler stage, friction (and wall heat) is point-implicit when
//! `Δt β > 0.1` (spec 02 §3), and each branch flow is advanced by an exact
//! implicit Euler step of its inertance equation with the stage's resistance
//! and impedances held (ERRATA E-014). Both keep the stage conservative.

use crate::net::{Link, Network, NodeKind};
use crate::rhs::{Ctx, Work};
use crate::Result;

/// Default CFL number (spec 02 §3).
pub const CFL_DEFAULT: f64 = 0.5;
/// Point-implicit threshold `Δt β` (spec 02 §3).
pub const POINT_IMPLICIT_THRESHOLD: f64 = 0.1;

/// Scratch buffers for one step.
pub struct RkBuffers {
    pub f: Vec<f64>,
    pub u1: Vec<f64>,
    pub u2: Vec<f64>,
    pub tmp: Vec<f64>,
}

impl RkBuffers {
    pub fn new(n: usize) -> Self {
        Self {
            f: vec![0.0; n],
            u1: vec![0.0; n],
            u2: vec![0.0; n],
            tmp: vec![0.0; n],
        }
    }
}

/// Solve `R m|m| + b m − c = 0` (`b > 0`, `R ≥ 0`) for `m`.
#[inline]
pub fn branch_quadratic(r: f64, b: f64, c: f64) -> f64 {
    if !r.is_finite() {
        return 0.0;
    }
    let s = c.signum();
    let ca = c.abs();
    s * 2.0 * ca / (b + (b * b + 4.0 * r * ca).sqrt())
}

impl Network {
    /// Largest stable explicit step for the state of the last `rhs` evaluation.
    pub fn explicit_dt(&self, ws: &Work, cfl: f64) -> f64 {
        let mut dt = f64::INFINITY;
        for (k, p) in self.pipes.iter().enumerate() {
            let pw = &ws.pipes[k];
            for i in 0..p.n {
                dt = dt.min(p.dx / (pw.u[i].abs() + pw.st[i].c));
            }
        }
        // a junction is a cell of length V/ΣA attached to its pipe ends
        for (j, n) in self.nodes.iter().enumerate() {
            if let NodeKind::Junction { volume } = n.kind {
                let area: f64 = n
                    .links
                    .iter()
                    .filter_map(|(_, l)| match *l {
                        Link::PipeEnd { pipe, end } => Some(self.pipes[pipe].end_area(end)),
                        _ => None,
                    })
                    .sum();
                if area > 0.0 {
                    dt = dt.min(volume / area / ws.nodes[j].st.c);
                }
            }
        }
        cfl * dt
    }

    /// One forward-Euler stage `out = u + Δt L(u)` with the point-implicit
    /// corrections; `f` must hold `L(u)` and `ws` the matching evaluation.
    /// Returns the `(mass, energy)` rates into the domain used by the stage.
    fn euler_stage(&self, dt: f64, u: &[f64], f: &[f64], ws: &Work, out: &mut [f64]) -> (f64, f64) {
        for i in 0..u.len() {
            out[i] = u[i] + dt * f[i];
        }
        let mut energy_in = ws.energy_in;
        for (k, p) in self.pipes.iter().enumerate() {
            let pw = &ws.pipes[k];
            for i in 0..p.n {
                let o = p.off + 3 * i;
                let b = pw.beta[i];
                if dt * b > POINT_IMPLICIT_THRESHOLD {
                    // (ρu)ⁿ⁺¹ = ((ρu)ⁿ + Δt R_other)/(1 + Δt β)
                    out[o + 1] = (u[o + 1] + dt * (f[o + 1] + b * u[o + 1])) / (1.0 + dt * b);
                }
                let [q, kappa] = pw.heat[i];
                if dt * kappa > POINT_IMPLICIT_THRESHOLD {
                    let q_eff = q / (1.0 + dt * kappa);
                    out[o + 2] = u[o + 2] + dt * (f[o + 2] - q + q_eff);
                    energy_in += (q_eff - q) * p.vol[i];
                }
            }
        }
        for (b, br) in self.branches.iter().enumerate() {
            let bw = &ws.branches[b];
            out[br.off] = if bw.closed {
                0.0
            } else {
                // la (m − m0)/Δt = Δp0 − z m − Δt ∂p/∂m (m − m0) − R m|m|: the node
                // pressures are frozen at the stage start, so the compliance term
                // acts on the change of this branch's flow only
                let m0 = u[br.off];
                let k = bw.la / dt + dt * bw.dp_dm;
                branch_quadratic(bw.r, bw.z + k, bw.dp0 + k * m0)
            };
        }
        (ws.mass_in, energy_in)
    }

    /// One SSP-RK3 step of size `dt` from `y` (in place). `f0` must hold
    /// `L(y)` evaluated with `ctx0` and `ws` that evaluation. Branch strokes
    /// are interpolated linearly between `x0` (start) and `x1` (end).
    /// Returns the `(mass, energy)` that entered the domain during the step.
    pub fn ssp_rk3(
        &self,
        ctx0: &Ctx,
        dt: f64,
        y: &mut [f64],
        x0: &[f64],
        x1: &[f64],
        ws: &mut Work,
        buf: &mut RkBuffers,
    ) -> Result<(f64, f64)> {
        let t = ctx0.t;
        let (m1, e1) = self.euler_stage(dt, y, &buf.f, ws, &mut buf.u1);

        let ctx1 = Ctx {
            t: t + dt,
            x: x1,
            dt,
            ..*ctx0
        };
        self.rhs(&ctx1, &buf.u1, &mut buf.f, ws)?;
        let (m2, e2) = self.euler_stage(dt, &buf.u1, &buf.f, ws, &mut buf.tmp);
        for ((u2, yi), ti) in buf.u2.iter_mut().zip(y.iter()).zip(&buf.tmp) {
            *u2 = 0.75 * yi + 0.25 * ti;
        }

        let xh: Vec<f64> = x0.iter().zip(x1).map(|(a, b)| 0.5 * (a + b)).collect();
        let ctx2 = Ctx {
            t: t + 0.5 * dt,
            x: &xh,
            dt,
            ..*ctx0
        };
        self.rhs(&ctx2, &buf.u2, &mut buf.f, ws)?;
        let (m3, e3) = self.euler_stage(dt, &buf.u2, &buf.f, ws, &mut buf.tmp);
        for (yi, ti) in y.iter_mut().zip(&buf.tmp) {
            *yi = *yi / 3.0 + 2.0 / 3.0 * ti;
        }
        Ok((
            dt * (m1 / 6.0 + m2 / 6.0 + 2.0 * m3 / 3.0),
            dt * (e1 / 6.0 + e2 / 6.0 + 2.0 * e3 / 3.0),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::branch_quadratic;

    #[test]
    fn quadratic_root() {
        for (r, b, c) in [
            (2.0, 3.0, 5.0),
            (2.0, 3.0, -5.0),
            (0.0, 3.0, 6.0),
            (1e12, 1.0, 1.0),
        ] {
            let m = branch_quadratic(r, b, c);
            let res = r * m * m.abs() + b * m - c;
            assert!(res.abs() < 1e-12 * (c.abs() + 1.0), "{r} {b} {c}: {m}");
        }
        assert_eq!(branch_quadratic(f64::INFINITY, 1.0, 1.0), 0.0);
    }
}
