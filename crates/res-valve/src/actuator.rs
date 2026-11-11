//! Valve actuators (spec 02 §6.2): command `x_cmd(t)` → stroke `x(t) ∈ [0, 1]`.
//!
//! * [`Model::Ideal`] — the stroke follows the command instantly.
//! * [`Model::Servo`] — electromechanical / hydraulic servo: 2nd-order with
//!   rate and acceleration limits, transport delay, backlash and quantization.
//! * [`Model::Pneumatic`] — pneumatic piston with a pilot solenoid, LuGre
//!   friction, flow force and inelastic hard stops.
//! * [`Model::Poppet`] — check / relief valve: the piston equation with the
//!   chamber pressure replaced by the pressure difference on the seat area.
//!
//! Actuator ODEs are advanced on their own internal step inside each flow
//! step with the flow-side inputs held ([`Inputs`]); see ERRATA E-018.

use serde::{Deserialize, Serialize};

use crate::restriction::ideal_gas;
use crate::{Result, ValveError};

// ---------------------------------------------------------------------------- command

/// Piecewise-linear command history with steps (two points at the same time).
#[derive(Clone, Debug, Default)]
pub struct Command {
    pts: Vec<(f64, f64)>,
}

impl Command {
    pub fn constant(v: f64) -> Self {
        Self {
            pts: vec![(f64::NEG_INFINITY, v)],
        }
    }

    /// Drop points after `t` (a newer command overrides the planned future).
    fn truncate_after(&mut self, t: f64) {
        let v = self.at(t);
        self.pts.retain(|p| p.0 <= t);
        if self.pts.last().is_none_or(|p| p.1 != v || p.0 < t) {
            self.pts.push((t, v));
        }
    }

    /// Step to `v` at `t`.
    pub fn set(&mut self, t: f64, v: f64) {
        self.truncate_after(t);
        self.pts.push((t, v));
    }

    /// Linear ramp from the value at `t` to `to` at `rate` (per second, > 0).
    pub fn ramp(&mut self, t: f64, to: f64, rate: f64) {
        self.truncate_after(t);
        let v0 = self.at(t);
        let dur = (to - v0).abs() / rate.abs().max(1e-300);
        self.pts.push((t + dur, to));
    }

    pub fn at(&self, t: f64) -> f64 {
        let n = self.pts.partition_point(|p| p.0 <= t);
        if n == 0 {
            return self.pts.first().map_or(0.0, |p| p.1);
        }
        let (t0, v0) = self.pts[n - 1];
        match self.pts.get(n) {
            Some(&(t1, v1)) if t1 > t0 && t0.is_finite() => v0 + (v1 - v0) * (t - t0) / (t1 - t0),
            _ => v0,
        }
    }

    /// Times at which the command has a step or a kink (hard step boundaries).
    pub fn breakpoints(&self) -> impl Iterator<Item = f64> + '_ {
        self.pts.iter().map(|p| p.0).filter(|t| t.is_finite())
    }
}

// ---------------------------------------------------------------------------- parameters

/// LuGre friction (spec 02 §6.2a).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LuGre {
    /// Bristle stiffness σ0, N/m.
    pub sigma0: f64,
    /// Bristle damping σ1, N·s/m.
    pub sigma1: f64,
    /// Viscous friction σ2, N·s/m.
    pub sigma2: f64,
    /// Coulomb friction force F_c, N.
    pub f_coulomb: f64,
    /// Static (breakaway) friction force F_s, N.
    pub f_static: f64,
    /// Stribeck velocity v_s, m/s.
    pub v_stribeck: f64,
}

impl LuGre {
    /// `(dz/dt, F_fric)`.
    #[inline]
    pub fn eval(&self, v: f64, z: f64) -> (f64, f64) {
        let g = self.f_coulomb
            + (self.f_static - self.f_coulomb) * (-(v / self.v_stribeck).powi(2)).exp();
        let dz = if g > 0.0 {
            v - self.sigma0 * v.abs() * z / g
        } else {
            0.0
        };
        (dz, self.sigma0 * z + self.sigma1 * dz + self.sigma2 * v)
    }
}

/// Pneumatic piston with a pilot solenoid (spec 02 §6.2a).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pneumatic {
    /// Solenoid transport delay t_d, s.
    pub t_delay: f64,
    /// Pilot spool time constant τ_sol, s.
    pub tau_sol: f64,
    /// Actuation gas supply pressure, Pa.
    pub p_supply: f64,
    /// Actuation gas temperature T (isothermal supply), K.
    pub t_gas: f64,
    /// Actuation gas γ.
    pub gamma: f64,
    /// Actuation gas constant R, J/(kg·K).
    pub r_gas: f64,
    /// Pilot effective area (supply fully open / exhaust fully open), m².
    pub cda_pilot: f64,
    /// Piston area A_p, m².
    pub piston_area: f64,
    /// Chamber volume at zero stroke, m³.
    pub v_dead: f64,
    /// Full stroke x_max, m.
    pub stroke: f64,
    /// Moving mass m_p, kg.
    pub mass: f64,
    /// Return spring rate k_s, N/m.
    pub spring_rate: f64,
    /// Spring pre-compression x_pre, m.
    pub preload: f64,
    pub friction: LuGre,
    /// Flow-force jet angle θ_jet, degrees (spec 02 §6.2a, `[VERIFY]`).
    pub jet_angle_deg: f64,
}

/// Servo actuator (spec 02 §6.2b). Angles are in stroke units (0..1).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Servo {
    /// Natural frequency ω_n, rad/s.
    pub omega_n: f64,
    /// Damping ratio ζ.
    pub zeta: f64,
    /// Command transport delay t_d, s.
    pub t_delay: f64,
    /// Rate limit |θ̇| ≤ θ̇_max, stroke/s.
    pub rate_max: f64,
    /// Acceleration limit |θ̈| ≤ θ̈_max, stroke/s².
    pub accel_max: f64,
    /// Backlash dead band b on the output, stroke.
    pub backlash: f64,
    /// Output position quantum, stroke (0: none).
    pub quantization: f64,
}

/// Check / relief valve poppet (spec 02 §6.2c).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Poppet {
    /// Seat area on which the pressure difference acts, m².
    pub seat_area: f64,
    /// Full lift, m.
    pub lift_max: f64,
    /// Moving mass, kg.
    pub mass: f64,
    /// Spring rate, N/m.
    pub spring_rate: f64,
    /// Spring pre-compression, m (`k x_pre = A_seat Δp_crack`).
    pub preload: f64,
    /// Viscous damping, N·s/m.
    pub damping: f64,
    /// Flow-force jet angle, degrees.
    pub jet_angle_deg: f64,
}

impl Poppet {
    /// Poppet that cracks at `dp_crack` and is fully open at `dp_full`, with
    /// damping ratio `zeta`.
    pub fn from_pressures(
        seat_area: f64,
        lift_max: f64,
        mass: f64,
        dp_crack: f64,
        dp_full: f64,
        zeta: f64,
        jet_angle_deg: f64,
    ) -> Self {
        let k = seat_area * (dp_full - dp_crack) / lift_max;
        Self {
            seat_area,
            lift_max,
            mass,
            spring_rate: k,
            preload: seat_area * dp_crack / k,
            damping: 2.0 * zeta * (k * mass).sqrt(),
            jet_angle_deg,
        }
    }
}

/// Default parameter sets (`data/valves/*.json`), compiled in.
pub mod defaults {
    use super::*;

    #[derive(Deserialize)]
    struct File<P> {
        params: P,
    }

    fn load<P: for<'de> Deserialize<'de>>(text: &str) -> P {
        serde_json::from_str::<File<P>>(text)
            .expect("compiled-in valve default is valid")
            .params
    }

    pub fn pneumatic() -> Pneumatic {
        load(include_str!("../../../data/valves/pneumatic_main.json"))
    }

    pub fn servo() -> Servo {
        load(include_str!("../../../data/valves/servo_throttle.json"))
    }
}

/// Merge a JSON object of overrides into a default parameter set.
pub fn with_overrides<P>(base: P, overrides: Option<&serde_json::Value>) -> Result<P>
where
    P: Serialize + for<'de> Deserialize<'de>,
{
    let Some(ov) = overrides else {
        return Ok(base);
    };
    let mut v = serde_json::to_value(&base).map_err(|e| ValveError::Param(e.to_string()))?;
    merge(&mut v, ov);
    serde_json::from_value(v).map_err(|e| ValveError::Param(format!("actuator parameters: {e}")))
}

fn merge(dst: &mut serde_json::Value, src: &serde_json::Value) {
    match (dst, src) {
        (serde_json::Value::Object(d), serde_json::Value::Object(s)) => {
            for (k, v) in s {
                merge(d.entry(k.clone()).or_insert(serde_json::Value::Null), v);
            }
        }
        (d, s) => *d = s.clone(),
    }
}

// ---------------------------------------------------------------------------- actuator

#[derive(Clone, Debug, PartialEq)]
pub enum Model {
    Ideal,
    Servo(Servo),
    Pneumatic(Pneumatic),
    Poppet(Poppet),
}

/// Flow-side inputs, held over one flow step.
#[derive(Clone, Copy, Debug, Default)]
pub struct Inputs {
    /// Pressure at port a, Pa.
    pub p_a: f64,
    /// Pressure at port b, Pa.
    pub p_b: f64,
    /// Ambient (vent) pressure, Pa.
    pub p_amb: f64,
}

#[derive(Clone, Debug)]
pub struct Actuator {
    pub model: Model,
    pub cmd: Command,
    y: [f64; 5],
    /// Servo output after backlash, before quantization.
    out: f64,
    /// Internal step, s.
    pub dt_internal: f64,
}

/// Signed ideal-gas flow from `p_1` to `p_2` (isothermal supply gas `rt = R T`).
fn gas_flow(cda: f64, p1: f64, p2: f64, rt: f64, gamma: f64) -> f64 {
    if p1 >= p2 {
        ideal_gas(cda, p1, rt, gamma, p2)
    } else {
        -ideal_gas(cda, p2, rt, gamma, p1)
    }
}

/// Velocity and acceleration with inelastic stops at `lo` and `hi`: on a stop,
/// a force pressing into it is taken by the contact.
#[inline]
fn stops(x: f64, v: f64, f: f64, m: f64, lo: f64, hi: f64) -> (f64, f64) {
    if (x <= lo && v <= 0.0 && f <= 0.0) || (x >= hi && v >= 0.0 && f >= 0.0) {
        (0.0, 0.0)
    } else {
        (v, f / m)
    }
}

impl Actuator {
    /// Actuator at rest at stroke `x0` (0..1) with command `x0`.
    pub fn new(model: Model, x0: f64, p_amb: f64) -> Result<Self> {
        let x0 = x0.clamp(0.0, 1.0);
        let (y, dt) = match &model {
            Model::Ideal => ([x0, 0.0, 0.0, 0.0, 0.0], f64::INFINITY),
            Model::Servo(s) => {
                if !(s.omega_n > 0.0 && s.zeta >= 0.0) {
                    return Err(ValveError::Param("servo omega_n must be > 0".into()));
                }
                ([x0, 0.0, 0.0, 0.0, 0.0], (0.02 / s.omega_n).min(1e-4))
            }
            Model::Pneumatic(p) => {
                let open = x0 > 0.5;
                (
                    if open {
                        [1.0, p.p_supply, p.stroke, 0.0, 0.0]
                    } else {
                        [0.0, p_amb, 0.0, 0.0, 0.0]
                    },
                    1e-5,
                )
            }
            Model::Poppet(p) => ([x0 * p.lift_max, 0.0, 0.0, 0.0, 0.0], 1e-5),
        };
        Ok(Self {
            model,
            cmd: Command::constant(x0),
            y,
            out: x0,
            dt_internal: dt,
        })
    }

    /// Current stroke, 0..1.
    pub fn position(&self) -> f64 {
        match &self.model {
            Model::Ideal => self.y[0],
            Model::Servo(s) => {
                let x = if s.quantization > 0.0 {
                    (self.out / s.quantization).round() * s.quantization
                } else {
                    self.out
                };
                x.clamp(0.0, 1.0)
            }
            Model::Pneumatic(p) => (self.y[2] / p.stroke).clamp(0.0, 1.0),
            Model::Poppet(p) => (self.y[0] / p.lift_max).clamp(0.0, 1.0),
        }
    }

    /// Internal state (for output and tests): servo `[θ, θ̇]`, pneumatic
    /// `[s, p_act, x, ẋ, z]`, poppet `[x, ẋ, z]`.
    pub fn state(&self) -> &[f64] {
        match &self.model {
            Model::Ideal => &self.y[..1],
            Model::Servo(_) => &self.y[..2],
            Model::Pneumatic(_) => &self.y[..5],
            Model::Poppet(_) => &self.y[..3],
        }
    }

    fn derivs(&self, t: f64, y: &[f64; 5], inp: &Inputs, cda_of: &dyn Fn(f64) -> f64) -> [f64; 5] {
        let mut d = [0.0; 5];
        match &self.model {
            Model::Ideal => {}
            Model::Servo(s) => {
                let tc = self.cmd.at(t - s.t_delay).clamp(0.0, 1.0);
                let (th, w) = (y[0], y[1]);
                let wn = s.omega_n;
                let mut a =
                    (wn * wn * (tc - th) - 2.0 * s.zeta * wn * w).clamp(-s.accel_max, s.accel_max);
                if (w >= s.rate_max && a > 0.0) || (w <= -s.rate_max && a < 0.0) {
                    a = 0.0;
                }
                let (dx, dv) = stops(th, w, a, 1.0, 0.0, 1.0);
                d[0] = dx;
                d[1] = dv;
            }
            Model::Pneumatic(p) => {
                let (s, pact, x, v, z) = (y[0], y[1], y[2], y[3], y[4]);
                let s_cmd = if self.cmd.at(t - p.t_delay) > 0.5 {
                    1.0
                } else {
                    0.0
                };
                d[0] = (s_cmd - s) / p.tau_sol;
                let rt = p.r_gas * p.t_gas;
                let s_c = s.clamp(0.0, 1.0);
                let m_in = gas_flow(p.cda_pilot * s_c, p.p_supply, pact, rt, p.gamma);
                let m_ex = gas_flow(p.cda_pilot * (1.0 - s_c), pact, inp.p_amb, rt, p.gamma);
                let vol = p.v_dead + p.piston_area * x;
                d[1] = p.gamma / vol * (rt * (m_in - m_ex) - pact * p.piston_area * v);
                let f_flow = 2.0
                    * cda_of(x / p.stroke)
                    * (inp.p_a - inp.p_b).abs()
                    * p.jet_angle_deg.to_radians().cos();
                let (dz, f_fric) = p.friction.eval(v, z);
                let f = p.piston_area * (pact - inp.p_amb)
                    - p.spring_rate * (x + p.preload)
                    - f_fric
                    - f_flow;
                let (dx, dv) = stops(x, v, f, p.mass, 0.0, p.stroke);
                d[2] = dx;
                d[3] = dv;
                d[4] = if dx == 0.0 { 0.0 } else { dz };
            }
            Model::Poppet(p) => {
                let (x, v) = (y[0], y[1]);
                let dp = inp.p_a - inp.p_b;
                let f_flow =
                    2.0 * cda_of(x / p.lift_max) * dp.abs() * p.jet_angle_deg.to_radians().cos();
                let f = p.seat_area * dp - p.spring_rate * (x + p.preload) - p.damping * v - f_flow;
                let (dx, dv) = stops(x, v, f, p.mass, 0.0, p.lift_max);
                d[0] = dx;
                d[1] = dv;
            }
        }
        d
    }

    /// Inelastic stops: positions are clamped and the velocity into a stop is zeroed.
    fn project(&mut self) {
        let (ix, iv, hi) = match &self.model {
            Model::Ideal => return,
            Model::Servo(s) => {
                self.y[1] = self.y[1].clamp(-s.rate_max, s.rate_max);
                (0, 1, 1.0)
            }
            Model::Pneumatic(p) => (2, 3, p.stroke),
            Model::Poppet(p) => (0, 1, p.lift_max),
        };
        if self.y[ix] <= 0.0 {
            self.y[ix] = 0.0;
            self.y[iv] = self.y[iv].max(0.0);
        } else if self.y[ix] >= hi {
            self.y[ix] = hi;
            self.y[iv] = self.y[iv].min(0.0);
        }
        if let Model::Servo(s) = &self.model {
            let half = 0.5 * s.backlash;
            let th = self.y[0];
            if th - self.out > half {
                self.out = th - half;
            } else if self.out - th > half {
                self.out = th + half;
            }
        }
    }

    /// Advance from `t0` by `dt` with inputs held. `cda_of(x)` is the valve's
    /// effective area at stroke `x` (for the flow force).
    pub fn advance(&mut self, t0: f64, dt: f64, inp: &Inputs, cda_of: &dyn Fn(f64) -> f64) {
        if let Model::Ideal = self.model {
            self.y[0] = self.cmd.at(t0 + dt).clamp(0.0, 1.0);
            return;
        }
        if !(dt > 0.0) {
            return;
        }
        let n = (dt / self.dt_internal).ceil().max(1.0) as usize;
        let h = dt / n as f64;
        for k in 0..n {
            let t = t0 + k as f64 * h;
            let y0 = self.y;
            let k1 = self.derivs(t, &y0, inp, cda_of);
            let y1 = std::array::from_fn(|i| y0[i] + 0.5 * h * k1[i]);
            let k2 = self.derivs(t + 0.5 * h, &y1, inp, cda_of);
            let y2 = std::array::from_fn(|i| y0[i] + 0.5 * h * k2[i]);
            let k3 = self.derivs(t + 0.5 * h, &y2, inp, cda_of);
            let y3 = std::array::from_fn(|i| y0[i] + h * k3[i]);
            let k4 = self.derivs(t + h, &y3, inp, cda_of);
            self.y = std::array::from_fn(|i| {
                y0[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            });
            self.project();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_steps_and_ramps() {
        let mut c = Command::constant(0.0);
        c.set(1.0, 1.0);
        assert_eq!(c.at(0.5), 0.0);
        assert_eq!(c.at(1.0), 1.0);
        c.ramp(2.0, 0.0, 2.0);
        assert_eq!(c.at(1.5), 1.0);
        assert!((c.at(2.25) - 0.5).abs() < 1e-15);
        assert_eq!(c.at(3.0), 0.0);
        let bp: Vec<f64> = c.breakpoints().collect();
        assert!(bp.contains(&1.0) && bp.contains(&2.5));
    }

    #[test]
    fn defaults_load() {
        let p = defaults::pneumatic();
        assert!(p.stroke > 0.0 && p.piston_area > 0.0);
        let s = defaults::servo();
        assert!(s.omega_n > 0.0);
        let o = with_overrides(s, Some(&serde_json::json!({"omega_n": 80.0}))).unwrap();
        assert_eq!(o.omega_n, 80.0);
        assert!(with_overrides(s, Some(&serde_json::json!({"bogus": 1.0}))).is_err());
    }

    #[test]
    fn pneumatic_valve_opens_and_closes() {
        let mut a = Actuator::new(Model::Pneumatic(defaults::pneumatic()), 0.0, 1.0e5).unwrap();
        a.cmd.set(0.0, 1.0);
        let inp = Inputs {
            p_a: 1.0e5,
            p_b: 1.0e5,
            p_amb: 1.0e5,
        };
        let mut t = 0.0;
        while t < 0.3 {
            a.advance(t, 1e-3, &inp, &|_| 0.0);
            t += 1e-3;
        }
        assert_eq!(a.position(), 1.0);
        a.cmd.set(t, 0.0);
        for _ in 0..500 {
            a.advance(t, 1e-3, &inp, &|_| 0.0);
            t += 1e-3;
        }
        assert_eq!(a.position(), 0.0);
    }
}
