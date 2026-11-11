//! Time-stepping driver (spec 02 §3): explicit, implicit or auto mode,
//! actuator sub-cycling, hard step boundaries, step-size control and the
//! per-step conservation check (PLAN §5 rule 4).

use serde::Deserialize;

use res_valve::{Actuator, Inputs};

use crate::explicit::{RkBuffers, CFL_DEFAULT};
use crate::implicit::{algebraic_rows, steady, Bdf2, SteadyReport, StepOutcome};
use crate::net::Network;
use crate::rhs::{Ctx, Work};
use crate::{NetError, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Mode {
    Explicit,
    Implicit,
    /// Implicit, explicit for `auto_window` after any valve command (spec 02 §3).
    #[default]
    Auto,
}

/// Conservation tolerance per explicit step (PLAN §5 rule 4).
pub const CONSERVATION_TOL_EXPLICIT: f64 = 1e-10;
/// Conservation tolerance per converged implicit step (PLAN §5 rule 4).
pub const CONSERVATION_TOL_IMPLICIT: f64 = 1e-8;
/// First pseudo steps of the steady solve, in units of the explicit CFL step,
/// tried in turn until one converges.
pub const STEADY_FIRST_STEPS: [f64; 4] = [10.0, 1.0, 100.0, 0.1];

#[derive(Clone, Debug)]
pub struct SolverOptions {
    pub mode: Mode,
    pub cfl: f64,
    /// Local error tolerance of the implicit step (spec 02 §3).
    pub rtol: f64,
    /// First implicit step; `None`: 10 explicit steps.
    pub dt_init: Option<f64>,
    pub dt_max: f64,
    /// Abort when the step falls below this.
    pub dt_min: f64,
    /// Explicit window after a valve command in auto mode, s.
    pub auto_window: f64,
    /// Maximum step growth factor (spec 02 §3).
    pub growth: f64,
}

impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            mode: Mode::Auto,
            cfl: CFL_DEFAULT,
            rtol: 1e-4,
            dt_init: None,
            dt_max: 0.01,
            dt_min: 1e-12,
            auto_window: 0.05,
            growth: 1.5,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub steps: u64,
    pub explicit_steps: u64,
    pub implicit_steps: u64,
    pub rejected: u64,
    pub newton_iterations: u64,
    pub jacobian_evals: u64,
    /// Largest per-step conservation error, relative.
    pub max_mass_error: f64,
    pub max_energy_error: f64,
    pub dt_min_used: f64,
    pub dt_max_used: f64,
}

#[derive(Clone, Debug)]
pub struct SimEvent {
    pub t: f64,
    pub kind: String,
    pub source: String,
    pub message: String,
}

/// Called after every accepted step with `(sim, t_prev, y_prev)`.
pub type Observer<'o> = dyn FnMut(&Sim, f64, &[f64]) -> Result<()> + 'o;

/// Ambient pressure as a function of time.
pub type AmbientFn<'a> = Box<dyn Fn(f64) -> f64 + 'a>;

pub struct Sim<'a> {
    pub net: &'a Network,
    pub t: f64,
    pub y: Vec<f64>,
    /// One per branch that has one (`Branch::actuator` indexes this).
    pub actuators: Vec<Actuator>,
    pub ws: Work,
    pub p_amb: AmbientFn<'a>,
    pub opts: SolverOptions,
    pub stats: Stats,
    pub events: Vec<SimEvent>,
    rk: RkBuffers,
    bdf: Option<Bdf2>,
    dt_next: Option<f64>,
    /// Last state of an accepted implicit step for linear extrapolation.
    explicit_until: f64,
    last_mode_explicit: Option<bool>,
}

fn rel(a: f64, scale: f64) -> f64 {
    if scale > 0.0 {
        a.abs() / scale
    } else {
        a.abs()
    }
}

impl<'a> Sim<'a> {
    pub fn new(
        net: &'a Network,
        y0: Vec<f64>,
        actuators: Vec<Actuator>,
        p_amb: AmbientFn<'a>,
        opts: SolverOptions,
    ) -> Self {
        Self {
            net,
            t: 0.0,
            y: y0,
            actuators,
            ws: Work::new(net),
            p_amb,
            opts,
            stats: Stats {
                dt_min_used: f64::INFINITY,
                ..Stats::default()
            },
            events: Vec::new(),
            rk: RkBuffers::new(net.n_state),
            bdf: None,
            dt_next: None,
            explicit_until: f64::NEG_INFINITY,
            last_mode_explicit: None,
        }
    }

    fn event(&mut self, kind: &str, source: &str, message: String) {
        self.events.push(SimEvent {
            t: self.t,
            kind: kind.into(),
            source: source.into(),
            message,
        });
    }

    /// Stroke of each branch (orifices: 1).
    pub fn positions(&self) -> Vec<f64> {
        self.net
            .branches
            .iter()
            .map(|b| b.actuator.map_or(1.0, |a| self.actuators[a].position()))
            .collect()
    }

    /// Evaluate `f` at the current state (fills `ws`).
    pub fn evaluate(&mut self, explicit: bool) -> Result<()> {
        let x = self.positions();
        let ctx = Ctx {
            t: self.t,
            p_amb: (self.p_amb)(self.t),
            x: &x,
            explicit,
            freeze_tanks: false,
            dt: 0.0,
        };
        let mut f = std::mem::take(&mut self.rk.f);
        let r = self.net.rhs(&ctx, &self.y, &mut f, &mut self.ws);
        self.rk.f = f;
        r
    }

    /// Steady state with tanks held fixed and actuators at their current strokes.
    pub fn solve_steady(&mut self, max_iter: usize) -> Result<SteadyReport> {
        self.evaluate(false)?;
        let dt_cfl = self.net.explicit_dt(&self.ws, self.opts.cfl);
        let x = self.positions();
        let ctx = Ctx {
            t: self.t,
            p_amb: (self.p_amb)(self.t),
            x: &x,
            explicit: false,
            freeze_tanks: true,
            dt: 0.0,
        };
        // The pseudo-transient path can lock into a cycle across a switch of a
        // law (e.g. a cavitation limit); restart from the initial state with a
        // different first pseudo step (ERRATA E-020).
        let y_init = self.y.clone();
        let mut rep = SteadyReport::default();
        let mut total = 0;
        let mut used = 0.0;
        for factor in STEADY_FIRST_STEPS {
            self.y.copy_from_slice(&y_init);
            used = factor;
            rep = steady(
                self.net,
                &ctx,
                &mut self.y,
                factor * dt_cfl,
                max_iter,
                &mut self.ws,
            )?;
            total += rep.iterations;
            if rep.converged {
                break;
            }
        }
        self.event(
            "solver",
            "steady",
            format!(
                "steady state {} after {} iterations, first pseudo step {used} × CFL step (residual {:.3e} → {:.3e})",
                if rep.converged { "converged" } else { "NOT converged" },
                total,
                rep.residuals.first().copied().unwrap_or(f64::NAN),
                rep.residuals.last().copied().unwrap_or(f64::NAN)
            ),
        );
        self.bdf = None;
        Ok(rep)
    }

    fn advance_actuators(&mut self, t: f64, dt: f64) {
        let p_amb = (self.p_amb)(t);
        for br in &self.net.branches {
            if let Some(a) = br.actuator {
                let bw = &self.ws.branches[self.net.branch_index(&br.id).expect("branch")];
                let inp = Inputs {
                    p_a: bw.p_side[0],
                    p_b: bw.p_side[1],
                    p_amb,
                };
                self.actuators[a].advance(t, dt, &inp, &|x| br.cda(x));
            }
        }
    }

    /// Next time after `t` at which a command changes (hard step boundary).
    fn next_breakpoint(&self, t: f64) -> Option<f64> {
        self.actuators
            .iter()
            .flat_map(|a| a.cmd.breakpoints())
            .filter(|&b| b > t * (1.0 + 1e-15) + 1e-15)
            .min_by(f64::total_cmp)
    }

    fn use_explicit(&mut self) -> bool {
        match self.opts.mode {
            Mode::Explicit => true,
            Mode::Implicit => false,
            Mode::Auto => {
                let t = self.t;
                let recent = self
                    .actuators
                    .iter()
                    .flat_map(|a| a.cmd.breakpoints())
                    .filter(|&b| b <= t + 1e-15)
                    .fold(f64::NEG_INFINITY, f64::max);
                self.explicit_until = self.explicit_until.max(recent + self.opts.auto_window);
                t < self.explicit_until
            }
        }
    }

    /// Advance by one accepted step, not beyond `t_limit`.
    pub fn step(&mut self, t_limit: f64) -> Result<()> {
        let explicit = self.use_explicit();
        if self.last_mode_explicit != Some(explicit) {
            if self.last_mode_explicit.is_some() {
                self.event(
                    "solver",
                    "mode",
                    format!(
                        "switch to {}",
                        if explicit { "explicit" } else { "implicit" }
                    ),
                );
            }
            self.last_mode_explicit = Some(explicit);
            self.bdf = None;
            self.dt_next = None;
        }
        let limit = match self.next_breakpoint(self.t) {
            Some(b) if b < t_limit => b,
            _ => t_limit,
        };
        if explicit {
            self.step_explicit(limit)
        } else {
            self.step_implicit(limit)
        }
    }

    fn step_explicit(&mut self, limit: f64) -> Result<()> {
        self.evaluate(true)?;
        // networks without pipes or junctions have no CFL limit: dt_max bounds the step
        let mut dt = self
            .net
            .explicit_dt(&self.ws, self.opts.cfl)
            .min(self.opts.dt_max);
        if self.t + dt > limit || limit - (self.t + dt) < 1e-3 * dt {
            dt = limit - self.t;
        }
        let y0 = self.y.clone();
        let acts0 = self.actuators.clone();
        let (m0, e0) = (self.net.total_mass(&y0), self.net.total_energy(&y0));
        let (ms, es) = self.scales_me(&y0);
        for attempt in 0..5 {
            let x0 = self.positions();
            self.advance_actuators(self.t, dt);
            let x1 = self.positions();
            let ctx = Ctx {
                t: self.t,
                p_amb: (self.p_amb)(self.t),
                x: &x0,
                explicit: true,
                freeze_tanks: false,
                dt,
            };
            match self
                .net
                .ssp_rk3(&ctx, dt, &mut self.y, &x0, &x1, &mut self.ws, &mut self.rk)
            {
                Ok((dm, de)) => {
                    let em = rel(self.net.total_mass(&self.y) - m0 - dm, ms);
                    let ee = rel(self.net.total_energy(&self.y) - e0 - de, es);
                    self.stats.max_mass_error = self.stats.max_mass_error.max(em);
                    self.stats.max_energy_error = self.stats.max_energy_error.max(ee);
                    self.t += dt;
                    self.stats.steps += 1;
                    self.stats.explicit_steps += 1;
                    self.stats.dt_min_used = self.stats.dt_min_used.min(dt);
                    self.stats.dt_max_used = self.stats.dt_max_used.max(dt);
                    return Ok(());
                }
                Err(err) => {
                    self.y.copy_from_slice(&y0);
                    self.actuators = acts0.clone();
                    self.stats.rejected += 1;
                    if attempt == 4 {
                        return Err(err);
                    }
                    self.event(
                        "warning",
                        "explicit",
                        format!("step of {dt:.3e} s rejected ({err}); halving"),
                    );
                    dt *= 0.5;
                    self.evaluate(true)?;
                }
            }
        }
        unreachable!()
    }

    /// Mass and energy magnitudes for relative conservation errors.
    fn scales_me(&self, y: &[f64]) -> (f64, f64) {
        let net = self.net;
        let mut e = 0.0;
        for p in &net.pipes {
            for i in 0..p.n {
                e += (y[p.off + 3 * i + 2] * p.vol[i]).abs();
            }
        }
        for n in &net.nodes {
            match n.kind {
                crate::net::NodeKind::Junction { .. } => e += y[n.off + 1].abs(),
                crate::net::NodeKind::Tank(_) => e += y[n.off + 3].abs(),
                _ => {}
            }
        }
        (net.total_mass(y).abs(), e)
    }

    fn step_implicit(&mut self, limit: f64) -> Result<()> {
        if self.bdf.is_none() {
            self.bdf = Some(Bdf2::new(self.net)?);
        }
        self.evaluate(false)?;
        let f_n = self.rk.f.clone();
        let mut dt = match self.dt_next {
            Some(d) => d,
            None => self
                .opts
                .dt_init
                .unwrap_or(10.0 * self.net.explicit_dt(&self.ws, self.opts.cfl)),
        }
        .min(self.opts.dt_max);
        let y_n = self.y.clone();
        let scales = self.net.scales(&y_n);
        let acts0 = self.actuators.clone();
        let (ms, _) = self.scales_me(&y_n);
        let mut y = vec![0.0; y_n.len()];
        loop {
            let mut hit_limit = false;
            if self.t + dt >= limit || limit - (self.t + dt) < 1e-3 * dt {
                dt = limit - self.t;
                hit_limit = true;
            }
            if dt < self.opts.dt_min {
                return Err(NetError::Solver(format!(
                    "implicit step fell below {:.1e} s at t = {}",
                    self.opts.dt_min, self.t
                )));
            }
            self.actuators = acts0.clone();
            self.advance_actuators(self.t, dt);
            let x1 = self.positions();
            let bdf = self.bdf.as_mut().expect("bdf");
            // predictor and error reference
            let pred: Vec<f64> = match &bdf.history {
                Some((ym1, dtm1)) => {
                    let w = dt / dtm1;
                    (0..y.len())
                        .map(|i| y_n[i] + w * (y_n[i] - ym1[i]))
                        .collect()
                }
                None => (0..y.len()).map(|i| y_n[i] + dt * f_n[i]).collect(),
            };
            if bdf.history.is_some() {
                y.copy_from_slice(&pred);
            } else {
                y.copy_from_slice(&y_n);
            }
            let ctx = Ctx {
                t: self.t + dt,
                p_amb: (self.p_amb)(self.t + dt),
                x: &x1,
                explicit: false,
                freeze_tanks: false,
                dt: 0.0,
            };
            let evals0 = bdf.jac.n_evals;
            let out = bdf.solve_step(self.net, &ctx, dt, &y_n, &mut y, &scales, &mut self.ws)?;
            self.stats.jacobian_evals += bdf.jac.n_evals - evals0;
            match out {
                StepOutcome::Failed(msg) => {
                    self.stats.rejected += 1;
                    if self.stats.rejected % 50 == 1 {
                        self.event(
                            "warning",
                            "implicit",
                            format!("step of {dt:.3e} s failed: {msg}; halving"),
                        );
                    }
                    dt *= 0.5;
                    continue;
                }
                StepOutcome::Converged { iterations } => {
                    self.stats.newton_iterations += iterations as u64;
                    let alg = algebraic_rows(self.net, &x1);
                    // local error: BDF2 solution vs the first-order predictor (ERRATA E-025)
                    let est = (0..y.len())
                        .filter(|&r| !alg[r])
                        .map(|r| (y[r] - pred[r]).abs() / scales[r])
                        .fold(0.0, f64::max);
                    let fac = if est > 0.0 {
                        (0.9 * (self.opts.rtol / est).sqrt()).clamp(0.2, self.opts.growth)
                    } else {
                        self.opts.growth
                    };
                    if est > self.opts.rtol && dt > 1.01 * self.opts.dt_min {
                        self.stats.rejected += 1;
                        dt *= fac;
                        continue;
                    }
                    // conservation of the BDF identity at the converged state
                    let (a0, a1, a2) = bdf.coefficients(dt);
                    let m_old2 = bdf
                        .history
                        .as_ref()
                        .map_or(0.0, |(ym1, _)| self.net.total_mass(ym1));
                    let resid = a0 * self.net.total_mass(&y) - a1 * self.net.total_mass(&y_n)
                        + a2 * m_old2
                        - dt * self.ws.mass_in;
                    self.stats.max_mass_error = self.stats.max_mass_error.max(rel(resid, ms));
                    bdf.history = Some((y_n.clone(), dt));
                    self.y.copy_from_slice(&y);
                    self.t += dt;
                    self.stats.steps += 1;
                    self.stats.implicit_steps += 1;
                    self.stats.dt_min_used = self.stats.dt_min_used.min(dt);
                    self.stats.dt_max_used = self.stats.dt_max_used.max(dt);
                    self.stats.newton_iterations = bdf.newton_iterations;
                    self.dt_next = Some((dt * fac).min(self.opts.dt_max));
                    if hit_limit {
                        // a command changes here: restart the multistep history
                        bdf.history = None;
                        self.dt_next = None;
                    }
                    return Ok(());
                }
            }
        }
    }

    /// Run to `t_end`, calling `observe(sim, t_prev, y_prev)` after every
    /// accepted step.
    pub fn run(&mut self, t_end: f64, observe: &mut Observer) -> Result<()> {
        while self.t < t_end * (1.0 - 1e-14) {
            let (t_prev, y_prev) = (self.t, self.y.clone());
            self.step(t_end)?;
            observe(self, t_prev, &y_prev)?;
        }
        Ok(())
    }
}
