//! Run an engine and write the result store (spec 08 §2).
//!
//! Series group `main` holds every fluid port (`<id>.<port>.p | .mdot | .T`),
//! valve stroke and command, tank state and sensor at `dt_out`; `fields1d/<pipe>`
//! hold `p, u, T, rho, x` at `field_dt_out`. Outputs between solver steps are
//! linear interpolations of the state. Port mass flow is positive a→b for
//! pipes and branches, and out of the component for tanks, junctions and
//! boundaries.

use std::path::Path;
use std::time::Instant;

use res_core::Engine;
use res_io::{Manifest, ResultWriter};
use res_props::FluidLibrary;
use serde::Deserialize;

use crate::build::{build, Built, PortLoc, Signal};
use crate::net::{Network, NodeKind, NodePort};
use crate::rhs::{Ctx, Work};
use crate::sim::{Mode, Sim, SolverOptions};
use crate::{NetError, Result};

/// A timed valve command (Phase 1 stand-in for the Phase 2 sequencer).
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CommandSpec {
    pub t: f64,
    /// `"<valve>.cmd"` for a step.
    #[serde(default)]
    pub set: Option<String>,
    #[serde(default)]
    pub value: Option<f64>,
    /// `"<valve>.cmd"` for a ramp.
    #[serde(default)]
    pub ramp: Option<String>,
    #[serde(default)]
    pub to: Option<f64>,
    #[serde(default)]
    pub rate: Option<f64>,
}

/// `run.yaml`.
#[derive(Clone, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RunConfig {
    pub t_end: f64,
    pub dt_out: f64,
    pub field_dt_out: f64,
    pub mode: Mode,
    pub cfl: f64,
    pub rtol: f64,
    pub dt_max: f64,
    /// Explicit window after a valve command in auto mode, s.
    pub auto_window: f64,
    /// Start from the steady state with the initial valve positions.
    pub initial_steady: bool,
    pub commands: Vec<CommandSpec>,
}

impl Default for RunConfig {
    fn default() -> Self {
        let o = SolverOptions::default();
        Self {
            t_end: 1.0,
            dt_out: 1e-3,
            field_dt_out: 1e-2,
            mode: o.mode,
            cfl: o.cfl,
            rtol: o.rtol,
            dt_max: o.dt_max,
            auto_window: o.auto_window,
            initial_steady: false,
            commands: Vec::new(),
        }
    }
}

impl RunConfig {
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| NetError::Build(format!("{}: {e}", path.display())))?;
        let cfg: Self = serde_yaml_ng::from_str(&text)
            .map_err(|e| NetError::Build(format!("{}: {e}", path.display())))?;
        cfg.check()?;
        Ok(cfg)
    }

    pub fn check(&self) -> Result<()> {
        if !(self.t_end > 0.0 && self.dt_out > 0.0 && self.field_dt_out > 0.0) {
            return Err(NetError::Build(
                "run config: t_end, dt_out and field_dt_out must be positive".into(),
            ));
        }
        Ok(())
    }

    pub fn solver_options(&self) -> SolverOptions {
        SolverOptions {
            mode: self.mode,
            cfl: self.cfl,
            rtol: self.rtol,
            dt_max: self.dt_max,
            auto_window: self.auto_window,
            ..SolverOptions::default()
        }
    }
}

/// Apply the timed commands to the actuators.
pub fn apply_commands(built: &mut Built, cmds: &[CommandSpec]) -> Result<()> {
    let mut sorted: Vec<&CommandSpec> = cmds.iter().collect();
    sorted.sort_by(|a, b| a.t.total_cmp(&b.t));
    for c in sorted {
        let target = c
            .set
            .as_ref()
            .or(c.ramp.as_ref())
            .ok_or_else(|| NetError::Build("command needs 'set' or 'ramp'".into()))?;
        let valve = target.strip_suffix(".cmd").ok_or_else(|| {
            NetError::Build(format!("command target '{target}' must be '<valve>.cmd'"))
        })?;
        let a = *built
            .actuator_of
            .get(valve)
            .ok_or_else(|| NetError::Build(format!("command target '{valve}' is not a valve")))?;
        let cmd = &mut built.actuators[a].cmd;
        match (&c.set, &c.ramp) {
            (Some(_), None) => cmd.set(
                c.t,
                c.value
                    .ok_or_else(|| NetError::Build("'set' needs 'value'".into()))?,
            ),
            (None, Some(_)) => cmd.ramp(
                c.t,
                c.to.ok_or_else(|| NetError::Build("'ramp' needs 'to'".into()))?,
                c.rate
                    .ok_or_else(|| NetError::Build("'ramp' needs 'rate'".into()))?,
            ),
            _ => {
                return Err(NetError::Build(
                    "a command has either 'set' or 'ramp'".into(),
                ))
            }
        }
    }
    Ok(())
}

/// Value of a probe for the state of the last `rhs` evaluation in `ws`.
pub fn probe_value(
    net: &Network,
    y: &[f64],
    ws: &Work,
    sim_cmd: &dyn Fn(usize) -> f64,
    x: &[f64],
    s: &Signal,
) -> f64 {
    let port = |loc: &PortLoc, q: u8| -> f64 {
        match *loc {
            PortLoc::PipeEnd { pipe, end } => {
                let p = &net.pipes[pipe];
                let pw = &ws.pipes[pipe];
                let j = if end == crate::net::End::A { 0 } else { p.n };
                match q {
                    0 => pw.p_end[end as usize],
                    1 => pw.flux[j][0],
                    _ => pw.st[p.end_cell(end)].t,
                }
            }
            PortLoc::BranchSide { branch, side } => {
                let bw = &ws.branches[branch];
                match q {
                    0 => bw.p_side[side as usize],
                    1 => {
                        if bw.closed {
                            0.0
                        } else {
                            y[net.branches[branch].off]
                        }
                    }
                    _ => bw.t_up,
                }
            }
            PortLoc::NodeLink { node, link } => {
                let nw = &ws.nodes[node];
                let n = &net.nodes[node];
                let is_out =
                    matches!(n.kind, NodeKind::Tank(_)) && n.links[link].0 == NodePort::TankOut;
                match q {
                    0 => {
                        if is_out {
                            nw.p_out
                        } else {
                            nw.p
                        }
                    }
                    1 => nw.port_flow[link].0,
                    _ => {
                        if is_out {
                            nw.st_out.t
                        } else {
                            nw.st.t
                        }
                    }
                }
            }
            PortLoc::Closed => {
                if q == 1 {
                    0.0
                } else {
                    f64::NAN
                }
            }
        }
    };
    match s {
        Signal::PortP(l) => port(l, 0),
        Signal::PortMdot(l) => port(l, 1),
        Signal::PortT(l) => port(l, 2),
        Signal::Stroke { branch } => x[*branch],
        Signal::Command { actuator } => sim_cmd(*actuator),
        Signal::TankUllageP { node } => ws.nodes[*node].p,
        Signal::TankLevel { node } => ws.nodes[*node].level,
        Signal::TankLiquidMass { node } => y[net.nodes[*node].off],
        Signal::TankGasT { node } => ws.nodes[*node].st.t,
    }
}

/// Build, run and record an engine. `progress` receives 0..1.
pub fn run_engine(
    engine: &Engine,
    cfg: &RunConfig,
    tables: &Path,
    dir: &Path,
    progress: &dyn Fn(f64),
) -> Result<Manifest> {
    cfg.check()?;
    let started = Instant::now();
    let mut lib = FluidLibrary::new(tables);
    let mut built = build(engine, &mut lib)?;
    apply_commands(&mut built, &cfg.commands)?;
    let net = &built.net;
    let y0 = net.initial_state()?;
    let env = engine.environment.clone();
    let p_amb = Box::new(move |t: f64| env.ambient_pressure(t));
    let mut sim = Sim::new(
        net,
        y0,
        built.actuators.clone(),
        p_amb,
        cfg.solver_options(),
    );

    let engine_json = serde_json::to_value(engine).map_err(|e| NetError::Build(e.to_string()))?;
    let run_config = serde_json::json!({
        "solver": "res-net1d",
        "t_end": cfg.t_end, "dt_out": cfg.dt_out, "field_dt_out": cfg.field_dt_out,
        "mode": format!("{:?}", cfg.mode).to_lowercase(), "cfl": cfg.cfl, "rtol": cfg.rtol,
        "dt_max": cfg.dt_max, "auto_window": cfg.auto_window, "initial_steady": cfg.initial_steady,
        "commands": cfg.commands.iter().map(|c| serde_json::json!({
            "t": c.t, "set": c.set, "value": c.value, "ramp": c.ramp, "to": c.to, "rate": c.rate
        })).collect::<Vec<_>>(),
    });
    let mut w = ResultWriter::create(dir, &engine.name, engine_json, run_config)?;
    w.manifest_mut()
        .solver_versions
        .insert("res-net1d".into(), env!("CARGO_PKG_VERSION").into());
    w.manifest_mut().table_hashes = built.table_hashes.clone();
    w.event(
        0.0,
        "solver",
        "res-net1d",
        &format!(
            "L1 network: {} pipes ({} cells), {} nodes, {} branches; mode {:?}",
            net.pipes.len(),
            net.pipes.iter().map(|p| p.n).sum::<usize>(),
            net.nodes.len(),
            net.branches.len(),
            cfg.mode
        ),
    )?;
    if engine.controller.is_some() {
        w.event(0.0, "warning", "controller", "controller.yaml is not executed before Phase 2 (res-control); valve commands come from the run configuration")?;
    }
    for msg in &built.warnings {
        w.event(0.0, "warning", "build", msg)?;
    }
    for c in &cfg.commands {
        let target = c.set.as_deref().or(c.ramp.as_deref()).unwrap_or("?");
        let what = match (c.value, c.to) {
            (Some(v), _) => format!("{target} = {v}"),
            (_, Some(to)) => format!("{target} → {to} at {}/s", c.rate.unwrap_or(f64::NAN)),
            _ => target.to_string(),
        };
        w.event(c.t, "command", "run.yaml", &what)?;
    }
    if cfg.initial_steady {
        let rep = sim.solve_steady(400)?;
        if !rep.converged {
            return Err(NetError::Solver(
                "initial steady state did not converge".into(),
            ));
        }
    }

    let decl: Vec<(&str, &str)> = built
        .probes
        .iter()
        .map(|p| (p.name.as_str(), p.units))
        .collect();
    let mut series = w.series_group("main", &decl, 512)?;
    let mut fields = Vec::new();
    for p in &net.pipes {
        fields.push(w.field1d(
            &p.id,
            &p.x_centres(),
            &[
                ("p", "Pa"),
                ("u", "m/s"),
                ("T", "K"),
                ("rho", "kg/m3"),
                ("x", ""),
            ],
        )?);
    }

    let mut ws = Work::new(net);
    let mut f = vec![0.0; net.n_state];
    let mut values = vec![0.0; built.probes.len()];
    let mut next_out = 0.0;
    let mut next_field = 0.0;
    let mut record = |t: f64,
                      y: &[f64],
                      x: &[f64],
                      cmds: &dyn Fn(usize) -> f64,
                      series: &mut res_io::SeriesWriter,
                      fields: &mut Vec<res_io::Field1dWriter>,
                      do_series: bool,
                      do_fields: bool|
     -> Result<()> {
        let ctx = Ctx {
            t,
            p_amb: engine.environment.ambient_pressure(t),
            x,
            explicit: false,
            freeze_tanks: false,
            dt: 0.0,
        };
        net.rhs(&ctx, y, &mut f, &mut ws)?;
        if do_series {
            for (v, p) in values.iter_mut().zip(&built.probes) {
                *v = probe_value(net, y, &ws, cmds, x, &p.signal);
            }
            series.append(t, &values)?;
        }
        if do_fields {
            for (k, fw) in fields.iter_mut().enumerate() {
                let pw = &ws.pipes[k];
                let p: Vec<f64> = pw.st.iter().map(|s| s.p).collect();
                let tt: Vec<f64> = pw.st.iter().map(|s| s.t).collect();
                let rho: Vec<f64> = pw.st.iter().map(|s| s.rho).collect();
                let q: Vec<f64> = pw.st.iter().map(|s| s.x).collect();
                fw.append(t, &[&p, &pw.u, &tt, &rho, &q])?;
            }
        }
        Ok(())
    };
    {
        let x = sim.positions();
        let acts = sim.actuators.clone();
        record(
            0.0,
            &sim.y.clone(),
            &x,
            &|a| acts[a].cmd.at(0.0),
            &mut series,
            &mut fields,
            true,
            true,
        )?;
        next_out += cfg.dt_out;
        next_field += cfg.field_dt_out;
    }
    let mut last_progress = 0.0;
    let result = sim.run(cfg.t_end, &mut |s, t_prev, y_prev| {
        let x = s.positions();
        let cmd_at = |t: f64| move |a: usize| s.actuators[a].cmd.at(t);
        while next_out <= s.t * (1.0 + 1e-12) || next_field <= s.t * (1.0 + 1e-12) {
            let t_o = next_out.min(next_field);
            let w_ = if s.t > t_prev {
                (t_o - t_prev) / (s.t - t_prev)
            } else {
                1.0
            };
            let y: Vec<f64> = y_prev
                .iter()
                .zip(&s.y)
                .map(|(a, b)| a + w_ * (b - a))
                .collect();
            let (ds, df) = (
                next_out <= t_o * (1.0 + 1e-12),
                next_field <= t_o * (1.0 + 1e-12),
            );
            record(t_o, &y, &x, &cmd_at(t_o), &mut series, &mut fields, ds, df)?;
            if ds {
                next_out += cfg.dt_out;
            }
            if df {
                next_field += cfg.field_dt_out;
            }
        }
        if s.t / cfg.t_end - last_progress > 0.01 {
            last_progress = s.t / cfg.t_end;
            progress(last_progress);
        }
        Ok(())
    });
    let status = match &result {
        Ok(()) => "complete",
        Err(_) => "failed",
    };
    for e in &sim.events {
        w.event(e.t, &e.kind, &e.source, &e.message)?;
    }
    if let Err(e) = &result {
        w.event(sim.t, "error", "res-net1d", &e.to_string())?;
    }
    let st = &sim.stats;
    w.event(sim.t, "solver", "res-net1d", &format!(
        "{} steps ({} explicit, {} implicit, {} rejected), dt {:.3e}..{:.3e} s, {} Newton iterations; max per-step conservation error: mass {:.2e}, energy {:.2e}; {} first-order face fallbacks, {} restriction-law fallbacks",
        st.steps, st.explicit_steps, st.implicit_steps, st.rejected, st.dt_min_used, st.dt_max_used,
        st.newton_iterations, st.max_mass_error, st.max_energy_error, sim.ws.fallback_faces, sim.ws.law_fallbacks
    ))?;
    series.finish()?;
    for fw in fields {
        fw.finish()?;
    }
    progress(1.0);
    let manifest = w.finish(status, started.elapsed().as_secs_f64())?;
    result.map(|()| manifest)
}
