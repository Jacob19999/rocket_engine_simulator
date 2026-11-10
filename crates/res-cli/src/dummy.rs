//! Synthetic placeholder results for app development (Phase 0: "play a dummy
//! result"). **No physics.** Every number written here is a smooth made-up
//! waveform; the manifest says so (`synthetic: true`, solver `dummy`) and the
//! app shows a banner. Replaced by the L1 solver in Phase 1.

use std::path::Path;
use std::time::Instant;

use res_core::registry::{spec_of, PortKind};
use res_core::Engine;
use res_io::{Manifest, ResultWriter};
use serde::Deserialize;

/// `run.yaml` (the subset used so far).
#[derive(Clone, Debug, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RunConfig {
    /// Simulated duration, s.
    pub t_end: f64,
    /// Series output interval, s.
    pub dt_out: f64,
    /// Field output interval, s.
    pub field_dt_out: f64,
}

impl Default for RunConfig {
    fn default() -> Self {
        Self {
            t_end: 3.0,
            dt_out: 0.002,
            field_dt_out: 0.02,
        }
    }
}

impl RunConfig {
    pub fn load(path: &Path) -> crate::AnyResult<Self> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let cfg: Self =
            serde_yaml_ng::from_str(&text).map_err(|e| format!("{}: {e}", path.display()))?;
        if !(cfg.t_end > 0.0 && cfg.dt_out > 0.0 && cfg.field_dt_out > 0.0) {
            return Err(format!(
                "{}: t_end, dt_out and field_dt_out must be positive",
                path.display()
            )
            .into());
        }
        Ok(cfg)
    }
}

/// Deterministic number in [0, 1) from a name (FNV-1a).
fn unit_hash(name: &str) -> f64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in name.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    (h >> 11) as f64 / (1u64 << 53) as f64
}

fn smoothstep(x: f64) -> f64 {
    let x = x.clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// Made-up "engine power level" 0..1: start ramp, steady, shutdown.
fn level(t: f64, t_end: f64) -> f64 {
    smoothstep((t - 0.1 * t_end) / (0.15 * t_end))
        * (1.0 - smoothstep((t - 0.8 * t_end) / (0.1 * t_end)))
}

struct Sig {
    name: String,
    units: &'static str,
    /// value = base + amp · level(t − lag) · (1 + ripple)
    base: f64,
    amp: f64,
    lag: f64,
}

/// Write a synthetic run for `engine` into `dir`. `progress` receives 0..1.
pub fn write_dummy_run(
    engine: &Engine,
    cfg: &RunConfig,
    dir: &Path,
    progress: &dyn Fn(f64),
) -> crate::AnyResult<Manifest> {
    let started = Instant::now();
    let engine_json = serde_json::to_value(engine)?;
    let run_config = serde_json::json!({ "solver": "dummy", "t_end": cfg.t_end, "dt_out": cfg.dt_out, "field_dt_out": cfg.field_dt_out });
    let mut w = ResultWriter::create(dir, &engine.name, engine_json, run_config)?;
    w.manifest_mut().synthetic = true;
    w.manifest_mut()
        .solver_versions
        .insert("dummy".into(), env!("CARGO_PKG_VERSION").into());

    // one made-up signal set per fluid port, valve and sensor
    let mut sigs: Vec<Sig> = Vec::new();
    let mut pipes: Vec<(&str, f64, usize)> = Vec::new();
    for c in &engine.components {
        let Some(spec) = spec_of(&c.kind) else {
            continue;
        };
        let u = unit_hash(&c.id);
        let lag = 0.05 * cfg.t_end * u;
        for port in spec.ports_of(c) {
            if port.kind == PortKind::Fluid {
                let id = format!("{}.{}", c.id, port.name);
                let v = unit_hash(&id);
                sigs.push(Sig {
                    name: format!("{id}.p"),
                    units: "Pa",
                    base: 1.0e5,
                    amp: 1.0e6 * (1.0 + 2.0 * u),
                    lag,
                });
                sigs.push(Sig {
                    name: format!("{id}.mdot"),
                    units: "kg/s",
                    base: 0.0,
                    amp: 1.0 + 2.0 * u,
                    lag,
                });
                sigs.push(Sig {
                    name: format!("{id}.T"),
                    units: "K",
                    base: 100.0 + 200.0 * u,
                    amp: 20.0 * v,
                    lag,
                });
            }
        }
        match c.kind.as_str() {
            "Valve" | "CheckValve" | "ReliefValve" => sigs.push(Sig {
                name: format!("{}.position", c.id),
                units: "",
                base: 0.0,
                amp: 1.0,
                lag: 0.0,
            }),
            "Sensor" => sigs.push(Sig {
                name: c.id.clone(),
                units: "",
                base: 1.0e5,
                amp: 2.0e6,
                lag,
            }),
            "Pipe" => pipes.push((
                c.id.as_str(),
                c.param_f64("length").unwrap_or(1.0),
                c.params
                    .get("n_cells")
                    .and_then(serde_json::Value::as_u64)
                    .unwrap_or(20) as usize,
            )),
            _ => {}
        }
    }

    let decl: Vec<(&str, &str)> = sigs.iter().map(|s| (s.name.as_str(), s.units)).collect();
    let mut series = w.series_group("main", &decl, 512)?;
    let mut fields = Vec::new();
    for &(id, length, n) in &pipes {
        let x: Vec<f64> = (0..n)
            .map(|i| (i as f64 + 0.5) * length / n as f64)
            .collect();
        fields.push((
            w.field1d(id, &x, &[("p", "Pa"), ("u", "m/s"), ("T", "K")])?,
            x,
            unit_hash(id),
            length,
        ));
    }

    w.event(
        0.0,
        "solver",
        "dummy",
        "SYNTHETIC placeholder data — not a simulation",
    )?;
    let marks = [(0.1, "start"), (0.25, "mainstage"), (0.8, "shutdown")];
    let mut next_mark = 0;

    let n_steps = (cfg.t_end / cfg.dt_out).round() as usize;
    let field_every = ((cfg.field_dt_out / cfg.dt_out).round() as usize).max(1);
    let mut values = vec![0.0; sigs.len()];
    for k in 0..=n_steps {
        let t = k as f64 * cfg.dt_out;
        for (v, s) in values.iter_mut().zip(&sigs) {
            let l = level(t - s.lag, cfg.t_end);
            *v = s.base + s.amp * l * (1.0 + 0.01 * (40.0 * t + 6.0 * s.lag).sin());
        }
        series.append(t, &values)?;
        if k % field_every == 0 {
            for (fw, x, u, length) in &mut fields {
                let l = level(t, cfg.t_end);
                let wave = |xi: f64| (2.0 * std::f64::consts::PI * (xi / *length - 2.0 * t)).sin();
                let p: Vec<f64> = x
                    .iter()
                    .map(|&xi| {
                        1.0e5
                            + 1.0e6 * (1.0 + 2.0 * *u) * l * (1.0 - 0.1 * xi / *length)
                            + 2.0e4 * l * wave(xi)
                    })
                    .collect();
                let vel: Vec<f64> = x
                    .iter()
                    .map(|&xi| 10.0 * l * (1.0 + 0.05 * wave(xi)))
                    .collect();
                let temp: Vec<f64> = x
                    .iter()
                    .map(|&xi| 100.0 + 200.0 * *u + 5.0 * l * xi / *length)
                    .collect();
                fw.append(t, &[&p, &vel, &temp])?;
            }
        }
        while next_mark < marks.len() && t >= marks[next_mark].0 * cfg.t_end {
            w.event(
                t,
                "controller",
                "sequencer",
                &format!("state: {} (synthetic)", marks[next_mark].1),
            )?;
            next_mark += 1;
        }
        if k % 256 == 0 {
            progress(k as f64 / n_steps.max(1) as f64);
        }
    }
    series.finish()?;
    for (fw, ..) in fields {
        fw.finish()?;
    }
    progress(1.0);
    Ok(w.finish("complete", started.elapsed().as_secs_f64())?)
}
