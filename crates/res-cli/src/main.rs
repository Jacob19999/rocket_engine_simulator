//! `res` — command-line front end (spec 08 §3).
//!
//! Phase 0 implements `validate`, `schema`, `props`, `run --dummy`, `vv run`
//! and `serve`. The remaining commands of the spec (`design`, `mesh`,
//! `steady`, `l2`, `rom`, `export`) arrive with their phases.

mod dummy;
mod serve;
mod vv;

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Parser, Subcommand};
use res_core::validate::{validate_with_controller, Severity};
use res_core::Engine;
use res_props::FluidTable;

#[derive(Parser)]
#[command(name = "res", version, about = "Rocket engine simulator")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Schema and connectivity checks of an engine.json
    Validate {
        engine: PathBuf,
        /// Print the report as JSON
        #[arg(long)]
        json: bool,
    },
    /// Print the component registry (types, ports, parameters) as JSON
    Schema,
    /// Look up a fluid state in a property table
    Props {
        /// Fluid name (O2, CH4, N2, He, H2, RP1)
        fluid: String,
        /// Density, kg/m³ (with --e)
        #[arg(long)]
        rho: Option<f64>,
        /// Internal energy, J/kg (with --rho)
        #[arg(long, allow_hyphen_values = true)]
        e: Option<f64>,
        /// Pressure, Pa (with --t, --h or --s)
        #[arg(long)]
        p: Option<f64>,
        /// Temperature, K (with --p)
        #[arg(long)]
        t: Option<f64>,
        /// Enthalpy, J/kg (with --p)
        #[arg(long, allow_hyphen_values = true)]
        h: Option<f64>,
        /// Entropy, J/(kg K) (with --p)
        #[arg(long, allow_hyphen_values = true)]
        s: Option<f64>,
        /// Directory with the generated tables
        #[arg(long, default_value = "data/fluids")]
        tables: PathBuf,
    },
    /// Transient job → result store
    Run {
        engine: PathBuf,
        /// Run configuration (YAML): t_end, dt_out, field_dt_out
        #[arg(long)]
        config: Option<PathBuf>,
        /// Parent directory of the run directory
        #[arg(long, default_value = "runs")]
        out: PathBuf,
        /// Write a SYNTHETIC placeholder result (no physics) for UI development
        #[arg(long)]
        dummy: bool,
    },
    /// Verification and validation suite
    Vv {
        #[command(subcommand)]
        command: VvCommand,
    },
    /// Local HTTP API for the app (binds 127.0.0.1 only)
    Serve {
        #[arg(long, default_value_t = 7878)]
        port: u16,
        /// Project root: engines under cases/engines, results under runs, app under app/dist
        #[arg(long, default_value = ".")]
        root: PathBuf,
    },
}

#[derive(Subcommand)]
enum VvCommand {
    /// Run a case (`tables`) or `all`
    Run {
        case: String,
        #[arg(long, default_value = "data/fluids")]
        tables: PathBuf,
    },
}

type AnyResult<T> = Result<T, Box<dyn std::error::Error>>;

fn main() -> ExitCode {
    match run(Cli::parse()) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> AnyResult<ExitCode> {
    match cli.command {
        Command::Validate { engine, json } => validate(&engine, json),
        Command::Schema => {
            println!(
                "{}",
                serde_json::to_string_pretty(&res_core::registry::registry_json())?
            );
            Ok(ExitCode::SUCCESS)
        }
        Command::Props {
            fluid,
            rho,
            e,
            p,
            t,
            h,
            s,
            tables,
        } => props(&fluid, rho, e, p, t, h, s, &tables),
        Command::Run {
            engine,
            config,
            out,
            dummy,
        } => {
            if !dummy {
                return Err("no solver is available yet: the L1 flow network is Phase 1. Use `res run --dummy` for a synthetic placeholder result.".into());
            }
            let cfg = match config {
                Some(path) => dummy::RunConfig::load(&path)?,
                None => dummy::RunConfig::default(),
            };
            let eng = Engine::load_validated(&engine)?;
            let dir = res_io::next_run_dir(&out);
            let manifest = dummy::write_dummy_run(&eng, &cfg, &dir, &|_| {})?;
            println!(
                "wrote {} ({} signals, {} field groups) — SYNTHETIC data, not a simulation",
                dir.display(),
                manifest
                    .series
                    .values()
                    .map(|g| g.signals.len())
                    .sum::<usize>(),
                manifest.fields1d.len()
            );
            Ok(ExitCode::SUCCESS)
        }
        Command::Vv {
            command: VvCommand::Run { case, tables },
        } => vv::run(&case, &tables),
        Command::Serve { port, root } => {
            serve::serve(port, &root)?;
            Ok(ExitCode::SUCCESS)
        }
    }
}

fn validate(path: &Path, as_json: bool) -> AnyResult<ExitCode> {
    let engine = Engine::load(path)?;
    let report = validate_with_controller(&engine, path.parent());
    if as_json {
        println!("{}", serde_json::to_string_pretty(&report)?);
    } else {
        for issue in &report.issues {
            let tag = if issue.severity == Severity::Error {
                "error"
            } else {
                "warning"
            };
            println!("{tag}[{}]: {}", issue.code, issue.message);
        }
        println!(
            "{}: {} components, {} connections, {} error(s), {} warning(s)",
            engine.name,
            engine.components.len(),
            engine.connections.len(),
            report.errors().count(),
            report.warnings().count()
        );
    }
    Ok(if report.is_ok() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn props(
    fluid: &str,
    rho: Option<f64>,
    e: Option<f64>,
    p: Option<f64>,
    t: Option<f64>,
    h: Option<f64>,
    s: Option<f64>,
    tables: &Path,
) -> AnyResult<ExitCode> {
    let table = FluidTable::load_named(tables, fluid)?;
    let st = match (rho, e, p, t, h, s) {
        (Some(rho), Some(e), None, None, None, None) => table.state(rho, e)?,
        (None, None, Some(p), Some(t), None, None) => table.state_pt(p, t)?,
        (None, None, Some(p), None, Some(h), None) => table.state_ph(p, h)?,
        (None, None, Some(p), None, None, Some(s)) => table.state_ps(p, s)?,
        _ => {
            return Err(
                "give exactly one input pair: --rho --e, --p --t, --p --h or --p --s".into(),
            )
        }
    };
    println!("fluid   {} ({})", table.meta.fluid, table.meta.citation);
    println!("phase   {:?}", st.phase);
    println!("rho     {:.9e} kg/m3", st.rho);
    println!("e       {:.9e} J/kg", st.e);
    println!("p       {:.9e} Pa", st.p);
    println!("T       {:.6} K", st.t);
    println!("c       {:.6} m/s", st.c);
    println!("h       {:.9e} J/kg", st.h);
    println!("s       {:.6} J/(kg K)", st.s);
    println!("x       {}", st.x);
    match table.transport(&st) {
        Ok(tr) => println!(
            "mu      {:.6e} Pa s\nk       {:.6e} W/(m K)\ncp      {:.6e} J/(kg K)",
            tr.mu, tr.k, tr.cp
        ),
        Err(err) => println!("transport: {err}"),
    }
    Ok(ExitCode::SUCCESS)
}
