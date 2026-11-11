//! Network-level checks beyond the spec 09 cases: explicit and implicit
//! integration agree, conservation with junctions and tanks, and an engine
//! built from `engine.json` runs and records.

use std::path::{Path, PathBuf};

use res_net1d::net::*;
use res_net1d::sim::{
    Mode, Sim, SolverOptions, CONSERVATION_TOL_EXPLICIT, CONSERVATION_TOL_IMPLICIT,
};
use res_props::{Fluid, FluidLibrary};
use res_valve::{Characteristic, RestrictionOpts};

fn tables() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/fluids")
}

fn have(f: &str) -> bool {
    let ok = tables().join(format!("{f}.rft")).exists();
    if !ok {
        eprintln!("skipping: property table {f} not generated");
    }
    ok
}

fn orifice(id: &str, fluid: &Fluid, cda: f64) -> Branch {
    Branch {
        id: id.into(),
        kind: BranchKind::Orifice,
        fluid: fluid.clone(),
        cda_max: cda,
        cda_leak: 0.0,
        characteristic: Characteristic::Linear,
        opts: RestrictionOpts::default(),
        inertance: Branch::default_inertance(cda),
        sides: [Link::Unset; 2],
        off: 0,
        actuator: None,
    }
}

/// Reservoir → pipe → orifice → junction (manifold) → orifice → outlet.
fn feed_network(fluid: &Fluid) -> Network {
    let (p0, t0, pb) = (3.0e6, 90.0, 1.0e6);
    let mut net = Network::new(9.80665);
    let mut spec = PipeSpec::straight(2.0, 0.025, 40);
    spec.roughness = 1.5e-5;
    spec.inclination = -0.5;
    let k = net.add_pipe(
        Pipe::new("line", fluid.clone(), &spec).unwrap(),
        Some((p0, t0, 0.0)),
    );
    let a = net.add_node("supply", fluid.clone(), NodeKind::Reservoir { p0, t0 });
    let m = net.add_node(
        "manifold",
        fluid.clone(),
        NodeKind::Junction { volume: 2e-4 },
    );
    net.nodes[m].init = Some((p0, t0));
    let b = net.add_node(
        "outlet",
        fluid.clone(),
        NodeKind::Outlet { p: pb, t_back: t0 },
    );
    net.connect_pipe_node(k, End::A, a, NodePort::Plain);
    let v = net.add_branch(orifice("valve", fluid, 3e-4));
    let inj = net.add_branch(orifice("injector", fluid, 6e-5));
    net.connect_branch_pipe(v, Side::A, k, End::B);
    net.connect_branch_node(v, Side::B, m, NodePort::Plain);
    net.connect_branch_node(inj, Side::A, m, NodePort::Plain);
    net.connect_branch_node(inj, Side::B, b, NodePort::Plain);
    net.finalize().unwrap();
    net
}

#[test]
fn explicit_and_implicit_reach_the_steady_state() {
    if !have("O2") {
        return;
    }
    let mut lib = FluidLibrary::new(&tables());
    let fluid = lib.get("O2").unwrap();
    let net = feed_network(&fluid);
    let y0 = net.initial_state().unwrap();
    let inj_off = net.branches[1].off;

    let mut steady = Sim::new(
        &net,
        y0.clone(),
        Vec::new(),
        Box::new(|_| 1e5),
        SolverOptions::default(),
    );
    assert!(steady.solve_steady(400).unwrap().converged);
    let m_steady = steady.y[inj_off];

    for mode in [Mode::Explicit, Mode::Implicit] {
        let mut sim = Sim::new(
            &net,
            y0.clone(),
            Vec::new(),
            Box::new(|_| 1e5),
            SolverOptions {
                mode,
                ..SolverOptions::default()
            },
        );
        sim.run(0.5, &mut |_, _, _| Ok(())).unwrap();
        let m = sim.y[inj_off];
        assert!(
            (m / m_steady - 1.0).abs() < 1e-3,
            "{mode:?}: ṁ = {m} vs steady {m_steady}"
        );
        let tol = if mode == Mode::Explicit {
            CONSERVATION_TOL_EXPLICIT
        } else {
            CONSERVATION_TOL_IMPLICIT
        };
        assert!(
            sim.stats.max_mass_error < tol,
            "{mode:?}: mass error {}",
            sim.stats.max_mass_error
        );
        if mode == Mode::Explicit {
            assert!(
                sim.stats.max_energy_error < tol,
                "energy error {}",
                sim.stats.max_energy_error
            );
        }
    }
}

#[test]
fn demo_engine_runs_and_records() {
    if !(have("O2") && have("He")) {
        return;
    }
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let engine =
        res_core::Engine::load_validated(&root.join("cases/engines/cold_flow_demo/engine.json"))
            .unwrap();
    let mut cfg =
        res_net1d::record::RunConfig::load(&root.join("cases/engines/cold_flow_demo/run.yaml"))
            .unwrap();
    cfg.t_end = 0.3;
    let dir = std::env::temp_dir().join(format!("res_net1d_demo_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let manifest = res_net1d::record::run_engine(&engine, &cfg, &tables(), &dir, &|_| {}).unwrap();
    assert_eq!(manifest.status, "complete");
    assert!(!manifest.synthetic);
    let reader = res_io::ResultReader::open(&dir).unwrap();
    let (t, flow) = reader.series("main", "mdot_inj").unwrap();
    assert_eq!(t.len(), 301);
    // closed until 0.1 s, then a steady injector flow of a few kg/s
    assert!(flow[50].abs() < 1e-6, "{}", flow[50]);
    let m = flow[t.len() - 1];
    assert!(m > 3.0 && m < 6.0, "injector flow {m}");
    // the line's recorded field has one value per cell
    let p = reader.field1d_frame("feed_line", "p", 10).unwrap();
    assert_eq!(p.len(), 40);
    let _ = std::fs::remove_dir_all(&dir);
}
