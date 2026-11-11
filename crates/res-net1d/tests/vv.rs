//! Phase 1 acceptance: V1–V6 (spec 09 §1). Cases that need property tables
//! are skipped with a message when `data/fluids/*.rft` has not been generated.

use std::path::{Path, PathBuf};

fn tables() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/fluids")
}

fn have(fluids: &[&str]) -> bool {
    let ok = fluids
        .iter()
        .all(|f| tables().join(format!("{f}.rft")).exists());
    if !ok {
        eprintln!("skipping: property tables {fluids:?} not generated");
    }
    ok
}

fn run(id: &str) {
    let rep = res_net1d::vv::run_case(id, &tables()).unwrap();
    println!("{}", rep.markdown());
    assert!(rep.pass(), "{id} failed:\n{}", rep.markdown());
}

#[test]
fn v1_sod_shock_tube() {
    run("V1");
}

#[test]
fn v2_hydrostatic_rest() {
    if have(&["O2", "N2"]) {
        run("V2");
    }
}

#[test]
fn v3_pipe_friction() {
    if have(&["RP1", "N2"]) {
        run("V3");
    }
}

#[test]
fn v4_water_hammer() {
    if have(&["O2"]) {
        run("V4");
    }
}

#[test]
fn v5_tank_blowdown() {
    run("V5");
}

#[test]
fn v6_restrictions_and_valves() {
    if have(&["O2", "N2", "CH4"]) {
        run("V6");
    }
}
