//! Phase 0 acceptance (PLAN §6): table lookup reproduces CoolProp `p`, `T`, `c`
//! within 0.1 % (single phase) and 0.5 % (two-phase dome) on 10⁴ random points
//! for O2, CH4 and N2.
//!
//! Needs the generated tables:
//!
//! ```text
//! uv run --project tools python tools/gen_fluid_tables.py --fluids O2 CH4 N2
//! ```

use std::path::{Path, PathBuf};

use res_props::accept::{evaluate_fluid, markdown, TOL_SINGLE_PHASE, TOL_TWO_PHASE};
use res_props::{Container, FluidTable, Phase};

fn data_dir() -> PathBuf {
    match std::env::var_os("RES_DATA_DIR") {
        Some(d) => PathBuf::from(d).join("fluids"),
        None => Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/fluids"),
    }
}

fn require(fluid: &str) -> PathBuf {
    let dir = data_dir();
    let path = dir.join(format!("{fluid}.rft"));
    assert!(
        path.exists(),
        "{} is missing. Generate the tables first:\n    uv run --project tools python tools/gen_fluid_tables.py --fluids O2 CH4 N2",
        path.display()
    );
    dir
}

fn accept(fluid: &str) {
    let dir = require(fluid);
    let report = evaluate_fluid(&dir, fluid).unwrap();
    println!("{}", markdown(std::slice::from_ref(&report)));
    for (name, s, tol) in [
        ("single-phase", &report.single_phase, TOL_SINGLE_PHASE),
        ("two-phase", &report.two_phase, TOL_TWO_PHASE),
    ] {
        assert!(
            s.n >= 10_000,
            "{fluid} {name}: only {} reference points",
            s.n
        );
        assert_eq!(
            s.n_lookup_failed, 0,
            "{fluid} {name}: lookups failed, first: {:?}",
            s.first_failure
        );
        assert_eq!(
            s.n_wrong_phase, 0,
            "{fluid} {name}: wrong phase, first: {:?}",
            s.first_failure
        );
        assert!(
            s.max.iter().all(|&m| m <= tol),
            "{fluid} {name}: max relative errors [p, T, c] = {:?} exceed {tol}; worst point {:?}",
            s.max,
            s.worst
        );
    }
}

#[test]
fn accept_o2() {
    accept("O2");
}

#[test]
fn accept_ch4() {
    accept("CH4");
}

#[test]
fn accept_n2() {
    accept("N2");
}

/// Spec 01 §3.1 `[VERIFY]`: critical points quoted in the spec against the
/// reference equations of state shipped with CoolProp (the reducing
/// temperature of each EOS is the published critical temperature).
#[test]
fn critical_points_match_the_spec() {
    for (fluid, t_c, p_c) in [
        ("O2", 154.58, 5.043e6),
        ("CH4", 190.56, 4.599e6),
        ("N2", 126.19, 3.396e6),
    ] {
        let dir = require(fluid);
        let c = Container::read(&dir.join(format!("{fluid}.rft"))).unwrap();
        let t_red = c.num("T_reducing").unwrap();
        let p_rep = c.num("p_crit_reported").unwrap();
        assert!(
            (t_red / t_c - 1.0).abs() < 1e-4,
            "{fluid}: T_c {t_red} vs spec {t_c}"
        );
        assert!(
            (p_rep / p_c - 1.0).abs() < 1e-3,
            "{fluid}: p_c {p_rep} vs spec {p_c}"
        );
    }
}

/// Out-of-range lookups are errors, not clamped (spec 01 §3.1).
#[test]
fn out_of_range_is_an_error() {
    let t = FluidTable::load_named(&require("O2"), "O2").unwrap();
    let (rho_lo, rho_hi) = t.rho_range();
    let (e_lo, e_hi) = t.e_range();
    assert!(t.state(rho_lo * 0.5, 0.0).is_err());
    assert!(t.state(rho_hi * 2.0, 0.0).is_err());
    assert!(t.state(1.0, e_hi + 1.0).is_err());
    assert!(t.state(1.0, e_lo - 1.0).is_err());
    assert!(t.state(-1.0, 0.0).is_err());
    assert!(t.state(f64::NAN, 0.0).is_err());
    // liquid density with gas-like energy: far above 100 MPa
    assert!(t.state(1200.0, 0.5 * e_hi).is_err());
    // room-temperature gas far below 1 kPa
    let gas = t.state_pt(101_325.0, 300.0).unwrap();
    assert!(t.state(gas.rho * 1e-3, gas.e).is_err());
}

/// Physical sanity of a few well-known oxygen states.
#[test]
fn oxygen_landmarks() {
    let t = FluidTable::load_named(&require("O2"), "O2").unwrap();
    // normal boiling point 90.19 K at 1 atm; saturated liquid ~1141 kg/m³
    let (t_sat, rho_l, rho_v, h_l, h_v) = t.saturation_p(101_325.0).unwrap();
    assert!((t_sat - 90.19).abs() < 0.05, "T_sat(1 atm) = {t_sat}");
    assert!((rho_l - 1141.0).abs() < 2.0, "rho_l = {rho_l}");
    assert!((rho_v - 4.47).abs() < 0.05, "rho_v = {rho_v}");
    assert!(
        ((h_v - h_l) - 213.0e3).abs() < 1.5e3,
        "latent heat = {}",
        h_v - h_l
    );
    // ideal-gas limit at ambient conditions
    let g = t.state_pt(101_325.0, 300.0).unwrap();
    assert_eq!(g.phase, Phase::Gas);
    assert!((g.rho / (101_325.0 / (t.meta.r_specific * 300.0)) - 1.0).abs() < 2e-3);
    assert!((g.c - 330.0).abs() < 2.0, "c = {}", g.c);
    let tr = t.transport(&g).unwrap();
    assert!((tr.mu - 2.07e-5).abs() < 0.05e-5, "mu = {}", tr.mu);
    assert!((tr.cp - 920.0).abs() < 10.0, "cp = {}", tr.cp);
    // subcooled liquid at tank conditions
    let l = t.state_pt(3.0e6, 90.0).unwrap();
    assert_eq!(l.phase, Phase::Liquid);
    assert_eq!(l.x, -1.0);
    assert!(
        l.rho > 1140.0 && l.rho < 1160.0 && l.c > 850.0 && l.c < 1000.0,
        "rho = {}, c = {}",
        l.rho,
        l.c
    );
    // a two-phase state: quality is recovered
    let x = 0.3;
    let v = (1.0 - x) / rho_l + x / rho_v;
    let (el, ev) = (h_l - 101_325.0 / rho_l, h_v - 101_325.0 / rho_v);
    let m = t.state(1.0 / v, el + x * (ev - el)).unwrap();
    assert_eq!(m.phase, Phase::TwoPhase);
    assert!(
        (m.x - x).abs() < 1e-4
            && (m.p / 101_325.0 - 1.0).abs() < 1e-3
            && (m.t - t_sat).abs() < 0.01,
        "{m:?}"
    );
    assert!(t.transport(&m).is_ok());
}

/// The table is continuous across the saturation line: p and T agree on both
/// sides, and only the sound speed jumps.
#[test]
fn continuous_across_saturation_line() {
    for fluid in ["O2", "CH4", "N2"] {
        let t = FluidTable::load_named(&require(fluid), fluid).unwrap();
        let sat = &t.sat;
        for frac in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let th = sat.theta_reliable + frac * (sat.theta_max - sat.theta_reliable) * 0.98;
            let p_sat = sat.ev(&sat.p, th).0;
            if p_sat < t.meta.p_min * 1.01 {
                continue;
            }
            for (rho_f, e_f) in [(&sat.rho_l, &sat.e_l), (&sat.rho_v, &sat.e_v)] {
                let (rho, e) = (sat.ev(rho_f, th).0, sat.ev(e_f, th).0);
                // a step small enough that the stiff liquid's (∂p/∂e)_ρ ~ 3 kPa per J/kg does not matter
                let de = 1e-10 * (e.abs() + 1.0e3);
                let (outside, inside) =
                    (t.state(rho, e + de).unwrap(), t.state(rho, e - de).unwrap());
                assert_ne!(outside.phase, Phase::TwoPhase);
                assert_eq!(inside.phase, Phase::TwoPhase);
                let tol = 2e-4 * p_sat + 5.0;
                assert!(
                    (outside.p - p_sat).abs() < tol && (inside.p - p_sat).abs() < tol,
                    "{fluid} θ={th}: {} | {} vs {p_sat}",
                    outside.p,
                    inside.p
                );
                assert!((outside.t - inside.t).abs() < 1e-3 * outside.t);
                assert!(
                    inside.c < outside.c,
                    "{fluid}: equilibrium sound speed must drop inside the dome"
                );
            }
        }
    }
}

/// Inverse lookups return states of the primary table: (p,h), (p,T), (p,s) → same (ρ, e).
#[test]
fn inverse_lookups_round_trip() {
    for fluid in ["O2", "CH4", "N2"] {
        let dir = require(fluid);
        let t = FluidTable::load_named(&dir, fluid).unwrap();
        let reference = Container::read(&dir.join(format!("{fluid}.ref.rft"))).unwrap();
        let mut fails = [0usize; 3];
        let mut n = [0usize; 3];
        let mut first: [Option<String>; 3] = [None, None, None];
        for prefix in ["sp", "tp"] {
            let rho = reference.array(&format!("{prefix}_rho")).unwrap();
            let e = reference.array(&format!("{prefix}_e")).unwrap();
            for k in (0..rho.len()).step_by(5) {
                let st = t.state(rho[k], e[k]).unwrap();
                let close = |r: &res_props::State| {
                    (r.rho / st.rho - 1.0).abs() < 1e-7
                        && (r.e - st.e).abs() < 1e-7 * (st.e.abs() + st.c * st.c)
                };
                let mut record =
                    |which: usize, res: res_props::error::Result<res_props::State>, label: &str| {
                        n[which] += 1;
                        if !res.as_ref().is_ok_and(close) {
                            fails[which] += 1;
                            first[which].get_or_insert_with(|| {
                                format!(
                                    "{label} at p = {}, T = {}, rho = {}, e = {}, {:?}: {:?}",
                                    st.p,
                                    st.t,
                                    st.rho,
                                    st.e,
                                    st.phase,
                                    res.map(|r| (r.rho, r.e))
                                )
                            });
                        }
                    };
                record(0, t.state_ph(st.p, st.h), "state_ph");
                record(2, t.state_ps(st.p, st.s), "state_ps");
                if st.phase != Phase::TwoPhase {
                    record(1, t.state_pt(st.p, st.t), "state_pt");
                }
            }
        }
        println!("{fluid}: inverse round trips (p,h) {}/{} failed, (p,T) {}/{} failed, (p,s) {}/{} failed", fails[0], n[0], fails[1], n[1], fails[2], n[2]);
        assert_eq!(fails, [0, 0, 0], "{fluid}: first failures: {first:#?}");
    }
}
