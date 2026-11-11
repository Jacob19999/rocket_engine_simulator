//! `res vv run <case|all>` — verification and validation suite (spec 09).
//!
//! * `tables` — Phase 0: property-table lookup vs CoolProp (PLAN §6).
//! * `V1` … `V6` — Phase 1: L1 flow network (spec 09 §1).
//! * `phase1` — V1–V6; `all` — everything.

use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use res_props::accept::{evaluate_fluid, markdown};

/// Fluids of the Phase 0 acceptance criterion.
const ACCEPTANCE_FLUIDS: [&str; 3] = ["O2", "CH4", "N2"];
/// Other v1 fluids: reported, not part of the criterion.
const OTHER_FLUIDS: [&str; 3] = ["He", "H2", "RP1"];

pub fn run(case: &str, tables: &Path) -> crate::AnyResult<ExitCode> {
    let lower = case.to_ascii_lowercase();
    let pass = match lower.as_str() {
        "tables" => tables_case(tables)?,
        "phase1" => phase1(&res_net1d::vv::CASES, tables)?,
        "all" => {
            let t = tables_case(tables)?;
            let p = phase1(&res_net1d::vv::CASES, tables)?;
            t && p
        }
        c if res_net1d::vv::CASES
            .iter()
            .any(|v| v.eq_ignore_ascii_case(c)) =>
        {
            phase1(&[case], tables)?
        }
        other => {
            return Err(format!(
                "unknown V&V case '{other}' (available: tables, V1–V6, phase1, all)"
            )
            .into())
        }
    };
    println!("\nresult: {}", if pass { "PASS" } else { "FAIL" });
    Ok(if pass {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn phase1(cases: &[&str], tables: &Path) -> crate::AnyResult<bool> {
    let mut pass = true;
    for id in cases {
        let t0 = Instant::now();
        let rep = res_net1d::vv::run_case(id, tables)?;
        println!("{}", rep.markdown());
        println!(
            "{}: {} ({:.1} s)\n",
            rep.id,
            if rep.pass() { "pass" } else { "FAIL" },
            t0.elapsed().as_secs_f64()
        );
        pass &= rep.pass();
    }
    Ok(pass)
}

fn tables_case(dir: &Path) -> crate::AnyResult<bool> {
    println!("V&V case `tables`: table lookup vs CoolProp, p/T/c within 0.1 % (single phase) and 0.5 % (two-phase), 10^4 random points each\n");
    let mut gating = Vec::new();
    for fluid in ACCEPTANCE_FLUIDS {
        gating.push(evaluate_fluid(dir, fluid)?);
    }
    println!("Acceptance fluids:\n\n{}", markdown(&gating));
    let mut other = Vec::new();
    for fluid in OTHER_FLUIDS {
        match evaluate_fluid(dir, fluid) {
            Ok(r) => other.push(r),
            Err(e) => println!("{fluid}: not evaluated ({e})"),
        }
    }
    if !other.is_empty() {
        println!("Other v1 fluids (informative):\n\n{}", markdown(&other));
        for r in &other {
            for (name, s) in [
                ("single-phase", &r.single_phase),
                ("two-phase", &r.two_phase),
            ] {
                if let Some(f) = &s.first_failure {
                    println!("{} {name}: first lookup failure: {f}", r.fluid);
                }
            }
        }
    }
    let pass = gating.iter().all(res_props::accept::AcceptReport::passes);
    println!("tables: {}", if pass { "pass" } else { "FAIL" });
    Ok(pass)
}
