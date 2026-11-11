//! `res vv run <case|all>` — verification and validation suite (spec 09).
//!
//! Phase 0 has one case, `tables`: the property-table acceptance of PLAN §6.

use std::path::Path;
use std::process::ExitCode;

use res_props::accept::{evaluate_fluid, markdown};

/// Fluids of the Phase 0 acceptance criterion.
const ACCEPTANCE_FLUIDS: [&str; 3] = ["O2", "CH4", "N2"];
/// Other v1 fluids: reported, not part of the criterion.
const OTHER_FLUIDS: [&str; 3] = ["He", "H2", "RP1"];

pub fn run(case: &str, tables: &Path) -> crate::AnyResult<ExitCode> {
    match case {
        "tables" | "all" => tables_case(tables),
        other => Err(format!("unknown V&V case '{other}' (available: tables, all)").into()),
    }
}

fn tables_case(dir: &Path) -> crate::AnyResult<ExitCode> {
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
    println!("\nresult: {}", if pass { "PASS" } else { "FAIL" });
    Ok(if pass {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}
