//! Phase 0 acceptance: compare table lookups with independent CoolProp
//! reference points (`<fluid>.ref.rft`, written by the table generator).
//!
//! Criterion (PLAN §6, Phase 0): `p`, `T`, `c` within 0.1 % in single-phase
//! states and 0.5 % in the two-phase dome, on 10⁴ random points per fluid.

use std::path::Path;

use crate::container::Container;
use crate::error::Result;
use crate::table::{FluidTable, Phase};

pub const TOL_SINGLE_PHASE: f64 = 1.0e-3;
pub const TOL_TWO_PHASE: f64 = 5.0e-3;

/// Error statistics of one region for the three checked quantities `[p, T, c]`.
#[derive(Clone, Debug, Default)]
pub struct RegionStats {
    pub n: usize,
    /// Reference points the table refused (out of range / no data).
    pub n_lookup_failed: usize,
    /// Points classified into the wrong region (single- vs two-phase).
    pub n_wrong_phase: usize,
    pub max: [f64; 3],
    pub p99: [f64; 3],
    pub median: [f64; 3],
    /// Points above the tolerance, per quantity.
    pub n_over: [usize; 3],
    /// Largest absolute pressure error, Pa.
    pub max_abs_p: f64,
    /// `(rho, e, relative errors)` of the worst point by any quantity.
    pub worst: Option<(f64, f64, [f64; 3])>,
    pub first_failure: Option<String>,
}

impl RegionStats {
    pub fn passes(&self, tol: f64) -> bool {
        self.n > 0
            && self.n_lookup_failed == 0
            && self.n_wrong_phase == 0
            && self.max.iter().all(|&m| m <= tol)
    }
}

#[derive(Clone, Debug)]
pub struct AcceptReport {
    pub fluid: String,
    pub single_phase: RegionStats,
    pub two_phase: RegionStats,
}

impl AcceptReport {
    pub fn passes(&self) -> bool {
        self.single_phase.passes(TOL_SINGLE_PHASE) && self.two_phase.passes(TOL_TWO_PHASE)
    }
}

fn region(
    table: &FluidTable,
    reference: &Container,
    prefix: &str,
    two_phase: bool,
    tol: f64,
) -> Result<RegionStats> {
    let col = |name: &str| reference.array(&format!("{prefix}_{name}"));
    let (rho, e, p, t, c) = (col("rho")?, col("e")?, col("p")?, col("T")?, col("c")?);
    let mut stats = RegionStats {
        n: rho.len(),
        ..Default::default()
    };
    let mut errs: [Vec<f64>; 3] = [
        Vec::with_capacity(rho.len()),
        Vec::with_capacity(rho.len()),
        Vec::with_capacity(rho.len()),
    ];
    let mut worst_val = 0.0;
    for k in 0..rho.len() {
        let st = match table.state(rho[k], e[k]) {
            Ok(st) => st,
            Err(err) => {
                stats.n_lookup_failed += 1;
                stats.first_failure.get_or_insert_with(|| {
                    format!("{err} (reference p = {} Pa, T = {} K)", p[k], t[k])
                });
                continue;
            }
        };
        if (st.phase == Phase::TwoPhase) != two_phase {
            stats.n_wrong_phase += 1;
            stats.first_failure.get_or_insert_with(|| {
                format!(
                    "rho = {}, e = {} classified as {:?} (reference p = {} Pa, T = {} K)",
                    rho[k], e[k], st.phase, p[k], t[k]
                )
            });
            continue;
        }
        let rel = [
            (st.p / p[k] - 1.0).abs(),
            (st.t / t[k] - 1.0).abs(),
            (st.c / c[k] - 1.0).abs(),
        ];
        stats.max_abs_p = stats.max_abs_p.max((st.p - p[k]).abs());
        for q in 0..3 {
            errs[q].push(rel[q]);
            stats.max[q] = stats.max[q].max(rel[q]);
            if rel[q] > tol {
                stats.n_over[q] += 1;
            }
        }
        let m = rel[0].max(rel[1]).max(rel[2]);
        if m > worst_val {
            worst_val = m;
            stats.worst = Some((rho[k], e[k], rel));
        }
    }
    for (q, v) in errs.iter_mut().enumerate() {
        if v.is_empty() {
            continue;
        }
        v.sort_by(f64::total_cmp);
        stats.median[q] = v[v.len() / 2];
        stats.p99[q] = v[((v.len() as f64 * 0.99) as usize).min(v.len() - 1)];
    }
    Ok(stats)
}

/// Evaluate a loaded table against a loaded reference file.
pub fn evaluate(table: &FluidTable, reference: &Container) -> Result<AcceptReport> {
    Ok(AcceptReport {
        fluid: table.meta.fluid.clone(),
        single_phase: region(table, reference, "sp", false, TOL_SINGLE_PHASE)?,
        two_phase: region(table, reference, "tp", true, TOL_TWO_PHASE)?,
    })
}

/// Load `<dir>/<fluid>.rft` and `<dir>/<fluid>.ref.rft` and evaluate.
pub fn evaluate_fluid(dir: &Path, fluid: &str) -> Result<AcceptReport> {
    let table = FluidTable::load_named(dir, fluid)?;
    let reference = Container::read(&dir.join(format!("{fluid}.ref.rft")))?;
    if reference
        .header
        .get("table_sha256")
        .and_then(|v| v.as_str())
        != Some(table.meta.sha256.as_str())
    {
        return Err(crate::PropsError::Format {
            path: reference.path.clone(),
            msg: "reference points were generated for a different table file; regenerate both"
                .into(),
        });
    }
    evaluate(&table, &reference)
}

/// Markdown table of the results, as recorded in `docs/vv/phase0.md`.
pub fn markdown(reports: &[AcceptReport]) -> String {
    let mut out = String::from(
        "| Fluid | Region | Points | Lookup failures | max err p | max err T | max err c | p99 err p | p99 err c | max abs err p (Pa) | Limit | Result |\n|---|---|---|---|---|---|---|---|---|---|---|---|\n",
    );
    for r in reports {
        for (name, s, tol) in [
            ("single-phase", &r.single_phase, TOL_SINGLE_PHASE),
            ("two-phase", &r.two_phase, TOL_TWO_PHASE),
        ] {
            out.push_str(&format!(
                "| {} | {} | {} | {} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.3} | {:.1e} | {} |\n",
                r.fluid,
                name,
                s.n,
                s.n_lookup_failed + s.n_wrong_phase,
                s.max[0],
                s.max[1],
                s.max[2],
                s.p99[0],
                s.p99[2],
                s.max_abs_p,
                tol,
                if s.passes(tol) { "pass" } else { "FAIL" }
            ));
        }
    }
    out
}
