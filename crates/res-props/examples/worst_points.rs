//! Diagnostic: list the reference points with the largest table errors.
//!
//! ```text
//! cargo run --release -p res-props --example worst_points -- data/fluids O2 20
//! ```

use res_props::{Container, FluidTable};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let dir = std::path::Path::new(args.get(1).map_or("data/fluids", String::as_str));
    let fluid = args.get(2).map_or("O2", String::as_str);
    let n_show: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(15);
    let table = FluidTable::load_named(dir, fluid)?;
    let reference = Container::read(&dir.join(format!("{fluid}.ref.rft")))?;
    let m = &table.meta;
    println!(
        "{fluid}: Tc = {} K, pc = {} Pa, rhoc = {} kg/m3, Tt = {} K",
        m.t_crit, m.p_crit, m.rho_crit, m.t_triple
    );
    for prefix in ["sp", "tp"] {
        let col = |n: &str| reference.array(&format!("{prefix}_{n}"));
        let (rho, e, p, t, c) = (col("rho")?, col("e")?, col("p")?, col("T")?, col("c")?);
        let mut rows: Vec<(f64, usize, [f64; 3])> = Vec::new();
        let mut over = [0usize; 3];
        let tol = if prefix == "sp" { 1e-3 } else { 5e-3 };
        for k in 0..rho.len() {
            if let Ok(st) = table.state(rho[k], e[k]) {
                let rel = [st.p / p[k] - 1.0, st.t / t[k] - 1.0, st.c / c[k] - 1.0];
                for q in 0..3 {
                    if rel[q].abs() > tol {
                        over[q] += 1;
                    }
                }
                rows.push((rel.iter().fold(0.0_f64, |a, b| a.max(b.abs())), k, rel));
            }
        }
        rows.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "--- {prefix}: points over tolerance [p, T, c] = {over:?} of {}",
            rho.len()
        );
        println!(
            "{:>12} {:>14} {:>12} {:>10} {:>9} {:>10} {:>10} {:>10}",
            "rho", "e", "p_ref", "T_ref", "Tc-T", "err_p", "err_T", "err_c"
        );
        for (_, k, rel) in rows.iter().take(n_show) {
            println!(
                "{:>12.5} {:>14.2} {:>12.5e} {:>10.4} {:>9.4} {:>10.2e} {:>10.2e} {:>10.2e}",
                rho[*k],
                e[*k],
                p[*k],
                t[*k],
                m.t_crit - t[*k],
                rel[0],
                rel[1],
                rel[2]
            );
        }
    }
    Ok(())
}
