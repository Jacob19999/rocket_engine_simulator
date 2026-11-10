//! Diagnostic: inverse lookups.
//!
//! ```text
//! cargo run --release -p res-props --example inverse -- data/fluids O2 ph 3e6 -130e3
//! cargo run --release -p res-props --example inverse -- data/fluids O2 pt 3e6 90
//! cargo run --release -p res-props --example inverse -- data/fluids O2 ps 3e6 2900
//! ```

use res_props::FluidTable;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 6 {
        eprintln!("usage: inverse <table dir> <fluid> ph|pt|ps <p> <h|T|s>");
        std::process::exit(2);
    }
    let table = FluidTable::load_named(std::path::Path::new(&args[1]), &args[2])?;
    let (p, b): (f64, f64) = (args[4].parse()?, args[5].parse()?);
    let res = match args[3].as_str() {
        "ph" => table.state_ph(p, b),
        "pt" => table.state_pt(p, b),
        "ps" => table.state_ps(p, b),
        other => return Err(format!("unknown pair '{other}'").into()),
    };
    match res {
        Ok(s) => println!(
            "rho={:.10} e={:.6} p={:.6e} T={:.5} c={:.4} x={:.5} s={:.4} h={:.6e} {:?}",
            s.rho, s.e, s.p, s.t, s.c, s.x, s.s, s.h, s.phase
        ),
        Err(err) => println!("ERROR {err}"),
    }
    Ok(())
}
