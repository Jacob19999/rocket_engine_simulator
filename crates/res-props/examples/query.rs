//! Diagnostic: print the table state at given `(rho, e)` pairs.
//!
//! ```text
//! cargo run --release -p res-props --example query -- data/fluids O2 1141 -133e3 4.5 -1e4
//! ```

use res_props::FluidTable;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 5 || args.len() % 2 == 0 {
        eprintln!("usage: query <table dir> <fluid> <rho> <e> [<rho> <e> ...]");
        std::process::exit(2);
    }
    let table = FluidTable::load_named(std::path::Path::new(&args[1]), &args[2])?;
    for pair in args[3..].chunks(2) {
        let (rho, e): (f64, f64) = (pair[0].parse()?, pair[1].parse()?);
        match table.state(rho, e) {
            Ok(s) => println!(
                "rho={rho} e={e}: p={:.6e} T={:.5} c={:.4} x={:.5} s={:.4} h={:.6e} {:?}",
                s.p, s.t, s.c, s.x, s.s, s.h, s.phase
            ),
            Err(err) => println!("rho={rho} e={e}: ERROR {err}"),
        }
    }
    Ok(())
}
