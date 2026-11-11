//! `res-props`: fluid properties for the solvers.
//!
//! Phase 0 implements spec 01 §3.1, pure real fluids: a table generated
//! offline by `tools/gen_fluid_tables.py` (CoolProp) and looked up here in the
//! conservative variables `(ρ, e)` with no iteration in single-phase regions.
//! Phase 1 adds a calorically perfect ideal gas ([`IdealGas`], for the V1 and
//! V5 verification cases) and [`Fluid`], one handle for both. Ideal-gas
//! mixtures (§3.3), HRM (§3.2) and the cubic EOS (§3.4) arrive with the phases
//! that need them.
//!
//! ```no_run
//! use res_props::FluidTable;
//! let o2 = FluidTable::load("data/fluids/O2.rft".as_ref())?;
//! let s = o2.state(1141.0, -133.0e3)?; // liquid oxygen near 90 K
//! println!("p = {} Pa, T = {} K, c = {} m/s", s.p, s.t, s.c);
//! # Ok::<(), res_props::PropsError>(())
//! ```

pub mod accept;
pub mod axis;
pub mod container;
pub mod error;
pub mod fluid;
pub mod hermite;
pub mod ideal;
pub mod sat;
pub mod table;

pub use container::Container;
pub use error::{PropsError, RangeReason};
pub use fluid::{Fluid, FluidLibrary};
pub use ideal::IdealGas;
pub use table::{FluidTable, Phase, State, TableMeta, Transport};
