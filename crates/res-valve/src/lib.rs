//! `res-valve`: restriction laws, valve flow characteristics and actuators
//! (spec 02 §4 restriction laws, §6 valves).
//!
//! * [`restriction`] — effective-area flow laws: liquid with cavitation limit,
//!   ideal gas, homogeneous-equilibrium (HEM) isentropic flux, Dyer blend.
//! * [`characteristic`] — `χ(x)`: linear, equal-percentage, quick-opening,
//!   vendor table, poppet.
//! * [`actuator`] — ideal, servo, pneumatic (pilot solenoid + LuGre friction),
//!   check/relief poppet.
//!
//! The network solver (`res-net1d`) uses these as branch elements.

pub mod actuator;
pub mod characteristic;
pub mod restriction;

pub use actuator::{Actuator, Command, Inputs, Model};
pub use characteristic::Characteristic;
pub use restriction::{Law, RestrictionOpts};

/// `C_d A` per unit US flow coefficient, m² (spec 02 §6.1); the same value as
/// `res_core::units::to_si::CV_TO_CDA`, repeated so that this crate does not
/// depend on the engine graph.
pub const CV_TO_CDA: f64 = 1.698e-5;

#[derive(Debug, thiserror::Error)]
pub enum ValveError {
    #[error(transparent)]
    Props(#[from] res_props::PropsError),
    #[error("HEM restriction: {msg}")]
    Hem { msg: String },
    #[error("valve parameters: {0}")]
    Param(String),
}

pub type Result<T> = std::result::Result<T, ValveError>;
