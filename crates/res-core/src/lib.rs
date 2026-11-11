//! `res-core`: conventions shared by every crate of the rocket engine simulator.
//!
//! * [`units`] — SI constants and IO-boundary conversions (spec 01 §1).
//! * [`graph`] — the `engine.json` schema (spec 01 §2).
//! * [`registry`] — component types, their ports and parameters.
//! * [`validate`] — load-time validation of an engine graph.
//! * [`controller`] — signal references of a `controller.yaml` (resolution check only; the
//!   controller itself is `res-control`, Phase 2).
//! * [`atmosphere`] — US Standard Atmosphere 1976 (spec 01 §4).

pub mod atmosphere;
pub mod controller;
pub mod error;
pub mod graph;
pub mod registry;
pub mod units;
pub mod validate;

pub use error::{Error, Result};
pub use graph::{Component, Connection, Engine, Environment, Level, PortRef};
pub use registry::{ComponentSpec, PortKind};
pub use validate::{Issue, Report, Severity};
