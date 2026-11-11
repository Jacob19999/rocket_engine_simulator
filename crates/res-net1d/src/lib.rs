//! `res-net1d`: the L1 flow network (spec 02).
//!
//! The whole engine at L1 is one system of conservation laws on a graph:
//! **pipes** (1D finite-volume domains), **junctions** (0D volumes),
//! **branches** (zero-length elements with a mass-flow law: orifices,
//! injectors, valves) and **boundaries** (tanks, reservoirs, ambient, caps).
//!
//! * [`net`] — network definition and state layout.
//! * [`rhs`] — `dy/dt = f(t, y)`: AUSM⁺-up / MUSCL pipes, nodes, branches.
//! * [`explicit`] — SSP-RK3; [`implicit`] — BDF2 + Newton + sparse LU, steady state.
//! * [`sim`] — time-stepping driver and conservation check.
//! * [`build`] — network from `engine.json`; [`record`] — result-store output.
//! * [`vv`] — verification cases V1–V6 (spec 09).

pub mod build;
pub mod closure;
pub mod explicit;
pub mod flux;
pub mod implicit;
pub mod net;
pub mod record;
pub mod rhs;
pub mod sim;
pub mod vv;

pub use net::{
    Branch, BranchKind, End, Link, Network, Node, NodeKind, NodePort, Pipe, PipeSpec, Side, Tank,
};
pub use rhs::{Ctx, Work};
pub use sim::{Mode, Sim, SolverOptions, Stats};

#[derive(Debug, thiserror::Error)]
pub enum NetError {
    #[error("{what}: {source}")]
    State {
        what: String,
        #[source]
        source: res_props::PropsError,
    },
    #[error(transparent)]
    Props(#[from] res_props::PropsError),
    #[error(transparent)]
    Valve(#[from] res_valve::ValveError),
    #[error(transparent)]
    Io(#[from] res_io::IoError),
    #[error(transparent)]
    Core(#[from] res_core::Error),
    #[error("network: {0}")]
    Build(String),
    #[error("solver: {0}")]
    Solver(String),
}

impl NetError {
    pub fn state(what: &str, source: res_props::PropsError) -> Self {
        NetError::State {
            what: what.to_string(),
            source,
        }
    }
}

pub type Result<T> = std::result::Result<T, NetError>;
