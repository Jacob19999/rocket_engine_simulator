use std::path::PathBuf;

/// Why a lookup is outside the tabulated range (spec 01 §3.1: out-of-range
/// lookups are an error, never clamped).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RangeReason {
    /// Density outside the table's density axis (or not a positive number).
    Density,
    /// Internal energy outside the table's energy axis.
    Energy,
    /// Inside the axes but no property data at this state.
    NoData,
    TemperatureLow,
    TemperatureHigh,
    PressureLow,
    PressureHigh,
    /// Two-phase state colder than the triple point.
    BelowTriplePoint,
}

#[derive(Debug, thiserror::Error)]
pub enum PropsError {
    #[error("cannot read {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}: not a valid property table: {msg}")]
    Format { path: PathBuf, msg: String },
    #[error("property table has no array '{0}'")]
    MissingArray(String),
    #[error(
        "state rho = {rho} kg/m³, e = {e} J/kg is outside the property table range ({reason:?})"
    )]
    OutOfRange {
        rho: f64,
        e: f64,
        reason: RangeReason,
    },
    #[error("state rho = {rho} kg/m³, e = {e} J/kg has non-positive c² = {c2} in the table")]
    NonPhysical { rho: f64, e: f64, c2: f64 },
    #[error("transport properties are not available at rho = {rho} kg/m³, e = {e} J/kg")]
    TransportUnavailable { rho: f64, e: f64 },
    #[error("no state found for {what}")]
    NoConvergence { what: String },
}

pub type Result<T> = std::result::Result<T, PropsError>;
