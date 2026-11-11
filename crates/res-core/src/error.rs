use std::path::PathBuf;

/// Errors raised by `res-core`.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("cannot read {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}: invalid JSON: {source}")]
    Json {
        path: PathBuf,
        #[source]
        source: serde_json::Error,
    },
    #[error("{path}: invalid YAML: {source}")]
    Yaml {
        path: PathBuf,
        #[source]
        source: serde_yaml_ng::Error,
    },
    #[error("invalid port reference '{0}': expected '<component>.<port>'")]
    PortRef(String),
    #[error("engine graph is invalid ({n_errors} error(s)); first: {first}")]
    Invalid { n_errors: usize, first: String },
}

pub type Result<T> = std::result::Result<T, Error>;
