//! `res-io`: the result store (spec 08 §2).
//!
//! A run is a directory:
//!
//! ```text
//! run_0001/
//!   manifest.json            schema, engine.json copy, run config, git hash, versions, table hashes, wall time
//!   series/<group>/          0D time series; one array per signal, `time` shared per cadence group
//!   fields1d/<pipe>/         arrays [n_frames × n_cells] per variable, plus `x` and `time`
//!   events.json              controller state changes, redlines, solver warnings (with time)
//! ```
//!
//! Every array is two files: `<name>.json` (sidecar: dtype, shape, chunking,
//! units, min, max, chunk index) and `<name>.bin` (concatenated zstd frames,
//! one per chunk of up to `chunk` time frames, little-endian `f32` for fields
//! and `f64` for series). Concatenated zstd frames are themselves a valid zstd
//! stream, so a reader may decompress the whole file or seek to one chunk
//! through the index. Readable from Rust, Python and the browser.
//!
//! `fields2d/`, `fields3d/`, `rom/` and VTK export are added with the solvers
//! that produce them (Phases 4, 5, 9).

mod array;
mod store;

pub use array::{ArrayMeta, ArrayReader, ArrayWriter, ChunkEntry, Dtype};
pub use store::{
    next_run_dir, Event, Field1dWriter, FieldGroupInfo, Manifest, ResultReader, ResultWriter,
    SeriesGroupInfo, SeriesWriter, SignalInfo, RESULT_SCHEMA,
};

use std::path::PathBuf;

#[derive(Debug, thiserror::Error)]
pub enum IoError {
    #[error("{path}: {source}")]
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
    #[error("{path}: {msg}")]
    Format { path: PathBuf, msg: String },
    #[error("frame has {got} values, expected {expected}")]
    FrameSize { got: usize, expected: usize },
    #[error("result store has no {kind} named '{name}'")]
    NotFound { kind: &'static str, name: String },
}

pub type Result<T> = std::result::Result<T, IoError>;

/// Default number of time frames per compressed chunk (spec 08 §2).
pub const DEFAULT_CHUNK_FRAMES: usize = 64;
/// zstd compression level (spec 08 §2).
pub const ZSTD_LEVEL: i32 = 3;

pub(crate) fn io_err(path: &std::path::Path) -> impl FnOnce(std::io::Error) -> IoError + '_ {
    move |source| IoError::Io {
        path: path.to_path_buf(),
        source,
    }
}

/// Write a file atomically (temp file + rename) so a concurrent reader never
/// sees a half-written sidecar or manifest.
pub(crate) fn write_atomic(path: &std::path::Path, bytes: &[u8]) -> Result<()> {
    let tmp = path.with_extension("tmp");
    std::fs::write(&tmp, bytes).map_err(io_err(&tmp))?;
    std::fs::rename(&tmp, path).map_err(io_err(path))
}
