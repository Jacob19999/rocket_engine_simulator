//! The run directory: manifest, series groups, 1D field groups, events.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::array::{ArrayReader, ArrayWriter, Dtype};
use crate::{io_err, write_atomic, IoError, Result, DEFAULT_CHUNK_FRAMES};

pub const RESULT_SCHEMA: &str = "res.result/1";

/// A named signal of a series group or a variable of a field group.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SignalInfo {
    pub name: String,
    /// Array path relative to the run directory, without extension, `/`-separated.
    pub path: String,
    pub units: String,
}

/// 0D time series sharing one time base.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeriesGroupInfo {
    pub time: String,
    pub signals: Vec<SignalInfo>,
}

/// 1D field frames `[n_frames × n_cells]` of one pipe-like domain.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FieldGroupInfo {
    pub time: String,
    /// Cell-centre coordinates, m.
    pub x: String,
    pub n_cells: usize,
    pub vars: Vec<SignalInfo>,
}

/// `manifest.json` (spec 08 §2).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    pub schema: String,
    pub name: String,
    pub created_utc: String,
    /// `running`, `complete` or `failed`.
    pub status: String,
    /// True for placeholder data that did not come from a physics solver.
    #[serde(default)]
    pub synthetic: bool,
    /// Copy of the engine graph the run used.
    pub engine: Value,
    pub run_config: Value,
    pub git_hash: String,
    pub solver_versions: BTreeMap<String, String>,
    /// Property/thermochemistry table → SHA-256.
    pub table_hashes: BTreeMap<String, String>,
    pub wall_time_s: f64,
    pub series: BTreeMap<String, SeriesGroupInfo>,
    pub fields1d: BTreeMap<String, FieldGroupInfo>,
    pub events: String,
}

/// An entry of `events.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Event {
    /// Simulation time, s.
    pub t: f64,
    /// `controller`, `redline`, `solver`, …
    pub kind: String,
    pub source: String,
    pub message: String,
}

/// UTC timestamp `YYYY-MM-DDThh:mm:ssZ` without a date-time dependency.
fn utc_now() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs()) as i64;
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // civil-from-days (H. Hinnant), valid for the proleptic Gregorian calendar
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let (d, m) = (
        doy - (153 * mp + 2) / 5 + 1,
        if mp < 10 { mp + 3 } else { mp - 9 },
    );
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

/// `git rev-parse HEAD` of the directory, or `unknown`.
pub fn git_hash(dir: &Path) -> String {
    std::process::Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(["rev-parse", "HEAD"])
        .output()
        .ok()
        .filter(|o| o.status.success())
        .and_then(|o| String::from_utf8(o.stdout).ok())
        .map_or_else(|| "unknown".to_string(), |s| s.trim().to_string())
}

/// First unused `run_NNNN` under `parent` (short paths: Windows long-path limit).
pub fn next_run_dir(parent: &Path) -> PathBuf {
    let mut n = 1;
    loop {
        let dir = parent.join(format!("run_{n:04}"));
        if !dir.exists() {
            return dir;
        }
        n += 1;
    }
}

fn check_name(kind: &'static str, name: &str) -> Result<()> {
    let ok = !name.is_empty()
        && name.len() <= 80
        && name
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
        && !name.starts_with('.')
        && !name.contains("..");
    if ok {
        Ok(())
    } else {
        Err(IoError::NotFound {
            kind,
            name: format!("{name} (names may use letters, digits, '_', '-', '.')"),
        })
    }
}

/// Writes one run directory.
pub struct ResultWriter {
    root: PathBuf,
    manifest: Manifest,
    events: Vec<Event>,
}

impl ResultWriter {
    /// Create the run directory and write the initial manifest (`status: running`).
    pub fn create(root: &Path, name: &str, engine: Value, run_config: Value) -> Result<Self> {
        std::fs::create_dir_all(root).map_err(io_err(root))?;
        let manifest = Manifest {
            schema: RESULT_SCHEMA.into(),
            name: name.into(),
            created_utc: utc_now(),
            status: "running".into(),
            synthetic: false,
            engine,
            run_config,
            git_hash: git_hash(root),
            solver_versions: BTreeMap::new(),
            table_hashes: BTreeMap::new(),
            wall_time_s: 0.0,
            series: BTreeMap::new(),
            fields1d: BTreeMap::new(),
            events: "events.json".into(),
        };
        let writer = Self {
            root: root.to_path_buf(),
            manifest,
            events: Vec::new(),
        };
        writer.write_manifest()?;
        writer.write_events()?;
        Ok(writer)
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    pub fn manifest_mut(&mut self) -> &mut Manifest {
        &mut self.manifest
    }

    fn write_manifest(&self) -> Result<()> {
        write_atomic(
            &self.root.join("manifest.json"),
            &serde_json::to_vec_pretty(&self.manifest).expect("manifest is serializable"),
        )
    }

    fn write_events(&self) -> Result<()> {
        write_atomic(
            &self.root.join("events.json"),
            &serde_json::to_vec_pretty(&self.events).expect("events are serializable"),
        )
    }

    /// Start a series group: `signals` are `(name, units)`. One `time` array is shared.
    pub fn series_group(
        &mut self,
        group: &str,
        signals: &[(&str, &str)],
        chunk_frames: usize,
    ) -> Result<SeriesWriter> {
        check_name("series group", group)?;
        let dir = self.root.join("series").join(group);
        let rel = |n: &str| format!("series/{group}/{n}");
        let mut infos = Vec::new();
        let mut arrays = Vec::new();
        for &(name, units) in signals {
            check_name("signal", name)?;
            arrays.push(ArrayWriter::create(
                &dir.join(name),
                Dtype::F64,
                &[],
                chunk_frames,
                units,
            )?);
            infos.push(SignalInfo {
                name: name.into(),
                path: rel(name),
                units: units.into(),
            });
        }
        let time = ArrayWriter::create(&dir.join("time"), Dtype::F64, &[], chunk_frames, "s")?;
        self.manifest.series.insert(
            group.into(),
            SeriesGroupInfo {
                time: rel("time"),
                signals: infos,
            },
        );
        self.write_manifest()?;
        Ok(SeriesWriter { time, arrays })
    }

    /// Start a 1D field group for a domain with cell-centre coordinates `x`.
    pub fn field1d(
        &mut self,
        domain: &str,
        x: &[f64],
        vars: &[(&str, &str)],
    ) -> Result<Field1dWriter> {
        check_name("field group", domain)?;
        let dir = self.root.join("fields1d").join(domain);
        let rel = |n: &str| format!("fields1d/{domain}/{n}");
        let mut xw = ArrayWriter::create(&dir.join("x"), Dtype::F64, &[x.len()], 1, "m")?;
        xw.append(x)?;
        xw.finish()?;
        let mut infos = Vec::new();
        let mut arrays = Vec::new();
        for &(name, units) in vars {
            check_name("field variable", name)?;
            arrays.push(ArrayWriter::create(
                &dir.join(name),
                Dtype::F32,
                &[x.len()],
                DEFAULT_CHUNK_FRAMES,
                units,
            )?);
            infos.push(SignalInfo {
                name: name.into(),
                path: rel(name),
                units: units.into(),
            });
        }
        let time = ArrayWriter::create(
            &dir.join("time"),
            Dtype::F64,
            &[],
            DEFAULT_CHUNK_FRAMES,
            "s",
        )?;
        self.manifest.fields1d.insert(
            domain.into(),
            FieldGroupInfo {
                time: rel("time"),
                x: rel("x"),
                n_cells: x.len(),
                vars: infos,
            },
        );
        self.write_manifest()?;
        Ok(Field1dWriter { time, arrays })
    }

    /// Record an event and rewrite `events.json`.
    pub fn event(&mut self, t: f64, kind: &str, source: &str, message: &str) -> Result<()> {
        self.events.push(Event {
            t,
            kind: kind.into(),
            source: source.into(),
            message: message.into(),
        });
        self.write_events()
    }

    /// Finalize the manifest. Group writers must be finished by the caller first.
    pub fn finish(mut self, status: &str, wall_time_s: f64) -> Result<Manifest> {
        self.manifest.status = status.into();
        self.manifest.wall_time_s = wall_time_s;
        self.write_manifest()?;
        self.write_events()?;
        Ok(self.manifest)
    }
}

/// Appends samples to a series group.
pub struct SeriesWriter {
    time: ArrayWriter,
    arrays: Vec<ArrayWriter>,
}

impl SeriesWriter {
    /// Append one sample: `values` in the order the signals were declared.
    pub fn append(&mut self, t: f64, values: &[f64]) -> Result<()> {
        if values.len() != self.arrays.len() {
            return Err(IoError::FrameSize {
                got: values.len(),
                expected: self.arrays.len(),
            });
        }
        self.time.append(&[t])?;
        for (a, &v) in self.arrays.iter_mut().zip(values) {
            a.append(&[v])?;
        }
        Ok(())
    }

    /// Make everything appended so far readable.
    pub fn flush(&mut self) -> Result<()> {
        self.time.flush()?;
        self.arrays.iter_mut().try_for_each(ArrayWriter::flush)
    }

    pub fn finish(self) -> Result<()> {
        self.time.finish()?;
        self.arrays
            .into_iter()
            .try_for_each(|a| a.finish().map(|_| ()))
    }
}

/// Appends frames to a 1D field group.
pub struct Field1dWriter {
    time: ArrayWriter,
    arrays: Vec<ArrayWriter>,
}

impl Field1dWriter {
    /// Append one frame: one slice of `n_cells` values per variable, in declaration order.
    pub fn append(&mut self, t: f64, frames: &[&[f64]]) -> Result<()> {
        if frames.len() != self.arrays.len() {
            return Err(IoError::FrameSize {
                got: frames.len(),
                expected: self.arrays.len(),
            });
        }
        self.time.append(&[t])?;
        for (a, f) in self.arrays.iter_mut().zip(frames) {
            a.append(f)?;
        }
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        self.time.flush()?;
        self.arrays.iter_mut().try_for_each(ArrayWriter::flush)
    }

    pub fn finish(self) -> Result<()> {
        self.time.finish()?;
        self.arrays
            .into_iter()
            .try_for_each(|a| a.finish().map(|_| ()))
    }
}

/// Reads a run directory.
pub struct ResultReader {
    root: PathBuf,
    pub manifest: Manifest,
}

impl ResultReader {
    pub fn open(root: &Path) -> Result<Self> {
        let path = root.join("manifest.json");
        let text = std::fs::read(&path).map_err(io_err(&path))?;
        let manifest: Manifest = serde_json::from_slice(&text).map_err(|source| IoError::Json {
            path: path.clone(),
            source,
        })?;
        if manifest.schema != RESULT_SCHEMA {
            return Err(IoError::Format {
                path,
                msg: format!(
                    "schema '{}' is not supported (expected {RESULT_SCHEMA})",
                    manifest.schema
                ),
            });
        }
        Ok(Self {
            root: root.to_path_buf(),
            manifest,
        })
    }

    /// Open an array by its manifest path (`series/main/time`).
    pub fn array(&self, rel: &str) -> Result<ArrayReader> {
        ArrayReader::open(
            &rel.split('/')
                .fold(self.root.clone(), |p, part| p.join(part)),
        )
    }

    /// `(time, values)` of one signal.
    pub fn series(&self, group: &str, signal: &str) -> Result<(Vec<f64>, Vec<f64>)> {
        let g = self
            .manifest
            .series
            .get(group)
            .ok_or_else(|| IoError::NotFound {
                kind: "series group",
                name: group.into(),
            })?;
        let s = g
            .signals
            .iter()
            .find(|s| s.name == signal)
            .ok_or_else(|| IoError::NotFound {
                kind: "signal",
                name: signal.into(),
            })?;
        Ok((
            self.array(&g.time)?.read_all()?,
            self.array(&s.path)?.read_all()?,
        ))
    }

    /// One frame of a field variable.
    pub fn field1d_frame(&self, domain: &str, var: &str, frame: usize) -> Result<Vec<f64>> {
        let g = self
            .manifest
            .fields1d
            .get(domain)
            .ok_or_else(|| IoError::NotFound {
                kind: "field group",
                name: domain.into(),
            })?;
        let v = g
            .vars
            .iter()
            .find(|v| v.name == var)
            .ok_or_else(|| IoError::NotFound {
                kind: "field variable",
                name: var.into(),
            })?;
        self.array(&v.path)?.read_frames(frame, 1)
    }

    pub fn events(&self) -> Result<Vec<Event>> {
        let path = self.root.join(&self.manifest.events);
        let text = std::fs::read(&path).map_err(io_err(&path))?;
        serde_json::from_slice(&text).map_err(|source| IoError::Json { path, source })
    }
}
