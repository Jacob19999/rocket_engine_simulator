//! Chunked, zstd-compressed arrays with a JSON sidecar.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::{io_err, write_atomic, IoError, Result, ZSTD_LEVEL};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Dtype {
    /// Fields (spec 08 §2).
    F32,
    /// Time series and coordinates.
    F64,
}

/// `<base>.<ext>` by appending: array names contain dots (`pipe.a.p`), so
/// `Path::with_extension` would cut them.
fn with_ext(base: &Path, ext: &str) -> PathBuf {
    let mut s = base.as_os_str().to_os_string();
    s.push(".");
    s.push(ext);
    PathBuf::from(s)
}

impl Dtype {
    pub fn size(self) -> usize {
        match self {
            Dtype::F32 => 4,
            Dtype::F64 => 8,
        }
    }
}

/// One compressed chunk in the `.bin` file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ChunkEntry {
    /// Byte offset of the zstd frame.
    pub offset: u64,
    /// Compressed size in bytes.
    pub size: u64,
    /// Number of time frames in the chunk.
    pub frames: usize,
}

/// The JSON sidecar of an array.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ArrayMeta {
    pub dtype: Dtype,
    /// `[n_frames, …frame shape]`.
    pub shape: Vec<usize>,
    /// Time frames per chunk.
    pub chunk: usize,
    pub units: String,
    /// Smallest and largest finite value (null if there is none).
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub codec: String,
    pub chunks: Vec<ChunkEntry>,
}

impl ArrayMeta {
    pub fn n_frames(&self) -> usize {
        self.shape[0]
    }
    /// Values per time frame.
    pub fn frame_len(&self) -> usize {
        self.shape[1..].iter().product()
    }
}

/// Appends frames to an array; chunks are compressed and flushed as they fill.
pub struct ArrayWriter {
    base: PathBuf,
    file: File,
    meta: ArrayMeta,
    frame_len: usize,
    /// Raw little-endian bytes of the frames not yet flushed.
    pending: Vec<u8>,
    pending_frames: usize,
    offset: u64,
}

impl ArrayWriter {
    /// Create `<base>.bin` and `<base>.json`. `frame_shape` is the shape of one
    /// time frame (empty for a scalar series).
    pub fn create(
        base: &Path,
        dtype: Dtype,
        frame_shape: &[usize],
        chunk_frames: usize,
        units: &str,
    ) -> Result<Self> {
        if let Some(dir) = base.parent() {
            std::fs::create_dir_all(dir).map_err(io_err(dir))?;
        }
        let bin = with_ext(base, "bin");
        let file = File::create(&bin).map_err(io_err(&bin))?;
        let mut shape = vec![0];
        shape.extend_from_slice(frame_shape);
        let meta = ArrayMeta {
            dtype,
            shape,
            chunk: chunk_frames.max(1),
            units: units.to_string(),
            min: None,
            max: None,
            codec: "zstd".into(),
            chunks: Vec::new(),
        };
        let writer = Self {
            base: base.to_path_buf(),
            file,
            frame_len: frame_shape.iter().product(),
            meta,
            pending: Vec::new(),
            pending_frames: 0,
            offset: 0,
        };
        writer.write_sidecar()?;
        Ok(writer)
    }

    pub fn meta(&self) -> &ArrayMeta {
        &self.meta
    }

    /// Append one time frame (`frame_len` values).
    pub fn append(&mut self, frame: &[f64]) -> Result<()> {
        if frame.len() != self.frame_len {
            return Err(IoError::FrameSize {
                got: frame.len(),
                expected: self.frame_len,
            });
        }
        for &v in frame {
            match self.meta.dtype {
                Dtype::F32 => self.pending.extend_from_slice(&(v as f32).to_le_bytes()),
                Dtype::F64 => self.pending.extend_from_slice(&v.to_le_bytes()),
            }
            if v.is_finite() {
                self.meta.min = Some(self.meta.min.map_or(v, |m| m.min(v)));
                self.meta.max = Some(self.meta.max.map_or(v, |m| m.max(v)));
            }
        }
        self.pending_frames += 1;
        self.meta.shape[0] += 1;
        if self.pending_frames >= self.meta.chunk {
            self.flush()?;
        }
        Ok(())
    }

    /// Compress and write the pending frames as one chunk and update the
    /// sidecar, so the frames written so far are readable (live monitoring).
    pub fn flush(&mut self) -> Result<()> {
        if self.pending_frames == 0 {
            return Ok(());
        }
        let bin = with_ext(&self.base, "bin");
        let compressed = zstd::bulk::compress(&self.pending, ZSTD_LEVEL).map_err(io_err(&bin))?;
        self.file.write_all(&compressed).map_err(io_err(&bin))?;
        self.file.flush().map_err(io_err(&bin))?;
        self.meta.chunks.push(ChunkEntry {
            offset: self.offset,
            size: compressed.len() as u64,
            frames: self.pending_frames,
        });
        self.offset += compressed.len() as u64;
        self.pending.clear();
        self.pending_frames = 0;
        self.write_sidecar()
    }

    fn write_sidecar(&self) -> Result<()> {
        let path = with_ext(&self.base, "json");
        let text = serde_json::to_vec_pretty(&self.meta).expect("array metadata is serializable");
        write_atomic(&path, &text)
    }

    /// Flush the last partial chunk and finalize the sidecar.
    pub fn finish(mut self) -> Result<ArrayMeta> {
        self.flush()?;
        Ok(self.meta)
    }
}

/// Reads an array written by [`ArrayWriter`].
pub struct ArrayReader {
    base: PathBuf,
    pub meta: ArrayMeta,
}

impl ArrayReader {
    pub fn open(base: &Path) -> Result<Self> {
        let path = with_ext(base, "json");
        let text = std::fs::read(&path).map_err(io_err(&path))?;
        let meta: ArrayMeta = serde_json::from_slice(&text).map_err(|source| IoError::Json {
            path: path.clone(),
            source,
        })?;
        if meta.shape.is_empty()
            || meta.codec != "zstd"
            || meta.chunks.iter().map(|c| c.frames).sum::<usize>() != meta.shape[0]
        {
            return Err(IoError::Format {
                path,
                msg: "inconsistent array sidecar".into(),
            });
        }
        Ok(Self {
            base: base.to_path_buf(),
            meta,
        })
    }

    fn decode(&self, raw: &[u8], out: &mut Vec<f64>) {
        match self.meta.dtype {
            Dtype::F32 => out.extend(
                raw.chunks_exact(4)
                    .map(|b| f32::from_le_bytes(b.try_into().expect("4 bytes")) as f64),
            ),
            Dtype::F64 => out.extend(
                raw.chunks_exact(8)
                    .map(|b| f64::from_le_bytes(b.try_into().expect("8 bytes"))),
            ),
        }
    }

    /// Frames `[start, start + count)` as a flat `f64` vector (frame-major).
    /// Only the chunks that overlap the range are read and decompressed.
    pub fn read_frames(&self, start: usize, count: usize) -> Result<Vec<f64>> {
        let bin = with_ext(&self.base, "bin");
        let n = self.meta.n_frames();
        if start + count > n {
            return Err(IoError::Format {
                path: bin,
                msg: format!("frames {start}..{} requested, array has {n}", start + count),
            });
        }
        let frame_len = self.meta.frame_len();
        let frame_bytes = frame_len * self.meta.dtype.size();
        let mut out = Vec::with_capacity(count * frame_len);
        if count == 0 {
            return Ok(out);
        }
        let mut file = File::open(&bin).map_err(io_err(&bin))?;
        let mut first = 0; // index of the chunk's first frame
        for c in &self.meta.chunks {
            let (lo, hi) = (start.max(first), (start + count).min(first + c.frames));
            if lo < hi {
                let mut buf = vec![0u8; c.size as usize];
                file.seek(SeekFrom::Start(c.offset)).map_err(io_err(&bin))?;
                file.read_exact(&mut buf).map_err(io_err(&bin))?;
                let raw =
                    zstd::bulk::decompress(&buf, c.frames * frame_bytes).map_err(io_err(&bin))?;
                if raw.len() != c.frames * frame_bytes {
                    return Err(IoError::Format {
                        path: bin,
                        msg: "chunk has the wrong decompressed size".into(),
                    });
                }
                self.decode(
                    &raw[(lo - first) * frame_bytes..(hi - first) * frame_bytes],
                    &mut out,
                );
            }
            first += c.frames;
        }
        Ok(out)
    }

    pub fn read_all(&self) -> Result<Vec<f64>> {
        self.read_frames(0, self.meta.n_frames())
    }
}
