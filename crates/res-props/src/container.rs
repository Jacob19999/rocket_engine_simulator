//! Reader for the table container written by `tools/gen_fluid_tables.py`:
//!
//! ```text
//! bytes 0..8      magic "RESFT001"
//! bytes 8..16     u64 LE header length H
//! bytes 16..16+H  UTF-8 JSON header; header.arrays = [{name, dtype:"f64", shape, offset, nbytes}]
//! zero padding to a multiple of 8
//! data block      little-endian f64 arrays, offsets relative to the block
//! ```

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use serde_json::Value;
use sha2::{Digest, Sha256};

use crate::error::{PropsError, Result};

pub const MAGIC: &[u8; 8] = b"RESFT001";

struct Entry {
    shape: Vec<usize>,
    offset: usize,
    nbytes: usize,
}

/// A parsed container file.
pub struct Container {
    pub path: PathBuf,
    pub header: Value,
    /// SHA-256 of the whole file, lowercase hex.
    pub sha256: String,
    data: Vec<u8>,
    data_start: usize,
    index: HashMap<String, Entry>,
}

impl Container {
    pub fn read(path: &Path) -> Result<Self> {
        let bytes = std::fs::read(path).map_err(|source| PropsError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        let bad = |msg: &str| PropsError::Format {
            path: path.to_path_buf(),
            msg: msg.to_string(),
        };
        if bytes.len() < 16 || &bytes[..8] != MAGIC {
            return Err(bad("bad magic (expected RESFT001)"));
        }
        let hlen = u64::from_le_bytes(bytes[8..16].try_into().expect("8 bytes")) as usize;
        let hend = 16usize
            .checked_add(hlen)
            .filter(|&e| e <= bytes.len())
            .ok_or_else(|| bad("truncated header"))?;
        let header: Value = serde_json::from_slice(&bytes[16..hend])
            .map_err(|e| bad(&format!("header is not JSON: {e}")))?;
        let data_start = hend.div_ceil(8) * 8;
        let mut index = HashMap::new();
        for a in header
            .get("arrays")
            .and_then(Value::as_array)
            .ok_or_else(|| bad("header has no 'arrays'"))?
        {
            let name = a
                .get("name")
                .and_then(Value::as_str)
                .ok_or_else(|| bad("array without name"))?;
            if a.get("dtype").and_then(Value::as_str) != Some("f64") {
                return Err(bad(&format!("array '{name}': only dtype f64 is supported")));
            }
            let shape: Vec<usize> = a
                .get("shape")
                .and_then(Value::as_array)
                .map(|s| {
                    s.iter()
                        .filter_map(Value::as_u64)
                        .map(|v| v as usize)
                        .collect()
                })
                .ok_or_else(|| bad("array without shape"))?;
            let offset = a
                .get("offset")
                .and_then(Value::as_u64)
                .ok_or_else(|| bad("array without offset"))? as usize;
            let nbytes = a
                .get("nbytes")
                .and_then(Value::as_u64)
                .ok_or_else(|| bad("array without nbytes"))? as usize;
            if shape.iter().product::<usize>() * 8 != nbytes
                || data_start + offset + nbytes > bytes.len()
            {
                return Err(bad(&format!("array '{name}' does not fit the file")));
            }
            index.insert(
                name.to_string(),
                Entry {
                    shape,
                    offset,
                    nbytes,
                },
            );
        }
        let sha256 = Sha256::digest(&bytes)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        Ok(Self {
            path: path.to_path_buf(),
            header,
            sha256,
            data: bytes,
            data_start,
            index,
        })
    }

    pub fn shape(&self, name: &str) -> Option<&[usize]> {
        self.index.get(name).map(|e| e.shape.as_slice())
    }

    /// Copy an array out as `f64`.
    pub fn array(&self, name: &str) -> Result<Vec<f64>> {
        let e = self
            .index
            .get(name)
            .ok_or_else(|| PropsError::MissingArray(name.to_string()))?;
        let start = self.data_start + e.offset;
        Ok(self.data[start..start + e.nbytes]
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes(c.try_into().expect("8 bytes")))
            .collect())
    }

    /// A header number, or a format error naming the key.
    pub fn num(&self, key: &str) -> Result<f64> {
        self.header
            .get(key)
            .and_then(Value::as_f64)
            .ok_or_else(|| PropsError::Format {
                path: self.path.clone(),
                msg: format!("header has no number '{key}'"),
            })
    }
}
