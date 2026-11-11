//! The engine graph, `engine.json` (spec 01 §2).
//!
//! `engine.json` is the single source of truth for an engine: components,
//! ports, connections and parameters. The types here round-trip losslessly:
//! unknown keys at every level are kept in `extra` maps, parameter objects are
//! kept as raw JSON, and key order is preserved.

use std::fmt;
use std::path::Path;

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::error::{Error, Result};

/// Schema identifier written to and required in every `engine.json`.
pub const ENGINE_SCHEMA: &str = "res.engine/1";

/// A complete engine description.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Engine {
    pub schema: String,
    pub name: String,
    /// Role → fluid name, e.g. `"ox": "O2"`.
    #[serde(default)]
    pub fluids: Map<String, Value>,
    #[serde(default)]
    pub environment: Environment,
    #[serde(default)]
    pub components: Vec<Component>,
    #[serde(default)]
    pub connections: Vec<Connection>,
    /// Path of the controller definition, relative to the engine file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub controller: Option<String>,
    /// Keys not interpreted by the solvers (e.g. `layout2d`, `layout3d`, `notes`).
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

/// Ambient conditions and vehicle acceleration.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Environment {
    /// Geopotential altitude in metres: a constant or a time series (ascent profile).
    #[serde(default)]
    pub altitude_m: Altitude,
    /// If not null, overrides the altitude-derived ambient pressure.
    #[serde(default, rename = "p_ambient_Pa")]
    pub p_ambient_pa: Option<f64>,
    /// Body acceleration (vehicle acceleration + gravity), m/s².
    #[serde(default = "default_accel")]
    pub accel_m_s2: f64,
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

fn default_accel() -> f64 {
    crate::units::G0
}

impl Default for Environment {
    fn default() -> Self {
        Self {
            altitude_m: Altitude::default(),
            p_ambient_pa: None,
            accel_m_s2: default_accel(),
            extra: Map::new(),
        }
    }
}

/// Altitude as a constant or as a piecewise-linear time series.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Altitude {
    Constant(f64),
    Profile {
        /// Time, s (strictly increasing).
        t: Vec<f64>,
        /// Geopotential altitude, m.
        h: Vec<f64>,
    },
}

impl Default for Altitude {
    fn default() -> Self {
        Altitude::Constant(0.0)
    }
}

impl Altitude {
    /// Altitude at time `t` (held constant outside the profile).
    pub fn at(&self, time: f64) -> f64 {
        match self {
            Altitude::Constant(h) => *h,
            Altitude::Profile { t, h } => {
                if t.is_empty() {
                    return 0.0;
                }
                if time <= t[0] {
                    return h[0];
                }
                for k in 1..t.len() {
                    if time <= t[k] {
                        let w = (time - t[k - 1]) / (t[k] - t[k - 1]);
                        return h[k - 1] + w * (h[k] - h[k - 1]);
                    }
                }
                h[h.len() - 1]
            }
        }
    }
}

impl Environment {
    /// Ambient pressure at time `t`: the override if set, else the standard atmosphere.
    pub fn ambient_pressure(&self, time: f64) -> f64 {
        match self.p_ambient_pa {
            Some(p) => p,
            None => crate::atmosphere::standard_atmosphere(self.altitude_m.at(time)).p,
        }
    }
}

/// Fidelity level of a component (PLAN §2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
pub enum Level {
    #[default]
    L1,
    L2,
    L3,
}

/// One component instance.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Component {
    pub id: String,
    /// Component type name; see [`crate::registry`].
    #[serde(rename = "type")]
    pub kind: String,
    #[serde(default)]
    pub level: Level,
    #[serde(default)]
    pub params: Map<String, Value>,
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

impl Component {
    /// Numeric parameter, if present and a number.
    pub fn param_f64(&self, name: &str) -> Option<f64> {
        self.params.get(name).and_then(Value::as_f64)
    }

    /// String parameter, if present and a string.
    pub fn param_str(&self, name: &str) -> Option<&str> {
        self.params.get(name).and_then(Value::as_str)
    }
}

/// A connection between two ports, written `"<component>.<port>"`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Connection {
    pub a: String,
    pub b: String,
    #[serde(flatten)]
    pub extra: Map<String, Value>,
}

/// A parsed `"<component>.<port>"` reference.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct PortRef {
    pub component: String,
    pub port: String,
}

impl PortRef {
    pub fn parse(s: &str) -> Result<Self> {
        match s.split_once('.') {
            Some((c, p)) if !c.is_empty() && !p.is_empty() && !p.contains('.') => Ok(Self {
                component: c.to_string(),
                port: p.to_string(),
            }),
            _ => Err(Error::PortRef(s.to_string())),
        }
    }
}

impl fmt::Display for PortRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}.{}", self.component, self.port)
    }
}

impl Engine {
    /// Parse an engine from JSON text (no validation beyond the schema shape).
    pub fn from_json(text: &str) -> std::result::Result<Self, serde_json::Error> {
        serde_json::from_str(text)
    }

    /// Serialize with stable formatting (2-space indent, trailing newline).
    pub fn to_json(&self) -> String {
        let mut s =
            serde_json::to_string_pretty(self).expect("engine graph is always serializable");
        s.push('\n');
        s
    }

    /// Read and parse `engine.json`.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path).map_err(|source| Error::Io {
            path: path.to_path_buf(),
            source,
        })?;
        Self::from_json(&text).map_err(|source| Error::Json {
            path: path.to_path_buf(),
            source,
        })
    }

    /// Read, parse and validate; fails on the first validation error.
    pub fn load_validated(path: &Path) -> Result<Self> {
        let engine = Self::load(path)?;
        let report = crate::validate::validate_with_controller(&engine, path.parent());
        report.into_result()?;
        Ok(engine)
    }

    pub fn save(&self, path: &Path) -> Result<()> {
        std::fs::write(path, self.to_json()).map_err(|source| Error::Io {
            path: path.to_path_buf(),
            source,
        })
    }

    pub fn component(&self, id: &str) -> Option<&Component> {
        self.components.iter().find(|c| c.id == id)
    }
}

/// Compare two JSON documents treating `1` and `1.0` as the same number.
/// Used to state the lossless round-trip property against the original file.
pub fn json_semantic_eq(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => x == y || x.as_f64() == y.as_f64(),
        (Value::Array(x), Value::Array(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| json_semantic_eq(p, q))
        }
        (Value::Object(x), Value::Object(y)) => {
            x.len() == y.len()
                && x.iter()
                    .all(|(k, v)| y.get(k).is_some_and(|w| json_semantic_eq(v, w)))
        }
        _ => a == b,
    }
}
