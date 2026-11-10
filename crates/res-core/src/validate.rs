//! Load-time validation of an engine graph (spec 01 §2):
//!
//! * every fluid and shaft port is connected exactly once (unused fluid ports
//!   go to an `Ambient` or a `Cap`); thermal ports at most once,
//! * connections join ports of the same kind,
//! * no fluid mixing outside `Chamber` and `Junction` with `mixing: true`,
//! * geometry is positive,
//! * every connected shaft group contains exactly one `Shaft`,
//! * sensor taps and controller signals resolve.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

use serde::Serialize;
use serde_json::Value;

use crate::controller::{scan_controller_yaml, ControllerRefs};
use crate::error::Error;
use crate::graph::{Altitude, Engine, PortRef, ENGINE_SCHEMA};
use crate::registry::{spec_of, ComponentSpec, FluidTopology, ParamType, PortKind};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    Error,
    Warning,
}

/// One validation finding.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Issue {
    pub severity: Severity,
    /// Stable machine-readable code, e.g. `port.unconnected`.
    pub code: &'static str,
    pub message: String,
    /// Component the issue is about, if any.
    pub component: Option<String>,
}

/// The outcome of validating an engine graph.
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Report {
    pub issues: Vec<Issue>,
}

impl Report {
    fn push(
        &mut self,
        severity: Severity,
        code: &'static str,
        component: Option<&str>,
        message: String,
    ) {
        self.issues.push(Issue {
            severity,
            code,
            message,
            component: component.map(str::to_string),
        });
    }
    fn error(&mut self, code: &'static str, component: Option<&str>, message: String) {
        self.push(Severity::Error, code, component, message);
    }
    fn warn(&mut self, code: &'static str, component: Option<&str>, message: String) {
        self.push(Severity::Warning, code, component, message);
    }

    pub fn errors(&self) -> impl Iterator<Item = &Issue> {
        self.issues.iter().filter(|i| i.severity == Severity::Error)
    }
    pub fn warnings(&self) -> impl Iterator<Item = &Issue> {
        self.issues
            .iter()
            .filter(|i| i.severity == Severity::Warning)
    }
    pub fn is_ok(&self) -> bool {
        self.errors().next().is_none()
    }
    pub fn has(&self, code: &str) -> bool {
        self.issues.iter().any(|i| i.code == code)
    }
    pub fn into_result(self) -> Result<Self, Error> {
        let n_errors = self.errors().count();
        let first = self.errors().next().map(|i| i.message.clone());
        match first {
            Some(first) => Err(Error::Invalid { n_errors, first }),
            None => Ok(self),
        }
    }
}

/// Disjoint-set forest over port indices.
struct Dsu(Vec<usize>);

impl Dsu {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }
    fn find(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }
    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            // attach the larger index to the smaller: deterministic representatives
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.0[hi] = lo;
        }
    }
}

struct PortEntry {
    component: usize,
    name: String,
    kind: PortKind,
    n_connections: usize,
}

/// Validate the graph itself (no file access).
pub fn validate(engine: &Engine) -> Report {
    let mut report = Report::default();
    let r = &mut report;

    if engine.schema != ENGINE_SCHEMA {
        r.error(
            "schema.unsupported",
            None,
            format!("schema is '{}', expected '{ENGINE_SCHEMA}'", engine.schema),
        );
    }
    if engine.name.trim().is_empty() {
        r.error("engine.name", None, "engine name is empty".into());
    }
    for (role, v) in &engine.fluids {
        if !v.is_string() {
            r.error(
                "fluids.type",
                None,
                format!("fluids.{role} must be a fluid name string"),
            );
        }
    }
    check_environment(engine, r);
    if engine.components.is_empty() {
        r.warn("engine.empty", None, "engine has no components".into());
    }

    // ---- components
    let mut by_id: HashMap<&str, usize> = HashMap::new();
    let mut specs: Vec<Option<&'static ComponentSpec>> =
        Vec::with_capacity(engine.components.len());
    for (k, c) in engine.components.iter().enumerate() {
        if c.id.is_empty() || c.id.contains('.') || c.id.chars().any(char::is_whitespace) {
            r.error(
                "component.id",
                Some(&c.id),
                format!(
                    "component id '{}' must be non-empty without '.' or whitespace",
                    c.id
                ),
            );
        }
        if by_id.insert(c.id.as_str(), k).is_some() {
            r.error(
                "component.duplicate_id",
                Some(&c.id),
                format!("duplicate component id '{}'", c.id),
            );
        }
        let spec = spec_of(&c.kind);
        if spec.is_none() {
            r.error(
                "component.unknown_type",
                Some(&c.id),
                format!("component '{}' has unknown type '{}'", c.id, c.kind),
            );
        }
        specs.push(spec);
        if let Some(spec) = spec {
            check_params(engine, k, spec, r);
        }
    }

    // ---- ports
    let mut ports: Vec<PortEntry> = Vec::new();
    let mut port_index: HashMap<(usize, String), usize> = HashMap::new();
    for (k, c) in engine.components.iter().enumerate() {
        if by_id.get(c.id.as_str()) != Some(&k) {
            continue; // duplicate id: only the last instance is addressable
        }
        if let Some(spec) = specs[k] {
            for p in spec.ports_of(c) {
                port_index.insert((k, p.name.clone()), ports.len());
                ports.push(PortEntry {
                    component: k,
                    name: p.name,
                    kind: p.kind,
                    n_connections: 0,
                });
            }
        }
    }
    let resolve = |text: &str, r: &mut Report, what: &str| -> Option<usize> {
        let pr = match PortRef::parse(text) {
            Ok(pr) => pr,
            Err(e) => {
                r.error("port.syntax", None, format!("{what}: {e}"));
                return None;
            }
        };
        let Some(&k) = by_id.get(pr.component.as_str()) else {
            r.error(
                "port.unknown_component",
                None,
                format!(
                    "{what}: '{text}' refers to unknown component '{}'",
                    pr.component
                ),
            );
            return None;
        };
        specs[k]?; // unknown type already reported
        let found = port_index.get(&(k, pr.port.clone())).copied();
        if found.is_none() {
            r.error(
                "port.unknown_port",
                Some(&pr.component),
                format!(
                    "{what}: component '{}' ({}) has no port '{}'",
                    pr.component, engine.components[k].kind, pr.port
                ),
            );
        }
        found
    };

    // ---- connections
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for (n, conn) in engine.connections.iter().enumerate() {
        let what = format!("connection {n} ({} — {})", conn.a, conn.b);
        let (a, b) = (resolve(&conn.a, r, &what), resolve(&conn.b, r, &what));
        let (Some(a), Some(b)) = (a, b) else { continue };
        if a == b {
            r.error(
                "connection.self",
                None,
                format!("{what}: a port cannot be connected to itself"),
            );
            continue;
        }
        if ports[a].kind != ports[b].kind {
            r.error(
                "connection.kind_mismatch",
                None,
                format!(
                    "{what}: cannot connect a {:?} port to a {:?} port",
                    ports[a].kind, ports[b].kind
                ),
            );
            continue;
        }
        ports[a].n_connections += 1;
        ports[b].n_connections += 1;
        edges.push((a, b));
    }
    for p in &ports {
        let c = &engine.components[p.component];
        let full = format!("{}.{}", c.id, p.name);
        match (p.kind, p.n_connections) {
            (PortKind::Fluid, 0) => r.error("port.unconnected", Some(&c.id), format!("fluid port '{full}' is not connected (use an Ambient or a Cap for an unused port)")),
            (PortKind::Shaft, 0) => r.error("port.unconnected", Some(&c.id), format!("shaft port '{full}' is not connected")),
            (PortKind::Fluid | PortKind::Shaft | PortKind::Thermal, n) if n > 1 => {
                r.error("port.multiple", Some(&c.id), format!("port '{full}' is connected {n} times; exactly one connection is allowed"))
            }
            _ => {}
        }
    }

    check_fluid_mixing(engine, &specs, &ports, &port_index, &edges, r);
    check_shaft_groups(engine, &ports, &edges, r);

    // ---- sensor taps
    for (k, c) in engine.components.iter().enumerate() {
        if specs[k].is_some_and(|s| s.type_name == "Sensor") {
            if let Some(tap) = c.param_str("tap") {
                resolve(tap, r, &format!("sensor '{}' tap", c.id));
            }
        }
    }
    report
}

fn check_environment(engine: &Engine, r: &mut Report) {
    let env = &engine.environment;
    if !env.accel_m_s2.is_finite() {
        r.error(
            "environment.accel",
            None,
            "environment.accel_m_s2 must be finite".into(),
        );
    }
    if let Some(p) = env.p_ambient_pa {
        if !(p.is_finite() && p >= 0.0) {
            r.error(
                "environment.p_ambient",
                None,
                format!("environment.p_ambient_Pa = {p} must be ≥ 0"),
            );
        }
    }
    match &env.altitude_m {
        Altitude::Constant(h) if !h.is_finite() => r.error(
            "environment.altitude",
            None,
            "environment.altitude_m must be finite".into(),
        ),
        Altitude::Profile { t, h } => {
            if t.len() != h.len() || t.is_empty() {
                r.error(
                    "environment.altitude",
                    None,
                    "altitude profile needs equally long, non-empty t and h arrays".into(),
                );
            } else if t.windows(2).any(|w| w[1] <= w[0])
                || t.iter().chain(h).any(|v| !v.is_finite())
            {
                r.error(
                    "environment.altitude",
                    None,
                    "altitude profile times must be finite and strictly increasing".into(),
                );
            }
        }
        Altitude::Constant(_) => {}
    }
}

fn check_params(engine: &Engine, k: usize, spec: &ComponentSpec, r: &mut Report) {
    let c = &engine.components[k];
    for p in spec.params {
        let Some(v) = c.params.get(p.name) else {
            if p.required {
                r.error(
                    "param.missing",
                    Some(&c.id),
                    format!(
                        "component '{}' ({}) is missing required parameter '{}'",
                        c.id, c.kind, p.name
                    ),
                );
            }
            continue;
        };
        let bad_type = |r: &mut Report, expected: &str| {
            r.error(
                "param.type",
                Some(&c.id),
                format!(
                    "parameter '{}.{}' must be {expected}, got {v}",
                    c.id, p.name
                ),
            );
        };
        match p.ty {
            ParamType::Number | ParamType::Integer => {
                let Some(x) = v.as_f64().filter(|x| x.is_finite()) else {
                    bad_type(r, "a number");
                    continue;
                };
                if p.ty == ParamType::Integer && !(v.is_u64() || v.is_i64()) {
                    bad_type(r, "an integer");
                    continue;
                }
                if let Some(min) = p.min {
                    if x < min || (p.exclusive_min && x <= min) {
                        let op = if p.exclusive_min { ">" } else { "≥" };
                        r.error(
                            "param.range",
                            Some(&c.id),
                            format!("parameter '{}.{}' = {x} must be {op} {min}", c.id, p.name),
                        );
                    }
                }
            }
            ParamType::Text | ParamType::PortRef => {
                if !v.is_string() {
                    bad_type(r, "a string");
                }
            }
            ParamType::Bool => {
                if !v.is_boolean() {
                    bad_type(r, "true or false");
                }
            }
            ParamType::Enum(values) => match v.as_str() {
                Some(s) if values.contains(&s) => {}
                _ => r.error(
                    "param.enum",
                    Some(&c.id),
                    format!(
                        "parameter '{}.{}' = {v} must be one of {values:?}",
                        c.id, p.name
                    ),
                ),
            },
            ParamType::Fluid => {
                if !v.is_string() {
                    bad_type(r, "a fluid role or name");
                }
            }
        }
    }
}

/// Fluid carried by a tank outlet: `params.fluid` resolved through `engine.fluids`.
fn tank_fluid(engine: &Engine, k: usize) -> Option<String> {
    let c = &engine.components[k];
    let f = c.param_str("fluid")?;
    Some(
        engine
            .fluids
            .get(f)
            .and_then(Value::as_str)
            .unwrap_or(f)
            .to_string(),
    )
}

fn check_fluid_mixing(
    engine: &Engine,
    specs: &[Option<&'static ComponentSpec>],
    ports: &[PortEntry],
    port_index: &HashMap<(usize, String), usize>,
    edges: &[(usize, usize)],
    r: &mut Report,
) {
    let mut dsu = Dsu::new(ports.len());
    for &(a, b) in edges {
        if ports[a].kind == PortKind::Fluid {
            dsu.union(a, b);
        }
    }
    // internal links of pass-through components
    let mut first_fluid_port: HashMap<usize, usize> = HashMap::new();
    for (i, p) in ports.iter().enumerate() {
        if p.kind == PortKind::Fluid
            && specs[p.component].is_some_and(|s| s.fluid_topology == FluidTopology::PassThrough)
        {
            match first_fluid_port.get(&p.component) {
                Some(&j) => dsu.union(i, j),
                None => {
                    first_fluid_port.insert(p.component, i);
                }
            }
        }
    }
    // sources
    let mut labels: BTreeMap<usize, BTreeSet<String>> = BTreeMap::new();
    let mut mixing_allowed: BTreeSet<usize> = BTreeSet::new();
    let mut members: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
    for (k, c) in engine.components.iter().enumerate() {
        let Some(spec) = specs[k] else { continue };
        let source = match spec.fluid_topology {
            FluidTopology::Tank => match tank_fluid(engine, k) {
                Some(f) => Some(("out", f)),
                None => {
                    r.warn("tank.fluid_unset", Some(&c.id), format!("tank '{}' has no 'fluid' parameter; mixing cannot be checked for its outlet", c.id));
                    None
                }
            },
            FluidTopology::Chamber => Some(("out", format!("products of {}", c.id))),
            _ => None,
        };
        if let Some((port, label)) = source {
            if let Some(&i) = port_index.get(&(k, port.to_string())) {
                let root = dsu.find(i);
                labels.entry(root).or_default().insert(label);
            }
        }
    }
    for (i, p) in ports.iter().enumerate() {
        if p.kind != PortKind::Fluid {
            continue;
        }
        let root = dsu.find(i);
        let c = &engine.components[p.component];
        members.entry(root).or_default().insert(c.id.as_str());
        if c.kind == "Junction" && c.params.get("mixing").and_then(Value::as_bool) == Some(true) {
            mixing_allowed.insert(root);
        }
    }
    for (root, set) in &labels {
        if set.len() > 1 && !mixing_allowed.contains(root) {
            let fluids: Vec<&str> = set.iter().map(String::as_str).collect();
            let comps: Vec<&str> = members[root].iter().copied().collect();
            r.error(
                "fluid.mixing",
                None,
                format!(
                    "different fluids meet outside a Chamber or a Junction with mixing: [{}] in the network through [{}]",
                    fluids.join(", "),
                    comps.join(", ")
                ),
            );
        }
    }
}

fn check_shaft_groups(
    engine: &Engine,
    ports: &[PortEntry],
    edges: &[(usize, usize)],
    r: &mut Report,
) {
    let mut dsu = Dsu::new(ports.len());
    for &(a, b) in edges {
        if ports[a].kind == PortKind::Shaft {
            dsu.union(a, b);
        }
    }
    let mut first: HashMap<usize, usize> = HashMap::new();
    for (i, p) in ports.iter().enumerate() {
        if p.kind == PortKind::Shaft && engine.components[p.component].kind == "Shaft" {
            match first.get(&p.component) {
                Some(&j) => dsu.union(i, j),
                None => {
                    first.insert(p.component, i);
                }
            }
        }
    }
    let mut shafts: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
    let mut members: BTreeMap<usize, BTreeSet<&str>> = BTreeMap::new();
    for (i, p) in ports.iter().enumerate() {
        if p.kind != PortKind::Shaft {
            continue;
        }
        let root = dsu.find(i);
        let c = &engine.components[p.component];
        members.entry(root).or_default().insert(c.id.as_str());
        if c.kind == "Shaft" {
            shafts.entry(root).or_default().insert(c.id.as_str());
        }
    }
    for (root, comps) in &members {
        let n = shafts.get(root).map_or(0, BTreeSet::len);
        if n != 1 {
            let list: Vec<&str> = comps.iter().copied().collect();
            r.error(
                "shaft.group",
                None,
                format!(
                    "shaft group [{}] contains {n} Shaft components; exactly one is required",
                    list.join(", ")
                ),
            );
        }
    }
}

/// Whether `name` is something a controller may read: a `Sensor` id or a
/// signal port `"<component>.<port>"`.
pub fn is_readable_signal(engine: &Engine, name: &str) -> bool {
    if engine.component(name).is_some_and(|c| c.kind == "Sensor") {
        return true;
    }
    is_signal_port(engine, name)
}

/// Whether `name` is a signal port `"<component>.<port>"`.
pub fn is_signal_port(engine: &Engine, name: &str) -> bool {
    let Ok(pr) = PortRef::parse(name) else {
        return false;
    };
    let Some(c) = engine.component(&pr.component) else {
        return false;
    };
    spec_of(&c.kind).is_some_and(|s| {
        s.ports_of(c)
            .iter()
            .any(|p| p.name == pr.port && p.kind == PortKind::Signal)
    })
}

/// Check the signal references of a controller against the graph.
pub fn check_controller_refs(engine: &Engine, refs: &ControllerRefs, report: &mut Report) {
    for target in &refs.actuator_targets {
        if !is_signal_port(engine, target) {
            report.error(
                "controller.unknown_actuator",
                None,
                format!(
                    "controller writes '{target}', which is not a signal port of any component"
                ),
            );
        }
    }
    for name in &refs.sensor_signals {
        if !refs.declared.contains(name) && !is_readable_signal(engine, name) {
            report.error(
                "controller.unknown_signal",
                None,
                format!("controller reads '{name}', which is neither a Sensor, a signal port, nor a declared reference"),
            );
        }
    }
}

/// Validate the graph and, if it names a controller file, the controller's
/// signal references. `base_dir` is the directory of `engine.json`.
pub fn validate_with_controller(engine: &Engine, base_dir: Option<&Path>) -> Report {
    let mut report = validate(engine);
    let Some(rel) = &engine.controller else {
        return report;
    };
    let path = base_dir.unwrap_or(Path::new(".")).join(rel);
    match std::fs::read_to_string(&path) {
        Err(e) => report.error(
            "controller.file",
            None,
            format!("controller file '{}' cannot be read: {e}", path.display()),
        ),
        Ok(text) => match scan_controller_yaml(&text) {
            Err(e) => report.error(
                "controller.yaml",
                None,
                format!(
                    "controller file '{}' is not valid YAML: {e}",
                    path.display()
                ),
            ),
            Ok(refs) => check_controller_refs(engine, &refs, &mut report),
        },
    }
    report
}
