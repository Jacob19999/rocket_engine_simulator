//! Build the L1 network from an `engine.json` (spec 01 §2, spec 02).
//!
//! Phase 1 components: `Pipe`, `Junction`, `Tank`, `Orifice`, `Injector`,
//! `Valve`, `CheckValve`, `ReliefValve`, `Ambient`, `Cap`, `Sensor`. The
//! others (turbomachinery, chamber, nozzle, cooling jacket) are refused with
//! the phase that adds them.
//!
//! Fluid identity follows the connectivity: tank outlets deliver the tank's
//! `fluid`, its `press_in` / `vent` ports the `pressurant` (default: the
//! `pressurant` role of `engine.fluids`). A component's `fluid` parameter
//! sets the fluid of a group without a tank. Initial conditions come from the
//! group's tank unless a component gives `p_init` / `T_init` (and `u_init`).

use std::collections::{BTreeMap, HashMap};

use res_core::graph::{Component, Engine, PortRef};
use res_core::registry::{spec_of, FluidTopology, PortKind};
use res_props::{Fluid, FluidLibrary};
use res_valve::actuator::{defaults, with_overrides, Model, Poppet};
use res_valve::restriction::{Law, RestrictionOpts, CC_SHARP_EDGED};
use res_valve::{Actuator, Characteristic, CV_TO_CDA};
use serde_json::Value;

use crate::flux::{CUTOFF_MACH_DEFAULT, LIMITER_EPSILON_DEFAULT};
use crate::net::{
    Branch, BranchKind, End, Link, Network, NodeKind, NodePort, Pipe, PipeSpec, Side, Tank,
};
use crate::{NetError, Result};

/// Highest frequency of interest for automatic meshing, Hz (spec 02 §2.3).
pub const F_MAX_DEFAULT: f64 = 500.0;
/// Discharge coefficient assumed when an orifice is given by its diameter only.
pub const CD_ORIFICE_DEFAULT: f64 = 0.61;
/// Jet angle for flow forces, degrees (spec 02 §6.2a; Merritt 1967).
pub const JET_ANGLE_DEG: f64 = 69.0;

/// Where a port value is read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PortLoc {
    PipeEnd {
        pipe: usize,
        end: End,
    },
    BranchSide {
        branch: usize,
        side: Side,
    },
    NodeLink {
        node: usize,
        link: usize,
    },
    /// A capped or unconnected port (always zero flow).
    Closed,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Signal {
    PortP(PortLoc),
    PortMdot(PortLoc),
    PortT(PortLoc),
    Stroke { branch: usize },
    Command { actuator: usize },
    TankUllageP { node: usize },
    TankLevel { node: usize },
    TankLiquidMass { node: usize },
    TankGasT { node: usize },
}

#[derive(Clone, Debug)]
pub struct Probe {
    pub name: String,
    pub units: &'static str,
    pub signal: Signal,
}

/// A network built from an engine, with its actuators and output probes.
pub struct Built {
    pub net: Network,
    pub actuators: Vec<Actuator>,
    /// Actuator index by valve id.
    pub actuator_of: BTreeMap<String, usize>,
    pub probes: Vec<Probe>,
    /// Fluid name → table SHA-256 (ideal gases are not listed).
    pub table_hashes: BTreeMap<String, String>,
    pub warnings: Vec<String>,
}

fn err(c: &Component, msg: impl std::fmt::Display) -> NetError {
    NetError::Build(format!("{} '{}': {msg}", c.kind, c.id))
}

fn num(c: &Component, name: &str) -> Option<f64> {
    c.param_f64(name)
}

fn req(c: &Component, name: &str) -> Result<f64> {
    num(c, name).ok_or_else(|| {
        err(
            c,
            format!("parameter '{name}' is required for the L1 model"),
        )
    })
}

/// What a component becomes in the network.
#[derive(Clone, Copy, Debug)]
enum Obj {
    Pipe(usize),
    Node(usize),
    Branch(usize),
    Cap,
    None,
}

struct Dsu(Vec<usize>);
impl Dsu {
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
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.0[hi] = lo;
        }
    }
}

/// Fluid and initial state of a connected group of fluid ports.
#[derive(Clone, Debug)]
struct Group {
    fluid: Option<String>,
    p: Option<f64>,
    t: Option<f64>,
    source: String,
}

/// The first component without an L1 model in this phase, as a message.
pub fn unsupported(engine: &Engine) -> Option<String> {
    engine.components.iter().find_map(|c| {
        let phase = match c.kind.as_str() {
            "Pump" | "Turbine" | "Shaft" => "3 (turbomachinery)",
            "Chamber" | "Nozzle" => "2 (combustion chamber and nozzle)",
            "CoolingJacket" => "5 (heat transfer)",
            _ => return None,
        };
        Some(format!(
            "{} '{}' has no L1 model before Phase {phase}",
            c.kind, c.id
        ))
    })
}

pub fn build(engine: &Engine, lib: &mut FluidLibrary) -> Result<Built> {
    if let Some(msg) = unsupported(engine) {
        return Err(NetError::Build(msg));
    }
    let resolve = |name: &str| -> String {
        engine
            .fluids
            .get(name)
            .and_then(Value::as_str)
            .unwrap_or(name)
            .to_string()
    };
    let comps = &engine.components;
    let index: HashMap<&str, usize> = comps
        .iter()
        .enumerate()
        .map(|(i, c)| (c.id.as_str(), i))
        .collect();

    for c in comps {
        if spec_of(&c.kind).is_none() {
            return Err(err(c, "unknown component type"));
        }
    }

    // ---- fluid groups over fluid ports
    let mut port_ids: HashMap<(usize, String), usize> = HashMap::new();
    for (k, c) in comps.iter().enumerate() {
        let spec = spec_of(&c.kind).expect("checked");
        for p in spec.ports_of(c) {
            if p.kind == PortKind::Fluid {
                let n = port_ids.len();
                port_ids.insert((k, p.name), n);
            }
        }
    }
    let mut dsu = Dsu((0..port_ids.len()).collect());
    let mut conns: Vec<(PortRef, PortRef, &serde_json::Map<String, Value>)> = Vec::new();
    for conn in &engine.connections {
        let (a, b) = (PortRef::parse(&conn.a)?, PortRef::parse(&conn.b)?);
        let ka = *index.get(a.component.as_str()).ok_or_else(|| {
            NetError::Build(format!("connection to unknown component '{}'", a.component))
        })?;
        let kb = *index.get(b.component.as_str()).ok_or_else(|| {
            NetError::Build(format!("connection to unknown component '{}'", b.component))
        })?;
        if let (Some(&pa), Some(&pb)) = (
            port_ids.get(&(ka, a.port.clone())),
            port_ids.get(&(kb, b.port.clone())),
        ) {
            dsu.union(pa, pb);
            conns.push((a, b, &conn.extra));
        }
    }
    for (k, c) in comps.iter().enumerate() {
        if spec_of(&c.kind).map(|s| s.fluid_topology) == Some(FluidTopology::PassThrough) {
            let ports: Vec<usize> = port_ids
                .iter()
                .filter(|((kk, _), _)| *kk == k)
                .map(|(_, &i)| i)
                .collect();
            for w in ports.windows(2) {
                dsu.union(w[0], w[1]);
            }
        }
    }
    let mut groups: BTreeMap<usize, Group> = BTreeMap::new();
    let pid = |k: usize, port: &str| port_ids.get(&(k, port.to_string())).copied();
    let mut set_group = |dsu: &mut Dsu,
                         port: usize,
                         fluid: String,
                         p: Option<f64>,
                         t: Option<f64>,
                         src: &str|
     -> Result<()> {
        let root = dsu.find(port);
        let g = groups.entry(root).or_insert(Group {
            fluid: None,
            p: None,
            t: None,
            source: src.into(),
        });
        match &g.fluid {
            Some(f) if *f != fluid => Err(NetError::Build(format!(
                "fluids '{f}' (from '{}') and '{fluid}' (from '{src}') meet in one network without a mixing element",
                g.source
            ))),
            _ => {
                g.fluid = Some(fluid);
                if g.p.is_none() {
                    g.p = p;
                    g.t = t;
                    g.source = src.into();
                }
                Ok(())
            }
        }
    };
    for (k, c) in comps.iter().enumerate() {
        if c.kind == "Tank" {
            let fill = num(c, "fill_fraction").unwrap_or(0.0);
            let p_u = req(c, "p_ullage")?;
            let liquid = c.param_str("fluid").map(resolve);
            let pressurant = c.param_str("pressurant").map(resolve).or_else(|| {
                engine
                    .fluids
                    .get("pressurant")
                    .and_then(Value::as_str)
                    .map(str::to_string)
            });
            let t_g = num(c, "T_ullage")
                .or_else(|| num(c, "T_liquid").filter(|_| fill > 0.0))
                .unwrap_or(293.15);
            let out_fluid = if fill > 0.0 {
                liquid.clone()
            } else {
                liquid.clone().or(pressurant.clone())
            };
            if let (Some(f), Some(port)) = (out_fluid, pid(k, "out")) {
                let t = if fill > 0.0 {
                    Some(req(c, "T_liquid")?)
                } else {
                    Some(t_g)
                };
                set_group(&mut dsu, port, f, Some(p_u), t, &c.id)?;
            }
            if let Some(g) = &pressurant {
                for port in ["press_in", "vent"] {
                    if let Some(pp) = pid(k, port) {
                        set_group(&mut dsu, pp, g.clone(), Some(p_u), Some(t_g), &c.id)?;
                    }
                }
            }
        }
    }
    for (k, c) in comps.iter().enumerate() {
        if c.kind == "Tank" {
            continue;
        }
        if let Some(f) = c.param_str("fluid") {
            if let Some((_, &port)) = port_ids.iter().find(|((kk, _), _)| *kk == k) {
                set_group(&mut dsu, port, resolve(f), None, None, &c.id)?;
            }
        }
    }
    let group_of = |dsu: &mut Dsu, k: usize, port: &str| -> Option<Group> {
        let i = pid(k, port)?;
        groups.get(&dsu.find(i)).cloned()
    };
    let fluid_for = |lib: &mut FluidLibrary,
                     dsu: &mut Dsu,
                     c: &Component,
                     k: usize,
                     port: &str|
     -> Result<(Fluid, Group)> {
        let g = group_of(dsu, k, port)
            .filter(|g| g.fluid.is_some())
            .ok_or_else(|| {
                err(
                    c,
                    "cannot determine its fluid: connect it to a tank or give 'fluid'",
                )
            })?;
        let f = lib.get(g.fluid.as_deref().expect("set"))?;
        Ok((f, g))
    };

    // ---- components
    let mut net = Network::new(engine.environment.accel_m_s2);
    let mut objs = vec![Obj::None; comps.len()];
    let mut actuators = Vec::new();
    let mut actuator_of = BTreeMap::new();
    let mut warnings = Vec::new();
    let p_amb0 = engine.environment.ambient_pressure(0.0);
    for (k, c) in comps.iter().enumerate() {
        let init_pt = |g: &Group| -> Result<(f64, f64)> {
            let p = num(c, "p_init")
                .or(g.p)
                .ok_or_else(|| err(c, "no initial pressure: give 'p_init' or connect a tank"))?;
            let t = num(c, "T_init")
                .or(g.t)
                .ok_or_else(|| err(c, "no initial temperature: give 'T_init' or connect a tank"))?;
            Ok((p, t))
        };
        objs[k] = match c.kind.as_str() {
            "Pipe" => {
                let (fluid, g) = fluid_for(lib, &mut dsu, c, k, "a")?;
                let (p0, t0) = init_pt(&g)?;
                let length = req(c, "length")?;
                let d = req(c, "diameter")?;
                let n_cells = match c.params.get("n_cells").and_then(Value::as_u64) {
                    Some(n) => n as usize,
                    None => {
                        let c_ref = fluid.state_pt(p0, t0)?.c;
                        let dx = (length / 10.0).min(c_ref / (20.0 * F_MAX_DEFAULT));
                        ((length / dx).ceil() as usize).max(2)
                    }
                };
                let losses = match c.params.get("minor_losses") {
                    Some(Value::Array(a)) => a
                        .iter()
                        .map(|v| {
                            let x = v.get("x").and_then(Value::as_f64);
                            let kk = v.get("K").and_then(Value::as_f64);
                            x.zip(kk).ok_or_else(|| {
                                err(c, "minor_losses entries are {\"x\": m, \"K\": -}")
                            })
                        })
                        .collect::<Result<Vec<_>>>()?,
                    Some(_) => return Err(err(c, "minor_losses must be an array")),
                    None => Vec::new(),
                };
                let spec = PipeSpec {
                    length,
                    d_a: d,
                    d_b: num(c, "diameter_b").unwrap_or(d),
                    roughness: num(c, "roughness").unwrap_or(0.0),
                    n_cells,
                    inclination: num(c, "inclination").unwrap_or(0.0),
                    cutoff_mach: num(c, "cutoff_mach").unwrap_or(CUTOFF_MACH_DEFAULT),
                    wall_temperature: num(c, "wall_temperature"),
                    minor_losses: losses,
                    friction: c
                        .params
                        .get("friction")
                        .and_then(Value::as_bool)
                        .unwrap_or(true),
                    limiter_epsilon: num(c, "limiter_epsilon").unwrap_or(LIMITER_EPSILON_DEFAULT),
                };
                let pipe = Pipe::new(&c.id, fluid, &spec)?;
                Obj::Pipe(net.add_pipe(pipe, Some((p0, t0, num(c, "u_init").unwrap_or(0.0)))))
            }
            "Junction" => {
                let (fluid, g) = fluid_for(lib, &mut dsu, c, k, "p1")?;
                let volume = req(c, "volume")?;
                let n = net.add_node(&c.id, fluid, NodeKind::Junction { volume });
                net.nodes[n].init = Some(init_pt(&g)?);
                Obj::Node(n)
            }
            "Tank" => {
                let fill = num(c, "fill_fraction").unwrap_or(0.0);
                let volume = req(c, "volume")?;
                let diameter =
                    num(c, "diameter").unwrap_or((2.0 * volume / std::f64::consts::PI).cbrt());
                let p_u = req(c, "p_ullage")?;
                let liquid = c.param_str("fluid").map(resolve);
                let pressurant = c.param_str("pressurant").map(resolve).or_else(|| {
                    engine
                        .fluids
                        .get("pressurant")
                        .and_then(Value::as_str)
                        .map(str::to_string)
                });
                let t_g = num(c, "T_ullage")
                    .or_else(|| num(c, "T_liquid").filter(|_| fill > 0.0))
                    .unwrap_or(293.15);
                let (liq, gas) = if fill > 0.0 {
                    let l = lib.get(
                        liquid
                            .as_deref()
                            .ok_or_else(|| err(c, "a filled tank needs 'fluid'"))?,
                    )?;
                    let g = lib.get(pressurant.as_deref().ok_or_else(|| {
                        err(c, "needs a 'pressurant' (or engine.fluids.pressurant)")
                    })?)?;
                    (Some(l), g)
                } else {
                    let name = liquid
                        .or(pressurant)
                        .ok_or_else(|| err(c, "needs 'fluid'"))?;
                    (None, lib.get(&name)?)
                };
                let t_l = if fill > 0.0 { req(c, "T_liquid")? } else { t_g };
                let area = std::f64::consts::FRAC_PI_4 * diameter * diameter;
                let tank = Tank::new(volume, area, liq.clone(), gas.clone(), fill, t_l, p_u, t_g)?;
                Obj::Node(net.add_node(&c.id, liq.unwrap_or(gas), NodeKind::Tank(tank)))
            }
            "Ambient" => {
                let (fluid, g) = fluid_for(lib, &mut dsu, c, k, "a")?;
                let t_back = num(c, "T_backflow").or(g.t).unwrap_or(288.15);
                Obj::Node(net.add_node(&c.id, fluid, NodeKind::Ambient { t_back }))
            }
            "Cap" => Obj::Cap,
            "Orifice" | "Injector" | "Valve" | "CheckValve" | "ReliefValve" => {
                let (fluid, _) = fluid_for(lib, &mut dsu, c, k, "a")?;
                let cd = num(c, "cd").unwrap_or(CD_ORIFICE_DEFAULT);
                let geo_area = num(c, "diameter").map(|d| std::f64::consts::FRAC_PI_4 * d * d);
                let cda_max = match c.kind.as_str() {
                    "Valve" => num(c, "cda_max")
                        .or_else(|| num(c, "cv_max").map(|cv| cv * CV_TO_CDA))
                        .ok_or_else(|| err(c, "give 'cda_max' or 'cv_max'"))?,
                    "CheckValve" | "ReliefValve" => req(c, "cda_max")?,
                    _ => num(c, "cda")
                        .or_else(|| geo_area.map(|a| cd * a))
                        .ok_or_else(|| err(c, "give 'cda' or 'diameter'"))?,
                };
                let law = match c.param_str("law") {
                    None | Some("auto") => Law::Auto,
                    Some("liquid") => Law::Liquid,
                    Some("gas") => Law::Gas,
                    Some("hem") => Law::Hem,
                    Some("dyer") => Law::Dyer,
                    Some(o) => return Err(err(c, format!("unknown restriction law '{o}'"))),
                };
                let opts = RestrictionOpts {
                    law,
                    cc: num(c, "cc").unwrap_or(CC_SHARP_EDGED),
                    area: geo_area.or(Some(cda_max / cd)),
                };
                let (kind, characteristic, actuator) = match c.kind.as_str() {
                    "Orifice" => (BranchKind::Orifice, Characteristic::Linear, None),
                    "Injector" => (BranchKind::Injector, Characteristic::Linear, None),
                    "Valve" => {
                        let table = match c.params.get("characteristic_table") {
                            Some(Value::Array(rows)) => {
                                let mut xs = Vec::new();
                                let mut chis = Vec::new();
                                for r in rows {
                                    let pair =
                                        r.as_array().filter(|a| a.len() == 2).ok_or_else(|| {
                                            err(c, "characteristic_table rows are [x, chi]")
                                        })?;
                                    xs.push(pair[0].as_f64().unwrap_or(f64::NAN));
                                    chis.push(pair[1].as_f64().unwrap_or(f64::NAN));
                                }
                                Some((xs, chis))
                            }
                            _ => None,
                        };
                        let ch = Characteristic::from_name(
                            c.param_str("characteristic").unwrap_or("linear"),
                            num(c, "rangeability"),
                            table,
                        )
                        .map_err(|e| err(c, e))?;
                        let ov = c.params.get("actuator_params");
                        let model = match c.param_str("actuator").unwrap_or("ideal") {
                            "ideal" => Model::Ideal,
                            "servo" => Model::Servo(
                                with_overrides(defaults::servo(), ov).map_err(|e| err(c, e))?,
                            ),
                            "pneumatic" => Model::Pneumatic(
                                with_overrides(defaults::pneumatic(), ov).map_err(|e| err(c, e))?,
                            ),
                            o => return Err(err(c, format!("unknown actuator '{o}'"))),
                        };
                        let x0 = num(c, "x_init").unwrap_or(0.0);
                        actuators.push(Actuator::new(model, x0, p_amb0).map_err(|e| err(c, e))?);
                        actuator_of.insert(c.id.clone(), actuators.len() - 1);
                        (BranchKind::Valve, ch, Some(actuators.len() - 1))
                    }
                    _ => {
                        // check and relief valves: spring-loaded poppet
                        let d_seat = num(c, "d_seat")
                            .unwrap_or((4.0 * cda_max / 0.7 / std::f64::consts::PI).sqrt());
                        let lift = num(c, "lift_max").unwrap_or(0.25 * d_seat);
                        let seat = std::f64::consts::FRAC_PI_4 * d_seat * d_seat;
                        let dp_crack = if c.kind == "CheckValve" {
                            num(c, "p_crack").unwrap_or(1.0e4)
                        } else {
                            req(c, "p_set")? - p_amb0
                        };
                        if !(dp_crack > 0.0) {
                            return Err(err(c, "cracking pressure difference must be positive"));
                        }
                        let dp_full = num(c, "dp_full_open").unwrap_or(1.2 * dp_crack);
                        let model = Model::Poppet(Poppet::from_pressures(
                            seat,
                            lift,
                            num(c, "mass").unwrap_or(0.05),
                            dp_crack,
                            dp_full,
                            num(c, "damping_ratio").unwrap_or(0.7),
                            JET_ANGLE_DEG,
                        ));
                        actuators.push(Actuator::new(model, 0.0, p_amb0).map_err(|e| err(c, e))?);
                        actuator_of.insert(c.id.clone(), actuators.len() - 1);
                        let kind = if c.kind == "CheckValve" {
                            BranchKind::CheckValve
                        } else {
                            BranchKind::ReliefValve
                        };
                        (
                            kind,
                            Characteristic::Poppet {
                                d_seat,
                                lift_max: lift,
                            },
                            Some(actuators.len() - 1),
                        )
                    }
                };
                let b = net.add_branch(Branch {
                    id: c.id.clone(),
                    kind,
                    fluid,
                    cda_max,
                    cda_leak: num(c, "cda_leak").unwrap_or(0.0),
                    characteristic,
                    opts,
                    inertance: num(c, "inertance")
                        .unwrap_or_else(|| Branch::default_inertance(cda_max)),
                    sides: [Link::Unset; 2],
                    off: 0,
                    actuator,
                });
                Obj::Branch(b)
            }
            "Sensor" => Obj::None,
            other => {
                return Err(err(
                    c,
                    format!("type '{other}' is not supported by the L1 builder"),
                ))
            }
        };
    }

    // ---- connections
    let end_of = |port: &str| if port == "a" { End::A } else { End::B };
    let side_of = |port: &str| if port == "a" { Side::A } else { Side::B };
    let node_port = |c: &Component, port: &str| -> NodePort {
        match (c.kind.as_str(), port) {
            ("Tank", "out") => NodePort::TankOut,
            ("Tank", _) => NodePort::TankUllage,
            _ => NodePort::Plain,
        }
    };
    let mut locs: HashMap<String, PortLoc> = HashMap::new();
    for (a, b, extra) in &conns {
        let (ka, kb) = (index[a.component.as_str()], index[b.component.as_str()]);
        let (ca, cb) = (&comps[ka], &comps[kb]);
        let loss = extra.get("K").and_then(Value::as_f64);
        match (objs[ka], objs[kb]) {
            (Obj::Cap, _) | (_, Obj::Cap) => {
                let (o, cc, port) = if matches!(objs[ka], Obj::Cap) { (objs[kb], cb, &b.port) } else { (objs[ka], ca, &a.port) };
                // a capped pipe end or branch side needs a Cap node; capped tank ports are simply closed
                match o {
                    Obj::Pipe(p) => {
                        let n = net.add_node(&format!("{}.{port}.cap", cc.id), net.pipes[p].fluid.clone(), NodeKind::Cap);
                        net.connect_pipe_node(p, end_of(port), n, NodePort::Plain);
                    }
                    Obj::Branch(br) => {
                        let n = net.add_node(&format!("{}.{port}.cap", cc.id), net.branches[br].fluid.clone(), NodeKind::Cap);
                        net.connect_branch_node(br, side_of(port), n, NodePort::Plain);
                    }
                    _ => {}
                }
            }
            (Obj::Pipe(p1), Obj::Pipe(p2)) => {
                return Err(NetError::Build(format!(
                    "pipes '{}' and '{}' are connected directly; put a Junction between them",
                    net.pipes[p1].id, net.pipes[p2].id
                )))
            }
            (Obj::Branch(_), Obj::Branch(_)) => {
                return Err(NetError::Build(format!(
                    "branch elements '{}' and '{}' are connected directly; put a Junction or a Pipe between them",
                    ca.id, cb.id
                )))
            }
            (Obj::Node(_), Obj::Node(_)) => {
                return Err(NetError::Build(format!(
                    "'{}' and '{}' are two volumes/boundaries connected directly; put a valve, orifice or pipe between them",
                    ca.id, cb.id
                )))
            }
            (Obj::Pipe(p), Obj::Node(n)) | (Obj::Node(n), Obj::Pipe(p)) => {
                let (pport, nc, nport) = if matches!(objs[ka], Obj::Pipe(_)) { (&a.port, cb, &b.port) } else { (&b.port, ca, &a.port) };
                let end = end_of(pport);
                net.connect_pipe_node(p, end, n, node_port(nc, nport));
                if let Some(kv) = loss {
                    let pipe = &mut net.pipes[p];
                    let i = pipe.end_cell(end);
                    pipe.kprime[i] += kv / pipe.dx;
                }
            }
            (Obj::Pipe(p), Obj::Branch(br)) | (Obj::Branch(br), Obj::Pipe(p)) => {
                let (pport, bport) = if matches!(objs[ka], Obj::Pipe(_)) { (&a.port, &b.port) } else { (&b.port, &a.port) };
                net.connect_branch_pipe(br, side_of(bport), p, end_of(pport));
            }
            (Obj::Branch(br), Obj::Node(n)) | (Obj::Node(n), Obj::Branch(br)) => {
                let (bport, nc, nport) = if matches!(objs[ka], Obj::Branch(_)) { (&a.port, cb, &b.port) } else { (&b.port, ca, &a.port) };
                net.connect_branch_node(br, side_of(bport), n, node_port(nc, nport));
            }
            _ => {}
        }
    }
    net.finalize()?;

    // ---- port locations for output
    for (k, c) in comps.iter().enumerate() {
        let spec = spec_of(&c.kind).expect("checked");
        for port in spec
            .ports_of(c)
            .into_iter()
            .filter(|p| p.kind == PortKind::Fluid)
        {
            let loc = match objs[k] {
                Obj::Pipe(p) => PortLoc::PipeEnd {
                    pipe: p,
                    end: end_of(&port.name),
                },
                Obj::Branch(b) => PortLoc::BranchSide {
                    branch: b,
                    side: side_of(&port.name),
                },
                Obj::Node(n) => {
                    // the link of this node that came from a connection at this port
                    let other = conns.iter().find_map(|(a, b, _)| {
                        if a.component == c.id && a.port == port.name {
                            Some(b)
                        } else if b.component == c.id && b.port == port.name {
                            Some(a)
                        } else {
                            None
                        }
                    });
                    let li = other.and_then(|o| {
                        let ko = index[o.component.as_str()];
                        let want = match objs[ko] {
                            Obj::Pipe(p) => Some(Link::PipeEnd {
                                pipe: p,
                                end: end_of(&o.port),
                            }),
                            Obj::Branch(b) => Some(Link::Branch {
                                branch: b,
                                side: side_of(&o.port),
                            }),
                            _ => None,
                        }?;
                        net.nodes[n].links.iter().position(|l| l.1 == want)
                    });
                    li.map_or(PortLoc::Closed, |link| PortLoc::NodeLink { node: n, link })
                }
                _ => PortLoc::Closed,
            };
            locs.insert(format!("{}.{}", c.id, port.name), loc);
        }
    }

    // ---- probes
    let mut probes = Vec::new();
    let mut names: Vec<&String> = locs.keys().collect();
    names.sort();
    for name in names {
        let loc = locs[name];
        probes.push(Probe {
            name: format!("{name}.p"),
            units: "Pa",
            signal: Signal::PortP(loc),
        });
        probes.push(Probe {
            name: format!("{name}.mdot"),
            units: "kg/s",
            signal: Signal::PortMdot(loc),
        });
        probes.push(Probe {
            name: format!("{name}.T"),
            units: "K",
            signal: Signal::PortT(loc),
        });
    }
    for (k, c) in comps.iter().enumerate() {
        match (c.kind.as_str(), objs[k]) {
            ("Valve" | "CheckValve" | "ReliefValve", Obj::Branch(b)) => {
                probes.push(Probe {
                    name: format!("{}.position", c.id),
                    units: "",
                    signal: Signal::Stroke { branch: b },
                });
                if c.kind == "Valve" {
                    probes.push(Probe {
                        name: format!("{}.cmd", c.id),
                        units: "",
                        signal: Signal::Command {
                            actuator: actuator_of[&c.id],
                        },
                    });
                }
            }
            ("Tank", Obj::Node(n)) => {
                probes.push(Probe {
                    name: format!("{}.p_ullage", c.id),
                    units: "Pa",
                    signal: Signal::TankUllageP { node: n },
                });
                probes.push(Probe {
                    name: format!("{}.level", c.id),
                    units: "m",
                    signal: Signal::TankLevel { node: n },
                });
                probes.push(Probe {
                    name: format!("{}.m_liquid", c.id),
                    units: "kg",
                    signal: Signal::TankLiquidMass { node: n },
                });
                probes.push(Probe {
                    name: format!("{}.T_ullage", c.id),
                    units: "K",
                    signal: Signal::TankGasT { node: n },
                });
            }
            ("Sensor", _) => {
                let tap = c.param_str("tap").ok_or_else(|| err(c, "needs 'tap'"))?;
                let q = c.param_str("quantity").unwrap_or("p");
                let tap_ref = PortRef::parse(tap)?;
                let target = index.get(tap_ref.component.as_str()).map(|&i| objs[i]);
                let (signal, units) = match q {
                    "p" | "T" | "mdot" => {
                        let loc = *locs
                            .get(tap)
                            .ok_or_else(|| err(c, format!("tap '{tap}' is not a fluid port")))?;
                        match q {
                            "p" => (Signal::PortP(loc), "Pa"),
                            "T" => (Signal::PortT(loc), "K"),
                            _ => (Signal::PortMdot(loc), "kg/s"),
                        }
                    }
                    "position" => match target {
                        Some(Obj::Branch(b)) => (Signal::Stroke { branch: b }, ""),
                        _ => return Err(err(c, "'position' needs a valve tap")),
                    },
                    "level" => match target {
                        Some(Obj::Node(n)) if matches!(net.nodes[n].kind, NodeKind::Tank(_)) => {
                            (Signal::TankLevel { node: n }, "m")
                        }
                        _ => return Err(err(c, "'level' needs a tank tap")),
                    },
                    other => {
                        warnings.push(format!("sensor '{}': quantity '{other}' is not available at L1 yet; not recorded", c.id));
                        continue;
                    }
                };
                probes.push(Probe {
                    name: c.id.clone(),
                    units,
                    signal,
                });
            }
            _ => {}
        }
    }

    let mut table_hashes = BTreeMap::new();
    for p in &net.pipes {
        if let Some(h) = p.fluid.sha256() {
            table_hashes.insert(p.fluid.name().to_string(), h.to_string());
        }
    }
    for n in &net.nodes {
        if let Some(h) = n.fluid.sha256() {
            table_hashes.insert(n.fluid.name().to_string(), h.to_string());
        }
        if let NodeKind::Tank(t) = &n.kind {
            if let Some(h) = t.gas.sha256() {
                table_hashes.insert(t.gas.name().to_string(), h.to_string());
            }
        }
    }
    Ok(Built {
        net,
        actuators,
        actuator_of,
        probes,
        table_hashes,
        warnings,
    })
}
