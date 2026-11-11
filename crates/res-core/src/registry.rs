//! Component registry: the types allowed in `engine.json`, their ports and
//! parameters (spec 01 §2).
//!
//! The registry is data: validation walks it, and `res schema` serializes it
//! so the app can build palettes and parameter forms without knowing any
//! physics. Parameter lists grow as later phases implement each component;
//! parameters not listed here are accepted and passed through untouched.

use serde::Serialize;

use crate::graph::Component;

/// Port kinds and what they exchange (spec 01 §2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum PortKind {
    /// p, ṁ, H, composition
    Fluid,
    /// τ, ω
    Shaft,
    /// q, T (possibly fields along an axial coordinate)
    Thermal,
    /// scalar with a sample time
    Signal,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct PortSpec {
    pub name: &'static str,
    pub kind: PortKind,
    pub doc: &'static str,
}

/// A family of ports whose count comes from a parameter (`p1..pn`, `s1..sn`).
#[derive(Clone, Copy, Debug, Serialize)]
pub struct DynamicPorts {
    pub prefix: &'static str,
    pub count_param: &'static str,
    pub default_count: usize,
    pub kind: PortKind,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
#[serde(rename_all = "lowercase", tag = "type", content = "values")]
pub enum ParamType {
    Number,
    Integer,
    Text,
    Bool,
    Enum(&'static [&'static str]),
    /// `"<component>.<port>"`
    PortRef,
    /// Key of `engine.fluids` or a fluid name
    Fluid,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ParamSpec {
    pub name: &'static str,
    pub ty: ParamType,
    /// SI unit, empty for dimensionless.
    pub unit: &'static str,
    pub required: bool,
    /// Numeric lower bound, if any.
    pub min: Option<f64>,
    /// Whether `min` itself is excluded (geometry must be strictly positive).
    pub exclusive_min: bool,
    pub doc: &'static str,
}

/// How fluid identity propagates through a component, for the "no mixing
/// outside Chamber / Junction-with-mixing" rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum FluidTopology {
    /// No fluid ports.
    None,
    /// All fluid ports carry the same fluid (pipes, valves, pumps, junctions…).
    PassThrough,
    /// `out` delivers `params.fluid`; `press_in` and `vent` belong to the ullage.
    Tank,
    /// `ox_in` and `fuel_in` are consumed; `out` delivers combustion products.
    Chamber,
    /// Each port is a sink that accepts anything (ambient, caps).
    Sink,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct ComponentSpec {
    #[serde(rename = "type")]
    pub type_name: &'static str,
    pub doc: &'static str,
    /// Where the L1 model is specified.
    pub spec: &'static str,
    pub ports: &'static [PortSpec],
    pub dynamic_ports: Option<DynamicPorts>,
    pub params: &'static [ParamSpec],
    pub fluid_topology: FluidTopology,
}

const fn fluid(name: &'static str, doc: &'static str) -> PortSpec {
    PortSpec {
        name,
        kind: PortKind::Fluid,
        doc,
    }
}
const fn shaft(name: &'static str, doc: &'static str) -> PortSpec {
    PortSpec {
        name,
        kind: PortKind::Shaft,
        doc,
    }
}
const fn thermal(name: &'static str, doc: &'static str) -> PortSpec {
    PortSpec {
        name,
        kind: PortKind::Thermal,
        doc,
    }
}
const fn signal(name: &'static str, doc: &'static str) -> PortSpec {
    PortSpec {
        name,
        kind: PortKind::Signal,
        doc,
    }
}

/// Strictly positive number (geometry).
const fn pos(
    name: &'static str,
    unit: &'static str,
    required: bool,
    doc: &'static str,
) -> ParamSpec {
    ParamSpec {
        name,
        ty: ParamType::Number,
        unit,
        required,
        min: Some(0.0),
        exclusive_min: true,
        doc,
    }
}
/// Non-negative number.
const fn nonneg(name: &'static str, unit: &'static str, doc: &'static str) -> ParamSpec {
    ParamSpec {
        name,
        ty: ParamType::Number,
        unit,
        required: false,
        min: Some(0.0),
        exclusive_min: false,
        doc,
    }
}
const fn count(name: &'static str, min: f64, doc: &'static str) -> ParamSpec {
    ParamSpec {
        name,
        ty: ParamType::Integer,
        unit: "",
        required: false,
        min: Some(min),
        exclusive_min: false,
        doc,
    }
}
const fn choice(
    name: &'static str,
    values: &'static [&'static str],
    doc: &'static str,
) -> ParamSpec {
    ParamSpec {
        name,
        ty: ParamType::Enum(values),
        unit: "",
        required: false,
        min: None,
        exclusive_min: false,
        doc,
    }
}
const fn other(name: &'static str, ty: ParamType, required: bool, doc: &'static str) -> ParamSpec {
    ParamSpec {
        name,
        ty,
        unit: "",
        required,
        min: None,
        exclusive_min: false,
        doc,
    }
}

const AB: &[PortSpec] = &[
    fluid("a", "inlet (flow positive a→b)"),
    fluid("b", "outlet"),
];

const VALVE_PORTS: &[PortSpec] = &[
    fluid("a", "inlet (flow positive a→b)"),
    fluid("b", "outlet"),
    signal("cmd", "stroke command 0..1 from the controller"),
    signal("position", "actual stroke 0..1"),
];

const VALVE_CHARACTERISTICS: &[&str] = &[
    "linear",
    "equal_percentage",
    "quick_opening",
    "ball",
    "butterfly",
    "poppet",
];
const VALVE_ACTUATORS: &[&str] = &["pneumatic", "servo", "ideal"];

const VALVE_PARAMS: &[ParamSpec] = &[
    pos(
        "cv_max",
        "Cv",
        false,
        "US flow coefficient fully open (CdA = 1.698e-5·Cv m²)",
    ),
    pos(
        "cda_max",
        "m^2",
        false,
        "effective area fully open; alternative to cv_max",
    ),
    choice(
        "characteristic",
        VALVE_CHARACTERISTICS,
        "flow characteristic χ(x), spec 02 §6.1",
    ),
    choice("actuator", VALVE_ACTUATORS, "actuator model, spec 02 §6.2"),
    nonneg("cda_leak", "m^2", "leakage effective area when closed"),
    nonneg("x_init", "", "initial stroke 0..1 (default 0, closed)"),
    pos(
        "rangeability",
        "",
        false,
        "equal-percentage rangeability R (default 50)",
    ),
    choice(
        "law",
        RESTRICTION_LAWS,
        "restriction law, spec 02 §4 (default auto: from the upstream phase)",
    ),
    pos(
        "cc",
        "",
        false,
        "contraction coefficient for the cavitation limit (default 0.62)",
    ),
    pos(
        "inertance",
        "1/m",
        false,
        "(L/A)_eff of the branch (default 2 d/A from C_dA_max)",
    ),
];

const RESTRICTION_LAWS: &[&str] = &["auto", "liquid", "gas", "hem", "dyer"];

const TURBO_PORTS: &[PortSpec] = &[
    fluid("a", "inlet"),
    fluid("b", "outlet"),
    shaft("shaft", "mechanical connection to a Shaft"),
];

/// All component types (spec 01 §2). Every type has an L1 implementation.
pub static COMPONENTS: &[ComponentSpec] = &[
    ComponentSpec {
        type_name: "Tank",
        doc: "Propellant tank with liquid and ullage gas",
        spec: "02 §5",
        ports: &[
            fluid("out", "liquid outlet (stagnation inlet for the feed line)"),
            fluid("press_in", "pressurant inlet to the ullage"),
            fluid("vent", "ullage vent"),
            signal("p_ullage", "ullage pressure"),
            signal("level", "liquid level"),
        ],
        dynamic_ports: None,
        params: &[
            other(
                "fluid",
                ParamType::Fluid,
                false,
                "stored liquid: a key of engine.fluids or a fluid name",
            ),
            pos("volume", "m^3", false, "total tank volume"),
            pos("p_ullage", "Pa", false, "initial ullage pressure"),
            pos("T_liquid", "K", false, "initial liquid temperature"),
            nonneg("fill_fraction", "", "initial liquid volume fraction (0: gas-only tank, its outlet delivers ullage gas)"),
            other("pressurant", ParamType::Fluid, false, "ullage gas (default: engine.fluids.pressurant)"),
            pos("T_ullage", "K", false, "initial ullage temperature (default T_liquid, or 293.15 K for a gas tank)"),
            pos("diameter", "m", false, "inner diameter for the liquid head (default: cylinder with L = 2D)"),
        ],
        fluid_topology: FluidTopology::Tank,
    },
    ComponentSpec {
        type_name: "Pipe",
        doc: "1D finite-volume line",
        spec: "02 §1–§3",
        ports: &[
            fluid("a", "end a (flow positive a→b)"),
            fluid("b", "end b"),
            thermal("wall", "wall temperature / heat flux along the pipe"),
        ],
        dynamic_ports: None,
        params: &[
            pos("length", "m", true, "pipe length"),
            pos("diameter", "m", true, "inner (hydraulic) diameter"),
            nonneg("roughness", "m", "absolute wall roughness"),
            count(
                "n_cells",
                1.0,
                "number of finite-volume cells (automatic if omitted)",
            ),
            other(
                "inclination",
                ParamType::Number,
                false,
                "angle above horizontal in the a→b direction, rad",
            ),
            pos("diameter_b", "m", false, "inner diameter at end b (linear taper; default: diameter)"),
            other("friction", ParamType::Bool, false, "wall friction, Churchill (default true)"),
            pos("wall_temperature", "K", false, "wall temperature for convective heat transfer (default: adiabatic)"),
            pos("cutoff_mach", "", false, "AUSM+-up cut-off Mach number for implicit runs (default 0.01)"),
            nonneg("limiter_epsilon", "", "relative smoothing of the van Albada limiter (default 1e-7, ERRATA E-021)"),
            pos("p_init", "Pa", false, "initial pressure (default: from the connected tank)"),
            pos("T_init", "K", false, "initial temperature (default: from the connected tank)"),
            other("u_init", ParamType::Number, false, "initial velocity, m/s (default 0)"),
            other("fluid", ParamType::Fluid, false, "fluid, when no tank feeds this line"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Junction",
        doc: "0D volume joining n fluid ports (manifold)",
        spec: "02 §4",
        ports: &[],
        dynamic_ports: Some(DynamicPorts {
            prefix: "p",
            count_param: "n_ports",
            default_count: 3,
            kind: PortKind::Fluid,
        }),
        params: &[
            count("n_ports", 2.0, "number of fluid ports p1..pn"),
            pos("volume", "m^3", false, "manifold volume"),
            other(
                "mixing",
                ParamType::Bool,
                false,
                "allow different fluids to meet here",
            ),
            pos("p_init", "Pa", false, "initial pressure (default: from the connected tank)"),
            pos("T_init", "K", false, "initial temperature (default: from the connected tank)"),
            other("fluid", ParamType::Fluid, false, "fluid, when no tank feeds this junction"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Orifice",
        doc: "Fixed restriction (branch element)",
        spec: "02 §4",
        ports: AB,
        dynamic_ports: None,
        params: &[
            pos("cda", "m^2", false, "effective area C_d·A"),
            pos("diameter", "m", false, "bore diameter"),
            pos("cd", "", false, "discharge coefficient (default 0.61 with diameter)"),
            choice("law", RESTRICTION_LAWS, "restriction law, spec 02 §4 (default auto: from the upstream phase)"),
            pos("cc", "", false, "contraction coefficient for the cavitation limit (default 0.62)"),
            pos("inertance", "1/m", false, "(L/A)_eff of the branch (default 2 d/A from C_dA)"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Injector",
        doc: "Injector element group between a manifold and a chamber inlet",
        spec: "02 §4, 05",
        ports: AB,
        dynamic_ports: None,
        params: &[
            pos("cda", "m^2", false, "total effective area C_d·A"),
            count("n_elements", 1.0, "number of elements"),
            choice("law", RESTRICTION_LAWS, "restriction law, spec 02 §4 (default auto: from the upstream phase)"),
            pos("inertance", "1/m", false, "(L/A)_eff of the branch (default 2 d/A from C_dA)"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Valve",
        doc: "Actuated valve",
        spec: "02 §6",
        ports: VALVE_PORTS,
        dynamic_ports: None,
        params: VALVE_PARAMS,
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "CheckValve",
        doc: "Check valve (flow-actuated poppet)",
        spec: "02 §6",
        ports: &[
            fluid("a", "inlet"),
            fluid("b", "outlet"),
            signal("position", "poppet lift 0..1"),
        ],
        dynamic_ports: None,
        params: &[
            pos("cda_max", "m^2", false, "effective area fully open"),
            nonneg("p_crack", "Pa", "cracking pressure difference (default 10 kPa)"),
            pos("dp_full_open", "Pa", false, "pressure difference at full lift (default 1.2 p_crack)"),
            pos("d_seat", "m", false, "seat diameter (default from cda_max)"),
            pos("lift_max", "m", false, "full lift (default d_seat/4)"),
            pos("mass", "kg", false, "poppet mass (default 0.05)"),
            nonneg("damping_ratio", "", "poppet damping ratio (default 0.7)"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "ReliefValve",
        doc: "Relief valve (opens above set pressure)",
        spec: "02 §6",
        ports: &[
            fluid("a", "inlet"),
            fluid("b", "outlet"),
            signal("position", "poppet lift 0..1"),
        ],
        dynamic_ports: None,
        params: &[
            pos("cda_max", "m^2", false, "effective area fully open"),
            pos("p_set", "Pa", false, "upstream pressure at cracking, discharging to ambient"),
            pos("dp_full_open", "Pa", false, "pressure difference at full lift (default 1.2 × cracking)"),
            pos("d_seat", "m", false, "seat diameter (default from cda_max)"),
            pos("lift_max", "m", false, "full lift (default d_seat/4)"),
            pos("mass", "kg", false, "poppet mass (default 0.05)"),
            nonneg("damping_ratio", "", "poppet damping ratio (default 0.7)"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Pump",
        doc: "Turbopump pump stage (meanline map)",
        spec: "06 §1",
        ports: TURBO_PORTS,
        dynamic_ports: None,
        params: &[],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Turbine",
        doc: "Turbine stage (meanline map)",
        spec: "06 §2",
        ports: TURBO_PORTS,
        dynamic_ports: None,
        params: &[],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Shaft",
        doc: "Rotor: all connected components share its speed",
        spec: "06 §3",
        ports: &[signal("speed", "shaft speed, rad/s")],
        dynamic_ports: Some(DynamicPorts {
            prefix: "s",
            count_param: "n_ports",
            default_count: 2,
            kind: PortKind::Shaft,
        }),
        params: &[
            count("n_ports", 1.0, "number of shaft ports s1..sn"),
            pos("inertia", "kg m^2", false, "polar moment of inertia"),
        ],
        fluid_topology: FluidTopology::None,
    },
    ComponentSpec {
        type_name: "Chamber",
        doc: "Combustion chamber: main chamber, gas generator or preburner",
        spec: "03",
        ports: &[
            fluid("ox_in", "oxidizer inlet"),
            fluid("fuel_in", "fuel inlet"),
            fluid("out", "combustion products"),
            thermal("wall", "hot-gas wall"),
            signal("igniter", "igniter command"),
        ],
        dynamic_ports: None,
        params: &[
            choice(
                "role",
                &["main", "gas_generator", "preburner"],
                "what this chamber is used for",
            ),
            pos("volume", "m^3", false, "chamber volume"),
            pos("length", "m", false, "chamber length"),
            pos("diameter", "m", false, "chamber diameter"),
        ],
        fluid_topology: FluidTopology::Chamber,
    },
    ComponentSpec {
        type_name: "Nozzle",
        doc: "Nozzle with ambient-pressure effects",
        spec: "03",
        ports: &[
            fluid("in", "from the chamber"),
            fluid("ambient", "exit plane, connect to Ambient"),
            thermal("wall", "hot-gas wall"),
        ],
        dynamic_ports: None,
        params: &[
            pos("throat_diameter", "m", false, "throat diameter"),
            pos("area_ratio", "", false, "exit/throat area ratio ε"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "CoolingJacket",
        doc: "Regenerative cooling channels",
        spec: "04",
        ports: &[
            fluid("a", "coolant inlet"),
            fluid("b", "coolant outlet"),
            thermal("wall", "to the chamber / nozzle wall"),
        ],
        dynamic_ports: None,
        params: &[
            count("n_channels", 1.0, "number of channels"),
            pos("length", "m", false, "cooled length"),
        ],
        fluid_topology: FluidTopology::PassThrough,
    },
    ComponentSpec {
        type_name: "Sensor",
        doc: "Measurement of a port variable",
        spec: "07 §1",
        ports: &[signal("out", "measured value")],
        dynamic_ports: None,
        params: &[
            other(
                "tap",
                ParamType::PortRef,
                true,
                "port being measured, '<component>.<port>'",
            ),
            choice(
                "quantity",
                &["p", "T", "mdot", "speed", "position", "level"],
                "measured quantity",
            ),
            other(
                "preset",
                ParamType::Text,
                false,
                "sensor preset from data/sensors/",
            ),
        ],
        fluid_topology: FluidTopology::None,
    },
    ComponentSpec {
        type_name: "Ambient",
        doc: "Ambient pressure boundary",
        spec: "01 §4",
        ports: &[fluid("a", "boundary port")],
        dynamic_ports: None,
        params: &[
            pos("T_backflow", "K", false, "temperature of fluid entering from ambient (default: the network's initial temperature)"),
            other("fluid", ParamType::Fluid, false, "fluid, when no tank feeds this boundary"),
        ],
        fluid_topology: FluidTopology::Sink,
    },
    ComponentSpec {
        type_name: "Cap",
        doc: "Closed end (wall boundary) for an unused fluid port",
        spec: "02 §4",
        ports: &[fluid("a", "capped port")],
        dynamic_ports: None,
        params: &[],
        fluid_topology: FluidTopology::Sink,
    },
];

/// Look up a component type.
pub fn spec_of(type_name: &str) -> Option<&'static ComponentSpec> {
    COMPONENTS.iter().find(|s| s.type_name == type_name)
}

/// A concrete port of a component instance.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Port {
    pub name: String,
    pub kind: PortKind,
}

impl ComponentSpec {
    /// Ports of an instance, expanding parameter-counted port families.
    pub fn ports_of(&self, component: &Component) -> Vec<Port> {
        let mut out: Vec<Port> = self
            .ports
            .iter()
            .map(|p| Port {
                name: p.name.to_string(),
                kind: p.kind,
            })
            .collect();
        if let Some(d) = self.dynamic_ports {
            let n = component
                .params
                .get(d.count_param)
                .and_then(serde_json::Value::as_u64)
                .map_or(d.default_count, |v| v as usize);
            out.extend((1..=n).map(|k| Port {
                name: format!("{}{k}", d.prefix),
                kind: d.kind,
            }));
        }
        out
    }
}

/// The registry as JSON for the app (`res schema`).
pub fn registry_json() -> serde_json::Value {
    serde_json::json!({ "schema": "res.registry/1", "components": COMPONENTS })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn type_names_are_unique_and_cover_the_spec_table() {
        let mut names: Vec<_> = COMPONENTS.iter().map(|c| c.type_name).collect();
        let n = names.len();
        names.sort_unstable();
        names.dedup();
        assert_eq!(n, names.len());
        for required in [
            "Tank",
            "Pipe",
            "Junction",
            "Orifice",
            "Injector",
            "Valve",
            "CheckValve",
            "ReliefValve",
            "Pump",
            "Turbine",
            "Shaft",
            "Chamber",
            "Nozzle",
            "CoolingJacket",
            "Sensor",
            "Ambient",
        ] {
            assert!(
                spec_of(required).is_some(),
                "missing component type {required}"
            );
        }
    }

    #[test]
    fn registry_serializes() {
        let v = registry_json();
        let comps = v["components"].as_array().unwrap();
        assert_eq!(comps.len(), COMPONENTS.len());
        assert_eq!(comps[1]["type"], "Pipe");
        assert_eq!(comps[1]["ports"][0]["kind"], "fluid");
    }
}
