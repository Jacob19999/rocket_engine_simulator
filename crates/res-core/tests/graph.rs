//! Engine graph: lossless round trip (Phase 0 acceptance) and validation rules (spec 01 §2).

use std::path::{Path, PathBuf};

use res_core::graph::{json_semantic_eq, Altitude, Engine};
use res_core::validate::{validate, validate_with_controller, Report};
use serde_json::{json, Value};

const SPEC_EXAMPLE: &str = include_str!("fixtures/spec_example.json");

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn engine_files() -> Vec<PathBuf> {
    let mut out = vec![];
    let dir = repo().join("cases/engines");
    for entry in std::fs::read_dir(&dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display())) {
        let p = entry.unwrap().path().join("engine.json");
        if p.exists() {
            out.push(p);
        }
    }
    assert!(!out.is_empty(), "no engines under cases/engines");
    out
}

/// parse → serialize → parse is the identity, the serialized text is a fixed
/// point, and the output is the same JSON document as the input.
fn assert_lossless(text: &str) {
    let original: Value = serde_json::from_str(text).unwrap();
    let engine = Engine::from_json(text).unwrap();
    let out = engine.to_json();
    let again = Engine::from_json(&out).unwrap();
    assert_eq!(engine, again, "typed round trip changed the graph");
    assert_eq!(out, again.to_json(), "serialization is not a fixed point");
    let reparsed: Value = serde_json::from_str(&out).unwrap();
    assert!(
        json_semantic_eq(&original, &reparsed),
        "round trip changed the JSON document:\n{out}"
    );
}

#[test]
fn round_trip_spec_example() {
    assert_lossless(SPEC_EXAMPLE);
}

#[test]
fn round_trip_shipped_engines() {
    for path in engine_files() {
        assert_lossless(&std::fs::read_to_string(&path).unwrap());
    }
}

#[test]
fn round_trip_keeps_unknown_keys_numbers_and_order() {
    let text = r#"{
      "schema": "res.engine/1", "name": "x",
      "future_top_level": { "b": [1, 2.5, -3e-7, 1e300, 0.1], "a": null, "big": 9007199254740993 },
      "fluids": { "ox": "O2" },
      "environment": { "altitude_m": { "t": [0, 10.5], "h": [0, 1200] }, "p_ambient_Pa": 101325, "accel_m_s2": 9.80665, "wind": "none" },
      "components": [ { "id": "p", "type": "Pipe", "level": "L2", "params": { "length": 2, "diameter": 0.15, "nested": { "k": [true, "s"] } }, "ui": { "color": "red" } } ],
      "connections": [ { "a": "p.a", "b": "p.b", "label": "loop" } ]
    }"#;
    assert_lossless(text);
    let e = Engine::from_json(text).unwrap();
    assert!(matches!(e.environment.altitude_m, Altitude::Profile { .. }));
    assert_eq!(e.environment.altitude_m.at(5.25), 600.0);
    // key order inside raw parameter objects is preserved
    let keys: Vec<&String> = e.components[0].params.keys().collect();
    assert_eq!(keys, ["length", "diameter", "nested"]);
    // integers beyond 2^53 survive untouched in pass-through data
    assert_eq!(
        e.extra["future_top_level"]["big"],
        json!(9007199254740993u64)
    );
}

#[test]
fn shipped_engines_validate() {
    for path in engine_files() {
        let engine = Engine::load(&path).unwrap();
        let report = validate_with_controller(&engine, path.parent());
        assert!(report.is_ok(), "{}: {:#?}", path.display(), report.issues);
        assert!(Engine::load_validated(&path).is_ok());
    }
}

fn example() -> Value {
    serde_json::from_str(SPEC_EXAMPLE).unwrap()
}

fn check(v: &Value) -> Report {
    validate(&serde_json::from_value::<Engine>(v.clone()).unwrap())
}

fn add_component(v: &mut Value, c: Value) {
    v["components"].as_array_mut().unwrap().push(c);
}

fn connect(v: &mut Value, a: &str, b: &str) {
    v["connections"]
        .as_array_mut()
        .unwrap()
        .push(json!({ "a": a, "b": b }));
}

#[test]
fn spec_example_is_valid() {
    let r = check(&example());
    assert!(r.is_ok(), "{:#?}", r.issues);
    assert!(
        r.has("tank.fluid_unset"),
        "a tank without a fluid should produce a warning"
    );
}

#[test]
fn rejects_wrong_schema() {
    let mut v = example();
    v["schema"] = json!("res.engine/99");
    assert!(check(&v).has("schema.unsupported"));
}

#[test]
fn rejects_duplicate_and_unknown_components() {
    let mut v = example();
    add_component(
        &mut v,
        json!({ "id": "mov", "type": "Valve", "params": {} }),
    );
    assert!(check(&v).has("component.duplicate_id"));
    let mut v = example();
    add_component(
        &mut v,
        json!({ "id": "warp", "type": "WarpCore", "params": {} }),
    );
    assert!(check(&v).has("component.unknown_type"));
}

#[test]
fn rejects_bad_port_references() {
    let mut v = example();
    connect(&mut v, "nope.a", "mov.b");
    assert!(check(&v).has("port.unknown_component"));
    let mut v = example();
    connect(&mut v, "mov.zzz", "amb.a");
    assert!(check(&v).has("port.unknown_port"));
    let mut v = example();
    connect(&mut v, "mov", "amb.a");
    assert!(check(&v).has("port.syntax"));
}

#[test]
fn every_fluid_port_connected_exactly_once() {
    // remove the cap on the vent
    let mut v = example();
    v["connections"].as_array_mut().unwrap().pop();
    let r = check(&v);
    assert!(r.has("port.unconnected"), "{:#?}", r.issues);
    // connect a port twice
    let mut v = example();
    add_component(
        &mut v,
        json!({ "id": "amb2", "type": "Ambient", "params": {} }),
    );
    connect(&mut v, "mov.b", "amb2.a");
    assert!(check(&v).has("port.multiple"));
}

#[test]
fn rejects_kind_mismatch() {
    let mut v = example();
    add_component(
        &mut v,
        json!({ "id": "shaft", "type": "Shaft", "params": { "n_ports": 1 } }),
    );
    add_component(&mut v, json!({ "id": "cap3", "type": "Cap", "params": {} }));
    connect(&mut v, "shaft.s1", "cap3.a");
    assert!(check(&v).has("connection.kind_mismatch"));
}

#[test]
fn rejects_non_positive_geometry_and_bad_params() {
    for (key, value, code) in [
        ("length", json!(0.0), "param.range"),
        ("diameter", json!(-0.1), "param.range"),
        ("n_cells", json!(0), "param.range"),
        ("n_cells", json!(2.5), "param.type"),
        ("length", json!("long"), "param.type"),
    ] {
        let mut v = example();
        v["components"][1]["params"][key] = value;
        assert!(check(&v).has(code), "{key} should fail with {code}");
    }
    let mut v = example();
    v["components"][1]["params"]
        .as_object_mut()
        .unwrap()
        .remove("length");
    assert!(check(&v).has("param.missing"));
    let mut v = example();
    v["components"][2]["params"]["characteristic"] = json!("spherical");
    assert!(check(&v).has("param.enum"));
}

/// Two tanks with different fluids feeding one junction.
fn two_tank_engine(mixing: bool) -> Value {
    json!({
        "schema": "res.engine/1", "name": "mix",
        "fluids": { "ox": "O2", "fuel": "CH4" },
        "components": [
            { "id": "t1", "type": "Tank", "params": { "fluid": "ox" } },
            { "id": "t2", "type": "Tank", "params": { "fluid": "fuel" } },
            { "id": "j", "type": "Junction", "params": { "n_ports": 3, "mixing": mixing } },
            { "id": "amb", "type": "Ambient", "params": {} },
            { "id": "c1", "type": "Cap" }, { "id": "c2", "type": "Cap" }, { "id": "c3", "type": "Cap" }, { "id": "c4", "type": "Cap" }
        ],
        "connections": [
            { "a": "t1.out", "b": "j.p1" }, { "a": "t2.out", "b": "j.p2" }, { "a": "j.p3", "b": "amb.a" },
            { "a": "t1.press_in", "b": "c1.a" }, { "a": "t1.vent", "b": "c2.a" },
            { "a": "t2.press_in", "b": "c3.a" }, { "a": "t2.vent", "b": "c4.a" }
        ]
    })
}

#[test]
fn fluid_mixing_only_in_mixing_junctions_and_chambers() {
    let r = check(&two_tank_engine(false));
    assert!(r.has("fluid.mixing"), "{:#?}", r.issues);
    let r = check(&two_tank_engine(true));
    assert!(r.is_ok(), "{:#?}", r.issues);

    // a chamber is where ox and fuel are allowed to meet
    let v = json!({
        "schema": "res.engine/1", "name": "chamber",
        "fluids": { "ox": "O2", "fuel": "CH4" },
        "components": [
            { "id": "t1", "type": "Tank", "params": { "fluid": "ox" } },
            { "id": "t2", "type": "Tank", "params": { "fluid": "fuel" } },
            { "id": "ch", "type": "Chamber" }, { "id": "nz", "type": "Nozzle" }, { "id": "amb", "type": "Ambient" },
            { "id": "c1", "type": "Cap" }, { "id": "c2", "type": "Cap" }, { "id": "c3", "type": "Cap" }, { "id": "c4", "type": "Cap" }
        ],
        "connections": [
            { "a": "t1.out", "b": "ch.ox_in" }, { "a": "t2.out", "b": "ch.fuel_in" }, { "a": "ch.out", "b": "nz.in" }, { "a": "nz.ambient", "b": "amb.a" },
            { "a": "t1.press_in", "b": "c1.a" }, { "a": "t1.vent", "b": "c2.a" },
            { "a": "t2.press_in", "b": "c3.a" }, { "a": "t2.vent", "b": "c4.a" }
        ]
    });
    let r = check(&v);
    assert!(r.is_ok(), "{:#?}", r.issues);
}

/// Pump and turbine in a closed fluid loop, joined mechanically as given.
fn turbopump(with_shaft: bool, two_shafts: bool) -> Value {
    let mut v = json!({
        "schema": "res.engine/1", "name": "tp",
        "components": [
            { "id": "pump", "type": "Pump" }, { "id": "turb", "type": "Turbine" },
            { "id": "a1", "type": "Ambient" }, { "id": "a2", "type": "Ambient" }, { "id": "a3", "type": "Ambient" }, { "id": "a4", "type": "Ambient" }
        ],
        "connections": [
            { "a": "a1.a", "b": "pump.a" }, { "a": "pump.b", "b": "a2.a" },
            { "a": "a3.a", "b": "turb.a" }, { "a": "turb.b", "b": "a4.a" }
        ]
    });
    if !with_shaft {
        connect(&mut v, "pump.shaft", "turb.shaft");
    } else if !two_shafts {
        add_component(
            &mut v,
            json!({ "id": "rotor", "type": "Shaft", "params": { "n_ports": 2, "inertia": 0.02 } }),
        );
        connect(&mut v, "pump.shaft", "rotor.s1");
        connect(&mut v, "turb.shaft", "rotor.s2");
    } else {
        add_component(
            &mut v,
            json!({ "id": "r1", "type": "Shaft", "params": { "n_ports": 2 } }),
        );
        add_component(
            &mut v,
            json!({ "id": "r2", "type": "Shaft", "params": { "n_ports": 2 } }),
        );
        connect(&mut v, "pump.shaft", "r1.s1");
        connect(&mut v, "r1.s2", "r2.s1");
        connect(&mut v, "turb.shaft", "r2.s2");
    }
    v
}

#[test]
fn one_shaft_per_shaft_group() {
    let r = check(&turbopump(true, false));
    assert!(r.is_ok(), "{:#?}", r.issues);
    assert!(
        check(&turbopump(false, false)).has("shaft.group"),
        "no Shaft in the group must fail"
    );
    assert!(
        check(&turbopump(true, true)).has("shaft.group"),
        "two Shafts in one group must fail"
    );
}

#[test]
fn sensor_taps_and_controller_signals_resolve() {
    let mut v = example();
    add_component(
        &mut v,
        json!({ "id": "P1", "type": "Sensor", "params": { "tap": "lox_line.b", "quantity": "p" } }),
    );
    assert!(check(&v).is_ok());
    v["components"].as_array_mut().unwrap().last_mut().unwrap()["params"]["tap"] =
        json!("lox_line.c");
    assert!(check(&v).has("port.unknown_port"));

    let engine: Engine = serde_json::from_value(example()).unwrap();
    let refs = res_core::controller::ControllerRefs {
        actuator_targets: vec!["mov.cmd".into(), "mov.b".into(), "ghost.cmd".into()],
        sensor_signals: vec!["mov.position".into(), "Pc".into(), "Pc_ref".into()],
        declared: vec!["Pc_ref".into()],
    };
    let mut report = Report::default();
    res_core::validate::check_controller_refs(&engine, &refs, &mut report);
    let msgs: Vec<&str> = report.issues.iter().map(|i| i.message.as_str()).collect();
    assert_eq!(report.issues.len(), 3, "{msgs:#?}");
    assert!(
        msgs[0].contains("'mov.b'") && msgs[1].contains("'ghost.cmd'") && msgs[2].contains("'Pc'")
    );
}

#[test]
fn missing_controller_file_is_an_error() {
    let mut v = example();
    v["controller"] = json!("does_not_exist.yaml");
    let engine: Engine = serde_json::from_value(v).unwrap();
    let r = validate_with_controller(&engine, Some(&repo()));
    assert!(r.has("controller.file"));
}
