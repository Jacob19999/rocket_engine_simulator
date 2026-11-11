//! Signal references of a `controller.yaml` (spec 07 §1.2).
//!
//! Only what graph validation needs: which actuator commands the controller
//! writes and which signals it reads. Parsing and running the sequencer is
//! `res-control` (Phase 2).

use serde_yaml_ng::Value;

/// Names referenced by a controller definition.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ControllerRefs {
    /// Targets of `set:` / `ramp:` actions, e.g. `mov.cmd`.
    pub actuator_targets: Vec<String>,
    /// Signals read in `when:` expressions and `redlines`.
    pub sensor_signals: Vec<String>,
    /// Names declared by the controller itself (`references:`), e.g. `Pc_ref`.
    pub declared: Vec<String>,
}

/// Words of the expression language that are not signal names.
const RESERVED: &[&str] = &[
    "and", "or", "not", "true", "false", "t", "t_state", "abs", "min", "max",
];

fn push_unique(v: &mut Vec<String>, s: &str) {
    if !v.iter().any(|x| x == s) {
        v.push(s.to_string());
    }
}

/// Identifiers in a `when:` expression (`[A-Za-z_][A-Za-z0-9_]*`, with `.port` suffixes).
pub fn expression_identifiers(expr: &str) -> Vec<String> {
    let b = expr.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        let ch = b[i];
        if ch.is_ascii_digit() {
            // number: digits, '.', exponent
            while i < b.len() && (b[i].is_ascii_digit() || b[i] == b'.') {
                i += 1;
            }
            if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
                let mut j = i + 1;
                if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
                    j += 1;
                }
                if j < b.len() && b[j].is_ascii_digit() {
                    i = j;
                    while i < b.len() && b[i].is_ascii_digit() {
                        i += 1;
                    }
                }
            }
        } else if ch.is_ascii_alphabetic() || ch == b'_' {
            let start = i;
            while i < b.len()
                && (b[i].is_ascii_alphanumeric()
                    || b[i] == b'_'
                    || (b[i] == b'.'
                        && i + 1 < b.len()
                        && (b[i + 1].is_ascii_alphabetic() || b[i + 1] == b'_')))
            {
                i += 1;
            }
            let word = &expr[start..i];
            if !RESERVED.contains(&word) {
                push_unique(&mut out, word);
            }
        } else {
            i += 1;
        }
    }
    out
}

fn walk(v: &Value, refs: &mut ControllerRefs) {
    match v {
        Value::Mapping(m) => {
            for (k, val) in m {
                match (k.as_str(), val) {
                    (Some("set" | "ramp"), Value::String(s)) => {
                        push_unique(&mut refs.actuator_targets, s)
                    }
                    (Some("signal"), Value::String(s)) => push_unique(&mut refs.sensor_signals, s),
                    (Some("when"), Value::String(s)) => {
                        for id in expression_identifiers(s) {
                            push_unique(&mut refs.sensor_signals, &id);
                        }
                    }
                    (Some("references"), Value::Mapping(decl)) => {
                        for name in decl.keys().filter_map(Value::as_str) {
                            push_unique(&mut refs.declared, name);
                        }
                    }
                    _ => walk(val, refs),
                }
            }
        }
        Value::Sequence(s) => s.iter().for_each(|x| walk(x, refs)),
        _ => {}
    }
}

/// Collect the signal references of a controller definition.
pub fn scan_controller_yaml(text: &str) -> Result<ControllerRefs, serde_yaml_ng::Error> {
    let doc: Value = serde_yaml_ng::from_str(text)?;
    let mut refs = ControllerRefs::default();
    walk(&doc, &mut refs);
    Ok(refs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identifiers_skip_numbers_and_keywords() {
        let ids = expression_identifiers("T_pump_inlet < 95 and t_state > 2.0e-1 or not (Pc > 0.9 * Pc_ref) and mov.position >= 1e3");
        assert_eq!(ids, ["T_pump_inlet", "Pc", "Pc_ref", "mov.position"]);
    }

    #[test]
    fn scans_the_spec_example() {
        let yaml = r#"
sample_time: 0.001
references: { Pc_ref: 9.7e6 }
states:
  - name: chilldown
    on_enter: [ { set: lox_bleed.cmd, value: 1.0 } ]
    transitions:
      - { when: "T_pump_inlet < 95 and t_state > 2.0", goto: spin_start }
  - name: main_start
    schedule:
      - { t: 0.00, set: mov.cmd,  value: 0.2 }
      - { t: 0.20, ramp: mov.cmd, to: 1.0, rate: 4.0 }
    transitions:
      - { when: "Pc > 0.9 * Pc_ref", goto: mainstage }
redlines:
  - { signal: N_shaft, max: 4100, persist: 2, action: abort }
"#;
        let refs = scan_controller_yaml(yaml).unwrap();
        assert_eq!(refs.actuator_targets, ["lox_bleed.cmd", "mov.cmd"]);
        assert_eq!(
            refs.sensor_signals,
            ["T_pump_inlet", "Pc", "Pc_ref", "N_shaft"]
        );
        assert_eq!(refs.declared, ["Pc_ref"]);
    }
}
