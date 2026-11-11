//! Valve flow characteristics `χ(x)`, `x ∈ [0, 1]` the stroke (spec 02 §6.1).
//!
//! `C_d A = max(CdA_max · χ(x), CdA_leak)`.

use serde::{Deserialize, Serialize};

use crate::{Result, ValveError};

/// Below this stroke an equal-percentage valve is closed (spec 02 §6.1).
pub const EQUAL_PERCENTAGE_CUTOFF: f64 = 0.02;
/// Default rangeability of an equal-percentage valve (spec 02 §6.1).
pub const DEFAULT_RANGEABILITY: f64 = 50.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Characteristic {
    Linear,
    EqualPercentage {
        rangeability: f64,
    },
    QuickOpening,
    /// Piecewise-linear `χ` against stroke (vendor curve). `x` strictly increasing from 0 to 1.
    Table {
        x: Vec<f64>,
        chi: Vec<f64>,
        #[serde(default)]
        citation: String,
    },
    /// `min(1, π d_seat x_lift / A_seat)` with `x_lift = x · lift_max`.
    Poppet {
        d_seat: f64,
        lift_max: f64,
    },
}

impl Characteristic {
    /// Build from the `engine.json` name. `ball` and `butterfly` need a vendor
    /// curve (`table`), which has no verified default yet (ERRATA E-017).
    pub fn from_name(
        name: &str,
        rangeability: Option<f64>,
        table: Option<(Vec<f64>, Vec<f64>)>,
    ) -> Result<Self> {
        let c = match (name, table) {
            (_, Some((x, chi))) => Characteristic::Table {
                x,
                chi,
                citation: "user table".into(),
            },
            ("linear", None) => Characteristic::Linear,
            ("equal_percentage", None) => Characteristic::EqualPercentage {
                rangeability: rangeability.unwrap_or(DEFAULT_RANGEABILITY),
            },
            ("quick_opening", None) => Characteristic::QuickOpening,
            ("ball" | "butterfly", None) => {
                return Err(ValveError::Param(format!(
                    "characteristic '{name}' needs a vendor curve: give 'characteristic_table': [[x, chi], ...] (no verified default table yet, ERRATA E-017)"
                )))
            }
            (other, None) => {
                return Err(ValveError::Param(format!(
                    "unknown valve characteristic '{other}'"
                )))
            }
        };
        c.check()?;
        Ok(c)
    }

    pub fn check(&self) -> Result<()> {
        match self {
            Characteristic::EqualPercentage { rangeability } if !(*rangeability > 1.0) => Err(
                ValveError::Param("equal-percentage rangeability must be > 1".into()),
            ),
            Characteristic::Table { x, chi, .. } => {
                let ok = x.len() >= 2
                    && x.len() == chi.len()
                    && x[0] == 0.0
                    && x[x.len() - 1] == 1.0
                    && x.windows(2).all(|w| w[1] > w[0])
                    && chi.iter().all(|c| (0.0..=1.0).contains(c));
                if ok {
                    Ok(())
                } else {
                    Err(ValveError::Param(
                        "characteristic table: x must increase from 0 to 1 and chi lie in [0, 1]"
                            .into(),
                    ))
                }
            }
            Characteristic::Poppet { d_seat, lift_max } if !(*d_seat > 0.0 && *lift_max > 0.0) => {
                Err(ValveError::Param(
                    "poppet d_seat and lift_max must be positive".into(),
                ))
            }
            _ => Ok(()),
        }
    }

    /// `χ(x)`; `x` is clamped to `[0, 1]` (the stroke cannot leave its stops).
    pub fn chi(&self, x: f64) -> f64 {
        let x = x.clamp(0.0, 1.0);
        match self {
            Characteristic::Linear => x,
            Characteristic::EqualPercentage { rangeability } => {
                if x < EQUAL_PERCENTAGE_CUTOFF {
                    0.0
                } else {
                    rangeability.powf(x - 1.0)
                }
            }
            Characteristic::QuickOpening => x.sqrt(),
            Characteristic::Table { x: xs, chi, .. } => {
                let k = xs.partition_point(|&v| v <= x).clamp(1, xs.len() - 1);
                let w = (x - xs[k - 1]) / (xs[k] - xs[k - 1]);
                chi[k - 1] + w * (chi[k] - chi[k - 1])
            }
            Characteristic::Poppet { d_seat, lift_max } => {
                // π d x_lift / (π d²/4) = 4 x_lift / d
                (4.0 * x * lift_max / d_seat).min(1.0)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn characteristics() {
        let ep = Characteristic::EqualPercentage { rangeability: 50.0 };
        assert_eq!(ep.chi(1.0), 1.0);
        assert!((ep.chi(0.5) - 50f64.powf(-0.5)).abs() < 1e-15);
        assert_eq!(ep.chi(0.019), 0.0);
        assert_eq!(Characteristic::QuickOpening.chi(0.25), 0.5);
        let p = Characteristic::Poppet {
            d_seat: 0.02,
            lift_max: 0.01,
        };
        assert!((p.chi(0.25) - 0.5).abs() < 1e-15);
        assert_eq!(p.chi(1.0), 1.0);
        let t = Characteristic::Table {
            x: vec![0.0, 0.5, 1.0],
            chi: vec![0.0, 0.2, 1.0],
            citation: String::new(),
        };
        assert!((t.chi(0.75) - 0.6).abs() < 1e-15);
        assert_eq!(t.chi(1.0), 1.0);
        assert!(Characteristic::from_name("ball", None, None).is_err());
    }
}
