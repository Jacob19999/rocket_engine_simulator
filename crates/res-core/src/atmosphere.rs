//! US Standard Atmosphere 1976 below 86 km (spec 01 §4).
//!
//! Input is geopotential altitude `h` in metres. The seven layers of the
//! standard's lower-atmosphere model are defined by base altitudes and
//! temperature lapse rates; base pressures follow from hydrostatic
//! integration, which reproduces the constants quoted in the spec
//! (22632.06 Pa at 11 km, 5474.889 Pa at 20 km).

/// `g0·M0/R*` of the standard (with its own `R* = 8.31432 J/(mol·K)`,
/// `M0 = 0.0289644 kg/mol`), in K/m. Equals 34.1632 K/km as used in spec 01 §4.
const GMR: f64 = 9.80665 * 0.028_964_4 / 8.314_32;

/// Sea-level reference.
pub const P0: f64 = 101_325.0;
pub const T0: f64 = 288.15;

/// Above this altitude the ambient pressure is taken as zero (spec 01 §4).
pub const H_TOP: f64 = 86_000.0;

/// (base geopotential altitude m, lapse rate K/m)
const LAYERS: [(f64, f64); 7] = [
    (0.0, -0.0065),
    (11_000.0, 0.0),
    (20_000.0, 0.001),
    (32_000.0, 0.0028),
    (47_000.0, 0.0),
    (51_000.0, -0.0028),
    (71_000.0, -0.002),
];

/// Ambient state at a geopotential altitude.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ambient {
    /// Static temperature, K.
    pub t: f64,
    /// Static pressure, Pa.
    pub p: f64,
}

fn layer_step(t_base: f64, p_base: f64, lapse: f64, dh: f64) -> (f64, f64) {
    if lapse == 0.0 {
        (t_base, p_base * (-GMR * dh / t_base).exp())
    } else {
        let t = t_base + lapse * dh;
        (t, p_base * (t / t_base).powf(-GMR / lapse))
    }
}

/// Temperature and pressure at geopotential altitude `h` (m).
///
/// Below sea level the first layer is extrapolated. Above [`H_TOP`] the
/// pressure is zero and the temperature is that at `H_TOP`.
pub fn standard_atmosphere(h: f64) -> Ambient {
    let h_eval = h.min(H_TOP);
    let (mut t, mut p) = (T0, P0);
    for (k, &(h_base, lapse)) in LAYERS.iter().enumerate() {
        let h_next = LAYERS.get(k + 1).map_or(f64::INFINITY, |l| l.0);
        if h_eval <= h_next {
            let (t, p) = layer_step(t, p, lapse, h_eval - h_base);
            return Ambient {
                t,
                p: if h > H_TOP { 0.0 } else { p },
            };
        }
        (t, p) = layer_step(t, p, lapse, h_next - h_base);
    }
    unreachable!("the last layer extends to infinity")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a / b - 1.0).abs() < rel
    }

    #[test]
    fn spec_constants_are_reproduced() {
        assert!((GMR * 1000.0 - 34.1632).abs() < 1e-4);
        assert!(close(-GMR / -0.0065, 5.25588, 1e-5));
        let a = standard_atmosphere(11_000.0);
        assert!((a.t - 216.65).abs() < 1e-9);
        assert!(close(a.p, 22_632.06, 2e-6), "p(11 km) = {}", a.p);
        let b = standard_atmosphere(20_000.0);
        assert!(close(b.p, 5_474.889, 2e-6), "p(20 km) = {}", b.p);
        // scale height of the isothermal layer quoted in the spec
        assert!(close(216.65 / GMR, 6_341.62, 2e-6));
    }

    #[test]
    fn spec_layer_formulas() {
        for &h in &[0.0, 2_500.0, 10_999.0] {
            let t = 288.15 - 0.0065 * h;
            let p = 101_325.0 * (t / 288.15_f64).powf(5.25588);
            let a = standard_atmosphere(h);
            assert!((a.t - t).abs() < 1e-9 && close(a.p, p, 1e-5));
        }
        for &h in &[12_000.0, 19_000.0] {
            let p = 22_632.06 * (-(h - 11_000.0) / 6_341.62_f64).exp();
            assert!(close(standard_atmosphere(h).p, p, 1e-5));
        }
        for &h in &[21_000.0, 31_000.0] {
            let t = 216.65 + 0.001 * (h - 20_000.0);
            let p = 5_474.889 * (t / 216.65_f64).powf(-34.1632);
            let a = standard_atmosphere(h);
            assert!((a.t - t).abs() < 1e-9 && close(a.p, p, 1e-5));
        }
    }

    #[test]
    fn upper_layers_match_published_base_values() {
        // Base values of the 1976 standard (Table 4 of the standard), Pa.
        let published = [
            (32_000.0, 228.65, 868.019),
            (47_000.0, 270.65, 110.906),
            (51_000.0, 270.65, 66.9389),
            (71_000.0, 214.65, 3.95642),
        ];
        for (h, t, p) in published {
            let a = standard_atmosphere(h);
            assert!((a.t - t).abs() < 1e-6, "T({h}) = {}", a.t);
            assert!(close(a.p, p, 2e-5), "p({h}) = {}", a.p);
        }
        assert!((standard_atmosphere(84_852.0).t - 186.946).abs() < 1e-3);
    }

    #[test]
    fn continuous_monotone_and_zero_above_top() {
        let mut prev = standard_atmosphere(-100.0).p;
        let mut h = 0.0;
        while h <= H_TOP {
            let p = standard_atmosphere(h).p;
            assert!(p < prev && p > 0.0);
            prev = p;
            h += 50.0;
        }
        assert_eq!(standard_atmosphere(86_000.1).p, 0.0);
        assert_eq!(standard_atmosphere(400_000.0).p, 0.0);
    }
}
