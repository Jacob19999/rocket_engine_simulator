//! Wall friction and heat-transfer correlations (spec 02 §1).

/// Darcy friction factor, Churchill (1977), all regimes:
/// ```text
/// f = 8 [ (8/Re)^12 + (A + B)^(−1.5) ]^(1/12)
/// A = [ 2.457 ln( 1 / ((7/Re)^0.9 + 0.27 ε/D) ) ]^16,   B = (37530/Re)^16
/// ```
/// `Re < 1` is evaluated at `Re = 1` (spec 02 §1).
pub fn churchill(re: f64, rel_roughness: f64) -> f64 {
    let re = re.max(1.0);
    let a = (2.457 * (1.0 / ((7.0 / re).powf(0.9) + 0.27 * rel_roughness)).ln()).powi(16);
    let b = (37530.0 / re).powi(16);
    8.0 * ((8.0 / re).powi(12) + (a + b).powf(-1.5)).powf(1.0 / 12.0)
}

/// Laminar fully developed Nusselt number (constant wall temperature).
pub const NU_LAMINAR: f64 = 3.66;

/// Nusselt number: Gnielinski for `Re ≥ 3000`, laminar 3.66 below 2300,
/// linear blend in Re between (spec 02 §1). `f` is the Darcy friction factor.
pub fn nusselt(re: f64, pr: f64, f: f64) -> f64 {
    let gn = |re: f64| {
        let f8 = f / 8.0;
        f8 * (re - 1000.0) * pr / (1.0 + 12.7 * f8.sqrt() * (pr.powf(2.0 / 3.0) - 1.0))
    };
    if re <= 2300.0 {
        NU_LAMINAR
    } else if re >= 3000.0 {
        gn(re)
    } else {
        let w = (re - 2300.0) / 700.0;
        (1.0 - w) * NU_LAMINAR + w * gn(3000.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn churchill_limits() {
        // laminar: 64/Re
        assert!((churchill(100.0, 0.0) / 0.64 - 1.0).abs() < 1e-3);
        // smooth turbulent, Re = 1e5: Blasius 0.316 Re^-0.25 = 0.01777 (Churchill ≈ 0.0180)
        let f = churchill(1.0e5, 0.0);
        assert!((f / 0.018 - 1.0).abs() < 0.03, "f = {f}");
        // fully rough: von Kármán 1/√f = −2 log10(ε/(3.7 D)), ε/D = 0.01 → f = 0.0379
        let f = churchill(1.0e8, 0.01);
        assert!((f / 0.0379 - 1.0).abs() < 0.02, "f = {f}");
    }

    #[test]
    fn nusselt_is_continuous() {
        let f = churchill(3000.0, 0.0);
        assert!((nusselt(2999.999, 5.0, f) - nusselt(3000.0, 5.0, f)).abs() < 1e-3);
        assert_eq!(nusselt(1000.0, 5.0, 0.064), NU_LAMINAR);
    }
}
