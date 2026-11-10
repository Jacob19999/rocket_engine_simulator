//! SI constants and unit conversions (spec 01 §1).
//!
//! Everything inside the solvers is SI: Pa, K, kg, m, s, J, W, rad, rad/s. The
//! conversion factors below are for IO boundaries only (reading vendor data,
//! formatting reports).

/// Standard gravity, m/s².
pub const G0: f64 = 9.80665;
/// Universal gas constant, J/(mol·K).
pub const R_U: f64 = 8.314462618;
/// Stefan–Boltzmann constant, W/(m²·K⁴).
pub const SIGMA_SB: f64 = 5.670374419e-8;

/// Multiply a value in the named unit by the constant to get SI.
pub mod to_si {
    /// bar → Pa
    pub const BAR: f64 = 1.0e5;
    /// standard atmosphere → Pa
    pub const ATM: f64 = 101_325.0;
    /// lbf/in² → Pa (exact from the definitions of lbf and inch)
    pub const PSI: f64 = 6_894.757_293_168_361;
    /// lbf → N
    pub const LBF: f64 = 4.448_221_615_260_5;
    /// lb (avoirdupois) → kg
    pub const LBM: f64 = 0.453_592_37;
    /// inch → m
    pub const INCH: f64 = 0.0254;
    /// foot → m
    pub const FOOT: f64 = 0.3048;
    /// rev/min → rad/s
    pub const RPM: f64 = std::f64::consts::PI / 30.0;
    /// degree → rad
    pub const DEG: f64 = std::f64::consts::PI / 180.0;
    /// US flow coefficient Cv → effective area C_d·A in m² (spec 02 §6.1)
    pub const CV_TO_CDA: f64 = 1.698e-5;
    /// Metric flow coefficient Kv → effective area C_d·A in m² (spec 02 §6.1)
    pub const KV_TO_CDA: f64 = 1.964e-5;
}

/// °C → K
pub fn celsius_to_kelvin(t_c: f64) -> f64 {
    t_c + 273.15
}

/// °R → K
pub fn rankine_to_kelvin(t_r: f64) -> f64 {
    t_r / 1.8
}

/// Mixture fraction from oxidizer/fuel mass ratio, `Z = 1/(1 + O/F)` (spec 01 §1).
pub fn mixture_fraction(of: f64) -> f64 {
    1.0 / (1.0 + of)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cv_conversion_matches_definition() {
        // Cv = 1: 1 US gal/min of 60 °F water (999.0 kg/m³) at 1 psi drop.
        let q = 3.785_411_784e-3 / 60.0;
        let cda = q / (2.0 * to_si::PSI / 999.0_f64).sqrt();
        assert!(
            (cda / to_si::CV_TO_CDA - 1.0).abs() < 1e-3,
            "CdA per Cv = {cda:e}"
        );
        // Kv = 1: 1 m³/h of water (~999 kg/m³) at 1 bar drop.
        let cda_kv = (1.0 / 3600.0) / (2.0 * to_si::BAR / 999.0_f64).sqrt();
        assert!(
            (cda_kv / to_si::KV_TO_CDA - 1.0).abs() < 1e-3,
            "CdA per Kv = {cda_kv:e}"
        );
    }

    #[test]
    fn simple_conversions() {
        assert!((to_si::PSI - to_si::LBF / (to_si::INCH * to_si::INCH)).abs() < 1e-9);
        assert!((3000.0 * to_si::RPM - 314.159_265_358_979_3).abs() < 1e-12);
        assert_eq!(celsius_to_kelvin(0.0), 273.15);
        assert!((mixture_fraction(3.0) - 0.25).abs() < 1e-15);
    }
}
