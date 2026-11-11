//! Numerical flux and reconstruction (spec 02 §2.1–§2.2).

/// One side of a face: density, velocity, pressure, sound speed, total enthalpy.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Face {
    pub rho: f64,
    pub u: f64,
    pub p: f64,
    pub c: f64,
    /// Total enthalpy `H = e + p/ρ + u²/2`.
    pub h: f64,
}

/// AUSM⁺-up constants (Liou 2006; spec 02 §2.2).
pub const K_P: f64 = 0.25;
pub const K_U: f64 = 0.75;
pub const SIGMA: f64 = 1.0;
pub const BETA: f64 = 1.0 / 8.0;
/// Default cut-off Mach number `M_∞` (spec 02 §2.2).
pub const CUTOFF_MACH_DEFAULT: f64 = 0.01;

#[inline]
fn m2p(m: f64) -> f64 {
    0.25 * (m + 1.0) * (m + 1.0)
}
#[inline]
fn m2m(m: f64) -> f64 {
    -0.25 * (m - 1.0) * (m - 1.0)
}

/// AUSM⁺-up flux per unit area: `(ṁ, ṁ u + p, ṁ H)` with `ṁ` the face mass flux.
#[inline]
pub fn ausm_plus_up(l: &Face, r: &Face, cutoff_mach: f64) -> [f64; 3] {
    let a = 0.5 * (l.c + r.c);
    let (ml, mr) = (l.u / a, r.u / a);
    let rho_half = 0.5 * (l.rho + r.rho);
    let mbar2 = (l.u * l.u + r.u * r.u) / (2.0 * a * a);
    let mo2 = mbar2.max(cutoff_mach * cutoff_mach).min(1.0);
    let mo = mo2.sqrt();
    let fa = mo * (2.0 - mo);
    let alpha = 3.0 / 16.0 * (-4.0 + 5.0 * fa * fa);

    let m4p = if ml.abs() >= 1.0 {
        0.5 * (ml + ml.abs())
    } else {
        m2p(ml) * (1.0 - 16.0 * BETA * m2m(ml))
    };
    let m4m = if mr.abs() >= 1.0 {
        0.5 * (mr - mr.abs())
    } else {
        m2m(mr) * (1.0 + 16.0 * BETA * m2p(mr))
    };
    let p5p = if ml.abs() >= 1.0 {
        0.5 * (ml + ml.abs()) / ml
    } else {
        m2p(ml) * ((2.0 - ml) - 16.0 * alpha * ml * m2m(ml))
    };
    let p5m = if mr.abs() >= 1.0 {
        0.5 * (mr - mr.abs()) / mr
    } else {
        m2m(mr) * ((-2.0 - mr) + 16.0 * alpha * mr * m2p(mr))
    };

    let m_half =
        m4p + m4m - K_P / fa * (1.0 - SIGMA * mbar2).max(0.0) * (r.p - l.p) / (rho_half * a * a);
    let p_half = p5p * l.p + p5m * r.p - K_U * p5p * p5m * (l.rho + r.rho) * (fa * a) * (r.u - l.u);
    let mdot = if m_half > 0.0 {
        a * m_half * l.rho
    } else {
        a * m_half * r.rho
    };
    let up = if mdot > 0.0 { l } else { r };
    [mdot, mdot * up.u + p_half, mdot * up.h]
}

/// Van Albada limited slope from the backward and forward differences:
/// `φ(r) Δ⁻` with `r = Δ⁺/Δ⁻`, `φ(r) = (r² + r)/(r² + 1)` for `r > 0`, else 0
/// (spec 02 §2.1), written symmetrically.
#[inline]
pub fn van_albada(dm: f64, dp: f64) -> f64 {
    let prod = dm * dp;
    if prod > 0.0 {
        prod * (dm + dp) / (dm * dm + dp * dp)
    } else {
        0.0
    }
}

/// Relative smoothing scale `κ` of [`van_albada_smooth`]: `ε_q = κ · q_ref`
/// with the cell's `ρ`, `c`, `c²`, `ρc²` as references for `ρ, u, e, p`
/// (ERRATA E-021).
pub const LIMITER_EPSILON_DEFAULT: f64 = 1e-7;

/// Van Albada slope with the `ε²` term of van Albada, van Leer & Roberts
/// (1982), weighted towards zero at extrema whose differences exceed `ε`:
/// ```text
/// s_ε = [Δ⁻(Δ⁺² + ε²) + Δ⁺(Δ⁻² + ε²)] / (Δ⁻² + Δ⁺² + 2ε²)
/// s   = s_ε                     for Δ⁻Δ⁺ ≥ 0
///     = s_ε · ε²/(ε² − Δ⁻Δ⁺)    for Δ⁻Δ⁺ < 0
/// ```
/// For `|Δ| ≫ ε` this is the limiter of spec 02 §2.1 (zero slope at an
/// extremum); for `|Δ| ≲ ε` it tends smoothly to the central slope, so the
/// residual is continuously differentiable where the data are nearly uniform
/// and Newton converges (ERRATA E-021). `ε = 0` gives [`van_albada`].
#[inline]
pub fn van_albada_smooth(dm: f64, dp: f64, eps2: f64) -> f64 {
    let den = dm * dm + dp * dp + 2.0 * eps2;
    if !(den > 0.0) {
        return 0.0;
    }
    let s = (dm * (dp * dp + eps2) + dp * (dm * dm + eps2)) / den;
    let prod = dm * dp;
    if prod >= 0.0 {
        s
    } else {
        s * eps2 / (eps2 - prod)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_state_has_exact_flux() {
        let s = Face {
            rho: 2.0,
            u: 3.0,
            p: 1.0e5,
            c: 300.0,
            h: 4.0e5,
        };
        let f = ausm_plus_up(&s, &s, 0.01);
        assert!((f[0] - 6.0).abs() < 1e-12);
        assert!((f[1] - (18.0 + 1.0e5)).abs() < 1e-9);
        assert!((f[2] - 6.0 * 4.0e5).abs() < 1e-6);
        // at rest: zero mass flux, pressure flux p
        let r = Face { u: 0.0, ..s };
        assert_eq!(ausm_plus_up(&r, &r, 0.01), [0.0, 1.0e5, 0.0]);
    }

    #[test]
    fn supersonic_flux_is_upwind() {
        let l = Face {
            rho: 1.0,
            u: 800.0,
            p: 1.0e5,
            c: 340.0,
            h: 6.0e5,
        };
        let r = Face {
            rho: 0.5,
            u: 900.0,
            p: 0.5e5,
            c: 330.0,
            h: 6.5e5,
        };
        let f = ausm_plus_up(&l, &r, 0.01);
        assert!((f[0] - 800.0).abs() < 1e-9);
        assert!((f[1] - (800.0 * 800.0 + 1.0e5)).abs() < 1e-6);
    }

    #[test]
    fn van_albada_properties() {
        assert_eq!(van_albada(1.0, -1.0), 0.0);
        assert!((van_albada(2.0, 2.0) - 2.0).abs() < 1e-15);
        assert_eq!(van_albada(1.0, 3.0), van_albada(3.0, 1.0));
        assert_eq!(van_albada(0.0, 1.0), 0.0);
    }

    #[test]
    fn smooth_van_albada_limits() {
        // ε = 0 is the TVD limiter
        for (a, b) in [(1.0, 3.0), (2.0, -1.0), (0.0, 1.0), (-1.0, -0.5)] {
            assert!((van_albada_smooth(a, b, 0.0) - van_albada(a, b)).abs() < 1e-15);
        }
        // differences far below ε: central slope
        let s = van_albada_smooth(1e-9, -3e-9, 1e-6);
        assert!((s - (-1e-9)).abs() < 1e-12, "{s}");
        // a large extremum is still clipped
        assert!(van_albada_smooth(1.0, -0.1, 1e-10).abs() < 1e-8);
    }
}
