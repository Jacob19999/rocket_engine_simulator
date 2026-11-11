//! Real-fluid property table in `(ρ, e)` (spec 01 §3.1).
//!
//! Two sheets share one rectangular grid in `(X = log10 ρ, e)`:
//!
//! * the **single-phase sheet** holds the equation of state continued a couple
//!   of nodes into the dome (metastable states), and
//! * the **dome sheet** holds the homogeneous-equilibrium mixture continued a
//!   couple of nodes outside the dome.
//!
//! A query first decides its phase from the saturation line (`e < e_dome(ρ)`
//! means two-phase; cells far from the line are pre-classified), then
//! interpolates one sheet with bicubic Hermite polynomials. Because neither
//! sheet has a kink at the saturation line, no cell needs a low-order
//! fallback; see `docs/spec/ERRATA.md` E-002 for how this differs from the
//! "bilinear near the dome" wording of the spec.
//!
//! The sound speed is the exact identity on the interpolant (spec 01 §3.1):
//! `c² = (∂p/∂ρ)_e + (p/ρ²)(∂p/∂e)_ρ`.

use std::f64::consts::LN_10;
use std::path::Path;

use crate::axis::Axis;
use crate::container::Container;
use crate::error::{PropsError, RangeReason, Result};
use crate::hermite::{bilinear, Field2};
use crate::sat::Sat;

/// Relative slack on the `T`/`p` range limits, so that a state generated
/// exactly on a limit is not rejected because of interpolation error.
pub const RANGE_TOL: f64 = 1.0e-6;

/// Two-phase states with `θ = √(1 − T/T_c)` below this value (T within
/// 0.36 % of `T_c`) are solved directly on the saturation line instead of
/// interpolated from the dome sheet.
pub const THETA_DIRECT: f64 = 0.06;

const CELL_SINGLE: u8 = 0;
const CELL_DOME: u8 = 1;
const CELL_CUT: u8 = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    /// `T < T_c`, denser than critical.
    Liquid,
    /// Vapour or gas below the critical pressure.
    Gas,
    /// `T ≥ T_c` and `p ≥ p_c`.
    Supercritical,
    /// Liquid–vapour equilibrium mixture (HEM).
    TwoPhase,
}

/// Thermodynamic state from a `(ρ, e)` lookup. SI units, mass-specific.
#[derive(Clone, Copy, Debug)]
pub struct State {
    pub rho: f64,
    pub e: f64,
    pub p: f64,
    pub t: f64,
    /// Sound speed (equilibrium sound speed in the dome).
    pub c: f64,
    /// Vapour quality in the dome; −1 for liquid, 2 for gas and supercritical fluid.
    pub x: f64,
    pub s: f64,
    pub h: f64,
    pub phase: Phase,
    /// `(∂p/∂ρ)_e`
    pub dp_drho: f64,
    /// `(∂p/∂e)_ρ`
    pub dp_de: f64,
    /// `(∂T/∂ρ)_e`
    pub dt_drho: f64,
    /// `(∂T/∂e)_ρ`
    pub dt_de: f64,
}

/// Transport properties and `c_p` at a state.
#[derive(Clone, Copy, Debug)]
pub struct Transport {
    /// Dynamic viscosity, Pa·s.
    pub mu: f64,
    /// Thermal conductivity, W/(m·K).
    pub k: f64,
    /// Isobaric specific heat, J/(kg·K). In the dome: mass-weighted saturated-phase value.
    pub cp: f64,
}

/// Table metadata (from the file header).
#[derive(Clone, Debug)]
pub struct TableMeta {
    pub fluid: String,
    pub citation: String,
    pub molar_mass: f64,
    pub r_specific: f64,
    pub t_triple: f64,
    pub t_crit: f64,
    pub p_crit: f64,
    pub rho_crit: f64,
    pub e_crit: f64,
    pub t_min: f64,
    pub t_max: f64,
    pub p_min: f64,
    pub p_max: f64,
    /// SHA-256 of the table file (recorded in result manifests).
    pub sha256: String,
}

pub struct FluidTable {
    pub meta: TableMeta,
    ax: Axis,
    ay: Axis,
    ny: usize,
    ncy: usize,
    sp_p: Field2,
    sp_t: Field2,
    sp_s: Field2,
    sp_mu: Vec<f64>,
    sp_k: Vec<f64>,
    sp_cp: Vec<f64>,
    dm_p: Field2,
    dm_t: Field2,
    pub sat: Sat,
    cell_class: Vec<u8>,
    /// Temperature above which two-phase states use the direct solve.
    t_direct: f64,
}

/// `(p, ∂p/∂ρ, ∂p/∂e, T, ∂T/∂ρ, ∂T/∂e)`
type PtDerivs = (f64, f64, f64, f64, f64, f64);

impl FluidTable {
    /// Load `<dir>/<fluid>.rft`.
    pub fn load_named(dir: &Path, fluid: &str) -> Result<Self> {
        Self::load(&dir.join(format!("{fluid}.rft")))
    }

    pub fn load(path: &Path) -> Result<Self> {
        let c = Container::read(path)?;
        let bad = |msg: String| PropsError::Format {
            path: path.to_path_buf(),
            msg,
        };
        if c.header.get("format").and_then(|v| v.as_str()) != Some("res.fluid_table/1") {
            return Err(bad(
                "unsupported table format (expected res.fluid_table/1)".into()
            ));
        }
        let ax = Axis::from_header(&c.header["axis_x"]).ok_or_else(|| bad("bad axis_x".into()))?;
        let ay = Axis::from_header(&c.header["axis_y"]).ok_or_else(|| bad("bad axis_y".into()))?;
        let (nx, ny) = (ax.n_nodes(), ay.n_nodes());
        let field = |prefix: &str| -> Result<Field2> {
            let f = c.array(prefix)?;
            if f.len() != nx * ny {
                return Err(bad(format!(
                    "array '{prefix}' has {} values, expected {nx}×{ny}",
                    f.len()
                )));
            }
            Ok(Field2 {
                ny,
                f,
                fx: c.array(&format!("{prefix}_x"))?,
                fy: c.array(&format!("{prefix}_y"))?,
                fxy: c.array(&format!("{prefix}_xy"))?,
            })
        };
        let text = |k: &str| {
            c.header
                .get(k)
                .and_then(|v| v.as_str())
                .unwrap_or_default()
                .to_string()
        };
        let meta = TableMeta {
            fluid: text("fluid"),
            citation: text("eos_citation"),
            molar_mass: c.num("molar_mass")?,
            r_specific: c.num("R_specific")?,
            t_triple: c.num("T_triple")?,
            t_crit: c.num("T_crit")?,
            p_crit: c.num("p_crit")?,
            rho_crit: c.num("rho_crit")?,
            e_crit: c.num("e_crit")?,
            t_min: c.num("T_min")?,
            t_max: c.num("T_max")?,
            p_min: c.num("p_min")?,
            p_max: c.num("p_max")?,
            sha256: c.sha256.clone(),
        };
        let sp_p = field("sp_p")?;
        let sp_t = field("sp_T")?;
        // Entropy: ds = (de + p dv)/T gives both first derivatives from p and T.
        let s = c.array("sp_s")?;
        let mut sx = vec![f64::NAN; s.len()];
        let mut sy = vec![f64::NAN; s.len()];
        for i in 0..nx {
            let rho = 10f64.powf(ax.node(i));
            for j in 0..ny {
                let k = i * ny + j;
                sx[k] = -LN_10 * sp_p.f[k] / (rho * sp_t.f[k]);
                sy[k] = 1.0 / sp_t.f[k];
            }
        }
        let sp_s = Field2 {
            ny,
            f: s,
            fx: sx,
            fy: sy,
            fxy: c.array("sp_s_xy")?,
        };
        let sat = Sat::from_container(&c, meta.t_crit, meta.rho_crit)?;
        let mut table = Self {
            ncy: ay.n_cells(),
            ax,
            ay,
            ny,
            sp_p,
            sp_t,
            sp_s,
            sp_mu: c.array("sp_mu")?,
            sp_k: c.array("sp_k")?,
            sp_cp: c.array("sp_cp")?,
            dm_p: field("dm_p")?,
            dm_t: field("dm_T")?,
            sat,
            cell_class: Vec::new(),
            t_direct: meta.t_crit * (1.0 - THETA_DIRECT * THETA_DIRECT),
            meta,
        };
        table.classify_cells();
        Ok(table)
    }

    /// Pre-classify every cell as entirely single-phase, entirely two-phase,
    /// or cut by the saturation line (decided per query).
    fn classify_cells(&mut self) {
        const SAMPLES: usize = 16;
        let (ncx, ncy) = (self.ax.n_cells(), self.ncy);
        let mut class = vec![CELL_SINGLE; ncx * ncy];
        let ey: Vec<f64> = (0..=ncy).map(|j| self.ay.node(j)).collect();
        for i in 0..ncx {
            let (x0, x1) = (self.ax.node(i), self.ax.node(i + 1));
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for s in 0..=SAMPLES {
                let ed = self
                    .sat
                    .e_dome(10f64.powf(x0 + (x1 - x0) * s as f64 / SAMPLES as f64));
                lo = lo.min(ed);
                hi = hi.max(ed);
            }
            if hi == f64::NEG_INFINITY {
                continue; // no dome at these densities
            }
            // The dome boundary is sampled, not bounded: widen by a margin so a
            // cell is only pre-classified when it is clearly on one side.
            let spread = if lo.is_finite() { hi - lo } else { 0.0 };
            for j in 0..ncy {
                let margin = 0.25 * spread + 0.5 * (ey[j + 1] - ey[j]);
                class[i * ncy + j] = if ey[j] >= hi + margin {
                    CELL_SINGLE
                } else if lo.is_finite() && ey[j + 1] <= lo - margin {
                    CELL_DOME
                } else {
                    CELL_CUT
                };
            }
        }
        self.cell_class = class;
    }

    /// Density range of the table axis, kg/m³.
    pub fn rho_range(&self) -> (f64, f64) {
        (10f64.powf(self.ax.min()), 10f64.powf(self.ax.max()))
    }

    /// Internal-energy range of the table axis, J/kg.
    pub fn e_range(&self) -> (f64, f64) {
        (self.ay.min(), self.ay.max())
    }

    /// Thermodynamic state at `(ρ, e)`. Errors outside the tabulated range
    /// (triple point to `T_max`, `p_min` to `p_max`); nothing is clamped.
    #[inline]
    pub fn state(&self, rho: f64, e: f64) -> Result<State> {
        self.lookup(rho, e, true)
    }

    fn lookup(&self, rho: f64, e: f64, check_range: bool) -> Result<State> {
        let oor = |reason| PropsError::OutOfRange { rho, e, reason };
        if !(rho > 0.0) {
            return Err(oor(RangeReason::Density));
        }
        let (i, t, dx) = self
            .ax
            .locate(rho.log10())
            .ok_or_else(|| oor(RangeReason::Density))?;
        let (j, u, dy) = self.ay.locate(e).ok_or_else(|| oor(RangeReason::Energy))?;
        let two_phase = match self.cell_class[i * self.ncy + j] {
            CELL_SINGLE => false,
            CELL_DOME => true,
            _ => e < self.sat.e_dome(rho),
        };
        let m = &self.meta;
        let (p, dp_drho, dp_de, temp, dt_drho, dt_de);
        if two_phase {
            let (pv, px, pe) = self.dm_p.eval(i, j, t, u, dx, dy);
            let (tv, tx, te) = self.dm_t.eval(i, j, t, u, dx, dy);
            if pv.is_finite() && tv.is_finite() && tv < self.t_direct {
                (p, dp_drho, dp_de, temp, dt_drho, dt_de) =
                    (pv, px / (rho * LN_10), pe, tv, tx / (rho * LN_10), te);
            } else {
                // Cells touching the triple-point isotherm have no sheet data, and
                // next to the critical point the equilibrium sound speed varies too
                // fast for the sheet: solve the mixture on the saturation line.
                (p, dp_drho, dp_de, temp, dt_drho, dt_de) = self.hem_solve(rho, e)?;
            }
        } else {
            let (pv, px, pe) = self.sp_p.eval(i, j, t, u, dx, dy);
            let (tv, tx, te) = self.sp_t.eval(i, j, t, u, dx, dy);
            if !(pv.is_finite() && tv.is_finite()) {
                return Err(oor(RangeReason::NoData));
            }
            (p, dp_drho, dp_de, temp, dt_drho, dt_de) =
                (pv, px / (rho * LN_10), pe, tv, tx / (rho * LN_10), te);
        }
        if check_range {
            if temp < m.t_min * (1.0 - RANGE_TOL) {
                return Err(oor(if two_phase {
                    RangeReason::BelowTriplePoint
                } else {
                    RangeReason::TemperatureLow
                }));
            }
            if temp > m.t_max * (1.0 + RANGE_TOL) {
                return Err(oor(RangeReason::TemperatureHigh));
            }
            if p < m.p_min * (1.0 - RANGE_TOL) {
                return Err(oor(RangeReason::PressureLow));
            }
            if p > m.p_max * (1.0 + RANGE_TOL) {
                return Err(oor(RangeReason::PressureHigh));
            }
        }
        let c2 = dp_drho + p / (rho * rho) * dp_de;
        if !(c2 > 0.0) {
            return Err(PropsError::NonPhysical { rho, e, c2 });
        }
        let (x, s, phase);
        if two_phase {
            let th = self.sat.theta_of_t(temp);
            x = self.sat.quality(th, 1.0 / rho);
            let (sl, sv) = (
                self.sat.ev(&self.sat.s_l, th).0,
                self.sat.ev(&self.sat.s_v, th).0,
            );
            s = sl + x * (sv - sl);
            phase = Phase::TwoPhase;
        } else {
            s = self.sp_s.eval(i, j, t, u, dx, dy).0;
            phase = if temp < m.t_crit {
                if rho > m.rho_crit {
                    Phase::Liquid
                } else {
                    Phase::Gas
                }
            } else if p >= m.p_crit {
                Phase::Supercritical
            } else {
                Phase::Gas
            };
            x = if phase == Phase::Liquid { -1.0 } else { 2.0 };
        }
        Ok(State {
            rho,
            e,
            p,
            t: temp,
            c: c2.sqrt(),
            x,
            s,
            h: e + p / rho,
            phase,
            dp_drho,
            dp_de,
            dt_drho,
            dt_de,
        })
    }

    /// Direct HEM solve from the saturation line: find θ with `e_mix(θ, v) = e`.
    /// Used where the dome sheet has no data (next to the triple-point
    /// isotherm and the critical point).
    fn hem_solve(&self, rho: f64, e: f64) -> Result<PtDerivs> {
        let oor = |reason| PropsError::OutOfRange { rho, e, reason };
        let sat = &self.sat;
        let v = 1.0 / rho;
        let mut a = sat
            .theta_of_rho(rho)
            .ok_or_else(|| oor(RangeReason::NoData))?; // dome boundary (hot end)
        let mut b = sat.theta_max; // triple point (cold end)
        if sat.hem(b, v).e - e >= 0.0 {
            return Err(oor(RangeReason::BelowTriplePoint));
        }
        // e_mix decreases with θ: safeguarded Newton inside [a, b]
        let mut th = 0.5 * (a + b);
        for _ in 0..200 {
            let h = sat.hem(th, v);
            let f = h.e - e;
            if f > 0.0 {
                a = th;
            } else {
                b = th;
            }
            let mut next = th - f / h.de_dtheta;
            if !(next > a && next < b) {
                next = 0.5 * (a + b);
            }
            let done = (next - th).abs() <= 1e-15 * sat.theta_max;
            th = next;
            if done {
                break;
            }
        }
        let h = sat.hem(th, v);
        let d = h.de_dtheta;
        if !(d < 0.0) || !h.p.is_finite() {
            return Err(oor(RangeReason::NoData));
        }
        let t_th = -2.0 * sat.t_crit * th;
        let vv = v * v;
        Ok((
            h.p,
            h.dp_dtheta * h.elg_vlg * vv / d,
            h.dp_dtheta / d,
            sat.t_of_theta(th),
            t_th * h.elg_vlg * vv / d,
            t_th / d,
        ))
    }

    /// Viscosity, conductivity and `c_p` at a state from [`FluidTable::state`].
    ///
    /// In the dome the spec gives no closure; this uses McAdams' viscosity
    /// (`1/μ = x/μ_v + (1−x)/μ_l`), void-fraction-weighted conductivity and
    /// mass-weighted `c_p` of the saturated phases (ERRATA E-003).
    pub fn transport(&self, st: &State) -> Result<Transport> {
        let unavailable = || PropsError::TransportUnavailable {
            rho: st.rho,
            e: st.e,
        };
        let tr = if st.phase == Phase::TwoPhase {
            let sat = &self.sat;
            let th = sat.theta_of_t(st.t);
            let x = st.x.clamp(0.0, 1.0);
            let rho_v = sat.ev(&sat.rho_v, th).0;
            let alpha = (x * st.rho / rho_v).clamp(0.0, 1.0); // void fraction
            Transport {
                mu: 1.0 / (x / sat.lin(&sat.mu_v, th) + (1.0 - x) / sat.lin(&sat.mu_l, th)),
                k: alpha * sat.lin(&sat.k_v, th) + (1.0 - alpha) * sat.lin(&sat.k_l, th),
                cp: x * sat.lin(&sat.cp_v, th) + (1.0 - x) * sat.lin(&sat.cp_l, th),
            }
        } else {
            let (i, t, _) = self.ax.locate(st.rho.log10()).ok_or_else(unavailable)?;
            let (j, u, _) = self.ay.locate(st.e).ok_or_else(unavailable)?;
            Transport {
                mu: bilinear(&self.sp_mu, self.ny, i, j, t, u),
                k: bilinear(&self.sp_k, self.ny, i, j, t, u),
                cp: bilinear(&self.sp_cp, self.ny, i, j, t, u),
            }
        };
        if tr.mu.is_finite() && tr.k.is_finite() && tr.cp.is_finite() {
            Ok(tr)
        } else {
            Err(unavailable())
        }
    }

    // ------------------------------------------------------------------ inverse lookups
    //
    // The secondary inputs of spec 01 §3.1 — (p, h), (p, s), and (p, T) for
    // boundary conditions — are solved on the primary table, so the returned
    // state satisfies the same p(ρ, e) the flux loop uses (ERRATA E-004).

    /// Saturation state at pressure `p`: `(T_sat, ρ_l, ρ_v, h_l, h_v)`; `None` outside triple..critical.
    pub fn saturation_p(&self, p: f64) -> Option<(f64, f64, f64, f64, f64)> {
        let sat = &self.sat;
        let th = sat.theta_of_p(p)?;
        Some((
            sat.t_of_theta(th),
            sat.ev(&sat.rho_l, th).0,
            sat.ev(&sat.rho_v, th).0,
            sat.ev(&sat.h_l, th).0,
            sat.ev(&sat.h_v, th).0,
        ))
    }

    /// Saturation pressure at temperature `t`; `None` outside triple..critical.
    pub fn p_sat(&self, t: f64) -> Option<f64> {
        let sat = &self.sat;
        if !(t >= sat.t_min() && t <= self.meta.t_crit) {
            return None;
        }
        Some(sat.ev(&sat.p, sat.theta_of_t(t)).0)
    }

    /// State at pressure and enthalpy.
    ///
    /// Along `e = h − p/ρ` the table pressure is monotone in ρ with slope `c²`,
    /// so this is a bracketed 1D solve.
    pub fn state_ph(&self, p: f64, h: f64) -> Result<State> {
        let fail = || PropsError::NoConvergence {
            what: format!("{} at p = {p} Pa, h = {h} J/kg", self.meta.fluid),
        };
        let g = |rho: f64| {
            self.lookup(rho, h - p / rho, false)
                .ok()
                .map(|s| (s.p - p, s.c * s.c))
        };
        // densities for which e = h − p/ρ stays on the energy axis
        let (mut lo, mut hi) = self.rho_range();
        let (e_lo, e_hi) = self.e_range();
        if !(h > e_lo && p > 0.0) {
            return Err(fail());
        }
        lo = lo.max(p / (h - e_lo)) * (1.0 + 1e-9);
        if h > e_hi {
            hi = hi.min(p / (h - e_hi));
        }
        hi *= 1.0 - 1e-9;
        if !(lo < hi) {
            return Err(fail());
        }
        // candidates: a geometric scan plus tight clusters around the saturation densities
        const N_SCAN: usize = 192;
        let mut cand: Vec<f64> = (0..=N_SCAN)
            .map(|k| (lo * (hi / lo).powf(k as f64 / N_SCAN as f64)).clamp(lo, hi))
            .collect();
        if let Some((_, rho_l, rho_v, h_l, h_v)) = self.saturation_p(p) {
            let x = ((h - h_l) / (h_v - h_l)).clamp(0.0, 1.0);
            for r in [rho_l, rho_v, 1.0 / ((1.0 - x) / rho_l + x / rho_v)] {
                cand.extend([0.98, 0.999, 1.0, 1.001, 1.02].map(|f| f * r));
            }
        }
        cand.retain(|r| *r >= lo && *r <= hi);
        cand.sort_by(f64::total_cmp);
        let mut prev: Option<(f64, f64)> = None;
        for r in cand {
            let Some((f, _)) = g(r) else { continue };
            if let Some((rp, fp)) = prev {
                if fp < 0.0 && f >= 0.0 {
                    let rho = solve_bracketed(rp, r, &g, p).ok_or_else(fail)?;
                    return self.state(rho, h - p / rho);
                }
            }
            prev = Some((r, f));
        }
        Err(fail())
    }

    /// State at pressure and temperature (single-phase; on the saturation line
    /// `(p, T)` does not define a state).
    pub fn state_pt(&self, p: f64, t: f64) -> Result<State> {
        let sat = &self.sat;
        let mut seeds: Vec<(f64, f64)> = Vec::new();
        // Saturation states as seeds, nudged to the single-phase side of the line:
        // inside the dome p depends on T alone and the (p, T) Jacobian is singular.
        let off = |e: f64| e + 1e-6 * (e.abs() + 1.0e3);
        let sat_liquid_at_t = (t < self.meta.t_crit && t >= sat.t_min()).then(|| {
            let th = sat.theta_of_t(t);
            (sat.ev(&sat.rho_l, th).0, off(sat.ev(&sat.e_l, th).0))
        });
        if let Some(th) = sat.theta_of_p(p) {
            if t < sat.t_of_theta(th) {
                // compressed liquid: start from the saturated liquid at the same temperature
                seeds.extend(sat_liquid_at_t);
                seeds.push((sat.ev(&sat.rho_l, th).0, off(sat.ev(&sat.e_l, th).0)));
            } else {
                seeds.push((sat.ev(&sat.rho_v, th).0, off(sat.ev(&sat.e_v, th).0)));
            }
        }
        seeds.extend(sat_liquid_at_t);
        if let Some(seed) = self.seed_at_rho_t(p / (self.meta.r_specific * t), t) {
            seeds.push(seed);
        }
        seeds.push((self.meta.rho_crit, self.meta.e_crit));
        for f in [0.3, 3.0, 0.03] {
            if let Some(seed) = self.seed_at_rho_t(f * self.meta.rho_crit, t) {
                seeds.push(seed);
            }
        }
        for (rho0, e0) in seeds {
            if let Some((rho, e)) = self.newton2(p, t, Second::Temperature, rho0, e0) {
                if let Ok(st) = self.state(rho, e) {
                    if st.phase != Phase::TwoPhase {
                        return Ok(st);
                    }
                }
            }
        }
        Err(PropsError::NoConvergence {
            what: format!("{} at p = {p} Pa, T = {t} K", self.meta.fluid),
        })
    }

    /// State at pressure and entropy (isentropic restrictions).
    pub fn state_ps(&self, p: f64, s: f64) -> Result<State> {
        let sat = &self.sat;
        let mut seeds: Vec<(f64, f64)> = Vec::new();
        if let Some(th) = sat.theta_of_p(p) {
            let (sl, sv) = (sat.ev(&sat.s_l, th).0, sat.ev(&sat.s_v, th).0);
            let (rl, rv) = (sat.ev(&sat.rho_l, th).0, sat.ev(&sat.rho_v, th).0);
            let (el, ev) = (sat.ev(&sat.e_l, th).0, sat.ev(&sat.e_v, th).0);
            let x = (s - sl) / (sv - sl);
            if (0.0..=1.0).contains(&x) {
                seeds.push((1.0 / ((1.0 - x) / rl + x / rv), el + x * (ev - el)));
            } else {
                // single-phase target: saturated state nudged off the dome
                let (r, e) = if x < 0.0 { (rl, el) } else { (rv, ev) };
                seeds.push((r, e + 1e-6 * (e.abs() + 1.0e3)));
            }
        }
        // ladder of temperatures along the isobar; entropy is monotone in T
        let m = &self.meta;
        let mut best: Option<(f64, (f64, f64))> = None;
        for t in [
            1.02 * m.t_min,
            0.7 * m.t_crit,
            0.95 * m.t_crit,
            1.1 * m.t_crit,
            1.5 * m.t_crit,
            2.5 * m.t_crit,
            5.0 * m.t_crit,
            0.6 * m.t_max,
            0.98 * m.t_max,
        ] {
            if t <= m.t_min || t >= m.t_max {
                continue;
            }
            if let Ok(st) = self.state_pt(p, t) {
                let d = (st.s - s).abs();
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, (st.rho, st.e)));
                }
            }
        }
        seeds.extend(best.map(|b| b.1));
        for (rho0, e0) in seeds {
            if let Some((rho, e)) = self.newton2(p, s, Second::Entropy, rho0, e0) {
                if let Ok(st) = self.state(rho, e) {
                    return Ok(st);
                }
            }
        }
        Err(PropsError::NoConvergence {
            what: format!("{} at p = {p} Pa, s = {s} J/(kg K)", self.meta.fluid),
        })
    }

    /// `(ρ, e)` with the table temperature equal to `t` at density `rho`, by
    /// bisection along the energy axis (T is monotone in e at fixed ρ).
    fn seed_at_rho_t(&self, rho: f64, t: f64) -> Option<(f64, f64)> {
        let (rlo, rhi) = self.rho_range();
        let rho = rho.clamp(rlo * 1.0001, rhi * 0.9999);
        let n = self.ay.n_nodes();
        let temp = |e: f64| self.lookup(rho, e, false).ok().map(|s| s.t);
        let mut prev: Option<(f64, f64)> = None;
        for j in (0..n).step_by(4) {
            let e = self.ay.node(j);
            let Some(tj) = temp(e) else {
                prev = None;
                continue;
            };
            if let Some((e0, t0)) = prev {
                if (t0 - t) * (tj - t) <= 0.0 {
                    let (mut a, mut b) = (e0, e);
                    for _ in 0..40 {
                        let mid = 0.5 * (a + b);
                        match temp(mid) {
                            Some(tm) if tm < t => a = mid,
                            Some(_) => b = mid,
                            None => break,
                        }
                    }
                    return Some((rho, 0.5 * (a + b)));
                }
            }
            prev = Some((e, tj));
        }
        None
    }

    /// Damped Newton in `(ln ρ, e)` for `p_table = p` and a second target.
    fn newton2(
        &self,
        p: f64,
        target: f64,
        second: Second,
        rho0: f64,
        e0: f64,
    ) -> Option<(f64, f64)> {
        let scale = match second {
            Second::Temperature => target,
            Second::Entropy => self.meta.r_specific,
        };
        // residuals and Jacobian with respect to (ln ρ, e)
        let eval = |rho: f64, e: f64| -> Option<([f64; 2], [[f64; 2]; 2])> {
            let st = self.lookup(rho, e, false).ok()?;
            let (b, b_lnrho, b_e) = match second {
                Second::Temperature => (st.t, rho * st.dt_drho, st.dt_de),
                Second::Entropy => (st.s, -st.p / (rho * st.t), 1.0 / st.t),
            };
            // Pressure residual in units of the bulk modulus (≈ a relative density
            // error): well scaled for stiff liquids at low pressure and for gases alike.
            let ps = p.abs() + rho * st.c * st.c;
            Some((
                [(st.p - p) / ps, (b - target) / scale],
                [
                    [rho * st.dp_drho / ps, st.dp_de / ps],
                    [b_lnrho / scale, b_e / scale],
                ],
            ))
        };
        let norm = |r: &[f64; 2]| r[0].abs().max(r[1].abs());
        let (mut y, mut e) = (rho0.ln(), e0);
        let (mut r, mut jac) = eval(y.exp(), e)?;
        for _ in 0..80 {
            if norm(&r) < 1e-14 {
                return Some((y.exp(), e));
            }
            let det = jac[0][0] * jac[1][1] - jac[0][1] * jac[1][0];
            if !(det.abs() > 0.0) {
                return None;
            }
            let dy = (-r[0] * jac[1][1] + r[1] * jac[0][1]) / det;
            let de = (-r[1] * jac[0][0] + r[0] * jac[1][0]) / det;
            let mut lambda = 1.0_f64.min(1.0 / dy.abs().max(1e-300)); // at most a factor e in density per step
            let mut accepted = false;
            for _ in 0..30 {
                if let Some((rn, jn)) = eval((y + lambda * dy).exp(), e + lambda * de) {
                    if norm(&rn) < norm(&r) {
                        y += lambda * dy;
                        e += lambda * de;
                        (r, jac) = (rn, jn);
                        accepted = true;
                        break;
                    }
                }
                lambda *= 0.5;
            }
            if !accepted {
                // stalled at round-off level is still a solution
                return (norm(&r) < 1e-9).then(|| (y.exp(), e));
            }
        }
        (norm(&r) < 1e-9).then(|| (y.exp(), e))
    }
}

#[derive(Clone, Copy)]
enum Second {
    Temperature,
    Entropy,
}

/// Root of a function that increases with ρ inside a bracket `g(a) < 0 ≤ g(b)`.
/// `g` returns `(value, slope)` or `None` where it cannot be evaluated.
/// Safeguarded Newton; `scale` sets the residual tolerance.
fn solve_bracketed(
    mut a: f64,
    mut b: f64,
    g: &dyn Fn(f64) -> Option<(f64, f64)>,
    scale: f64,
) -> Option<f64> {
    let mut rho = 0.5 * (a + b);
    for _ in 0..200 {
        let (f, slope) = match g(rho) {
            Some(v) => v,
            None => {
                // a Newton step into a region without data: retry from the midpoint
                rho = 0.5 * (a + b);
                g(rho)?
            }
        };
        if f < 0.0 {
            a = rho;
        } else {
            b = rho;
        }
        if f.abs() <= 1e-13 * scale.abs() {
            return Some(rho);
        }
        let mut next = rho - f / slope;
        if !(next > a && next < b) {
            next = 0.5 * (a + b);
        }
        if (next - rho).abs() <= 4.0 * f64::EPSILON * rho {
            return Some(next);
        }
        rho = next;
    }
    Some(rho)
}
