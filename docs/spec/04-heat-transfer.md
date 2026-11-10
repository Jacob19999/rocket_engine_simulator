# Spec 04 — Wall heat transfer and regenerative cooling (`res-cht`)

Three coupled parts: hot-gas side (from spec 03), solid wall, coolant. Two levels.

## 1. L1 "CHT-lite": station model

The chamber/nozzle wall is divided into N axial stations (same as the quasi-1D gas cells). Per station, radial thermal nodes through the hot wall (default 3) plus one node for the rib/outer jacket.

Channel geometry per station: number of channels `N_ch`, width `w`, height `h_ch`, rib thickness `δ_r = 2πR_wall/N_ch − w`, hot-wall thickness `t_w`, jacket thickness.

```
Hot-gas side:      q_g = h_g (T_aw − T_wg)                                  (Bartz, spec 03 §7)
Wall node j:       ρ c_p V_j dT_j/dt = (k A/Δr)_{j−½}(T_{j−1} − T_j) − (k A/Δr)_{j+½}(T_j − T_{j+1})
                   with cylindrical areas A = 2π r Δx and k = k(T) at the face (harmonic mean)
Axial conduction:  included between neighboring stations (same form)
Coolant side:      q_c = h_c,eff (T_wc − T_b)
Fin efficiency:    η_f = tanh(m h_ch)/(m h_ch),     m = √(2 h_c/(k_rib δ_r))
                   h_c,eff = h_c (w + 2 η_f h_ch)/(w + δ_r)                 (referred to hot-wall area)
Steady check:      q = (T_aw − T_b) / (1/h_g + t_w/k + 1/h_c,eff)
```
The coolant is an L1 pipe (spec 02) with `A = N_ch w h_ch`, `D_h = 2 w h_ch/(w + h_ch)`, heated by `q_c`; its pressure drop and enthalpy rise feed back into the cycle. Flow direction and pass layout (single pass, counter-flow from a manifold at a given area ratio, tube-wall dump for nozzle extension) are graph connections.

Radiation-cooled sections (nozzle extensions): `q_rad = ε σ_SB (T_w⁴ − T_∞⁴)` on the outer surface, no coolant.

## 2. L2: 3D transient conduction on a channel sector

Domain: half of one channel period (symmetry planes at channel mid-plane and rib mid-plane), swept along the contour: hot wall, rib, close-out jacket. Structured hex mesh (spec 08 §1.3).

```
ρ c_p(T) ∂T/∂t = ∇·(k(T) ∇T)
```
- Finite volume, 2nd-order central, non-orthogonal correction for the swept mesh.
- Time: backward Euler (BDF2 optional); Newton on `k(T)`, `c_p(T)` (1–3 iterations); linear solve by preconditioned CG (IC(0); AMG optional).
- Boundaries: hot-gas surface (Robin from gas solver, §4), channel walls (Robin with local `h_c`, `T_b` from the 1D coolant; `h_c` varies around the perimeter only through the local wall temperature property ratio), outer surface (adiabatic, natural convection or radiation), symmetry planes (zero flux).
- Multi-material: liner (Cu alloy) + close-out (Ni/steel) with perfect contact or a contact resistance.

Outputs: `T(x, r, θ, t)`, hot-wall peak temperature per station, heat load per channel, margin to material limit.

## 3. Coolant-side correlations

Base (select per fluid; all evaluated with real-fluid properties, spec 01):
```
Gnielinski:    Nu = (f/8)(Re − 1000) Pr / (1 + 12.7 √(f/8)(Pr^(2/3) − 1))
Sieder–Tate:   Nu = 0.027 Re^0.8 Pr^(1/3) (μ_b/μ_w)^0.14                     (RP-1 default)
Dittus–Boelter: Nu = 0.023 Re^0.8 Pr^0.4
Jackson (supercritical, CH4/H2 default):
               Nu = 0.0183 Re_b^0.82 Pr_b^0.5 (ρ_w/ρ_b)^0.3 (c̄_p/c_p,b)^n,   c̄_p = (h_w − h_b)/(T_w − T_b)
               n = 0.4 for T_b < T_w < T_pc or 1.2 T_pc < T_b < T_w
               n = 0.4 + 0.2 (T_w/T_pc − 1) for T_b < T_pc < T_w
               n = 0.4 + 0.2 (T_w/T_pc − 1)[1 − 5 (T_b/T_pc − 1)] for T_pc < T_b < 1.2 T_pc and T_b < T_w    [VERIFY]
```
`T_pc` pseudo-critical temperature at local pressure.

Multipliers:
- Curvature (throat region): `ψ_c = [Re (D_h/(2 R_curv))²]^(±0.05)`, `+` concave (heated wall on outside of the bend), `−` convex.
- Roughness: `ψ_r = (f_rough/f_smooth)^n`, default `n = 0.5`, capped at 3 `[VERIFY]` (important for additively manufactured channels).
- Entrance: `ψ_e = 1 + (D_h/x)^0.7` near the inlet manifold `[VERIFY]`.

Limits flagged in results (not enforced):
- RP-1 coking: coolant-side wall temperature above `T_coke` (default 600 K `[VERIFY]`).
- Bulk boiling / subcritical operation: `p < p_crit` with `T_wc > T_sat` → flag nucleate boiling, report margin to critical heat flux (user-supplied CHF).
- Methane heat-transfer deterioration: flag when `T_b < T_pc < T_w` and `q/G` exceeds a user threshold.

## 4. Coupling

Partitioned, with a Robin condition on the gas–solid interface for stability:
```
gas solver receives  T_w(x)                      (Dirichlet)
solid receives       q = h_ref (T_ref − T_w),    h_ref = q_g/(T_aw − T_w,old),  T_ref = T_aw
```
- L1↔L1: fully implicit inside the global L1 system (wall nodes are L1 states).
- L2 gas ↔ solid, steady: iterate gas → solid → gas until `max|ΔT_w| < 1 K` and integrated heat load change < 0.2%; Aitken relaxation (spec 07 §2).
- L2 transient: gas is quasi-steady relative to the wall (gas time scale ms, wall time scale s). Solid and coolant advance in time; `h_ref(x)`, `T_aw(x)` are interpolated from the gas operating-point database (ROM, spec 07 §4) at the current `(p_c, O/F, p_a)`.

## 5. Materials database (`data/materials/*.json`)

Temperature-dependent tables `k(T)`, `c_p(T)`, `ρ`, `E(T)`, `α(T)`, `σ_y(T)`, max service temperature, emissivity. Seed entries, all `[VERIFY]` and to be replaced by sourced tables:

| Material | k (W/m·K) | ρ (kg/m³) | c_p (J/kg·K) | T_max (K) | Use |
|---|---|---|---|---|---|
| CuCrZr (C18150) | ~320 | 8900 | 385 | ~800 | liner |
| GRCop-42 | ~340 | 8800 | 390 | ~1000 | liner (AM) |
| NARloy-Z | ~295 | 9130 | 373 | ~810 | liner |
| Inconel 718 | 11 (300 K) → 22 (900 K) | 8190 | 435 | ~980 | jacket, tubes |
| 304L stainless | 15 → 22 | 7900 | 500 | ~900 | jacket |
| C-103 niobium | ~42 | 8850 | 340 | ~1650 (coated) | radiation-cooled extension |

## 6. Wall structural screening (stretch, after Phase 5)

Per station, hot-wall ligament between ribs:
```
thermal stress:   σ_T = E α q t_w / (2 (1 − ν) k)
pressure bending: σ_p = ½ (p_coolant − p_gas) (w/t_w)²
```
Compare `σ_T + σ_p` to `σ_y(T_wall)`; report margin. Low-cycle fatigue/thermal-ratchet life needs elastic–plastic FEM and is out of scope for v1.
