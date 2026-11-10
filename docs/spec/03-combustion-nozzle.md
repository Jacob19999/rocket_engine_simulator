# Spec 03 — Combustion and nozzle (`res-thermochem`, reacting L1 domain, `res-axi`)

## 1. Equilibrium thermochemistry tables

`tools/gen_equil_tables.py` (Cantera) produces, per propellant pair:

- **HP table** (design/steady use): inputs `(Z, p, h_reactants)` → `T_c, M_w, γ_s, c_p, c*, μ, k, Pr`, species.
- **TP table** (transient L1 use): inputs `(T, p, Z)` → `e, h, M_w, γ_s, c, μ, k` for equilibrium products.
- Expansion tables: from each HP state, isentropic (`SP`) expansion in **shifting** and **frozen** (composition fixed at throat) modes → `p/p_c`, `T`, `u`, `A/A_t` vs Mach.

Mechanisms: CH4/O2 from GRI-Mech 3.0 or FFCM-1 thermo; RP-1 as `C12H23.4`-type surrogate with heat of formation matched to RP-1 `[VERIFY: use the CEA RP-1 definition]`. Grid: Z from pure oxidizer to pure fuel (so fuel-rich gas generators and ox-rich preburners are covered), p 0.01–40 MPa log-spaced.

Characteristic velocity:
```
c* = p_c A_t / ṁ = √(γ R T_c) / [ γ (2/(γ+1))^((γ+1)/(2(γ−1))) ],     R = R_u/M_w
```

## 2. Ideal nozzle relations (design, checks, L1 thrust post-processing)

```
A/A_t = (1/M) [ (2/(γ+1)) (1 + ((γ−1)/2) M²) ]^((γ+1)/(2(γ−1)))
p/p_c = (1 + ((γ−1)/2) M²)^(−γ/(γ−1))
C_F   = √( (2γ²/(γ−1)) (2/(γ+1))^((γ+1)/(γ−1)) [1 − (p_e/p_c)^((γ−1)/γ)] ) + ε (p_e − p_a)/p_c
F     = η_F C_F p_c A_t          I_sp = F/(ṁ g0)          ṁ = p_c A_t/(η_c* c*_ideal)
```
`η_c*` (combustion efficiency, default 0.97) and `η_F` (nozzle efficiency = λ · η_bl · kinetic factor, default 0.98) are user parameters at L1 and are *computed* at L2.
Thrust in general (from any solver's exit plane): `F = ∫_exit (ρ u_x² + p − p_a) dA`.

Divergence efficiency: cone `λ = (1 + cos α)/2`; bell `λ = ½ [1 + cos((θ_n + θ_e)/2)]`.

### 2.1 Flow separation (L1; L2 computes it directly)
Separation occurs when wall pressure falls to `p_sep`:
```
Schmucker:   p_sep/p_a = (1.88 M_sep − 1)^(−0.64)          (default)
Kalt–Badal:  p_sep/p_a = (2/3) (p_c/p_a)^(−0.2)
Summerfield: p_sep/p_a = 0.35–0.40
```
Algorithm: march the wall pressure `p_w(x)` from the throat; find first station where `p_w ≤ p_sep(M)`. If found before the exit:
```
F = ṁ u_sep + (p_sep − p_a) A_sep + ∫_{A_sep}^{A_e} (p_wall,sep − p_a) dA,     p_wall,sep = 0.95 p_a  [VERIFY]
```
Report separation location and a side-load warning flag.

## 3. Reacting quasi-1D chamber and nozzle (L1)

The chamber and nozzle are a pipe (spec 02 §1) from injector face to nozzle exit with `A(x)` from the contour, extra transported scalars, and injection sources.

**Gas state** `(ρ, ρu, ρE, ρZ, ρY_I, ρc)`:
- `Z` fuel-origin mass fraction of the non-inert gas, `Y_I` inert (purge/pressurant) mass fraction, `c` burned fraction.
- Thermodynamics, with `Z' = Z/(1 − Y_I)`:
  ```
  e = Y_I e_I(T) + (1 − Y_I) [ (1 − c) e_unb(T, Z') + c e_eq(T, p, Z') ]
  p = ρ R_mix T,   R_mix = R_u [ Y_I/W_I + (1 − Y_I)((1 − c)/W_unb(Z') + c/W_eq(T, p, Z')) ]
  ```
  `e_unb` is the frozen ideal mixture of vaporized fuel and oxidizer; `e_eq`, `W_eq` from the TP table. Solve for `T` by Newton with `p` lagged one inner iteration (2–3 iterations suffice).

**Injection and combustion lag.** Each injector branch delivers `ṁ_ox`, `ṁ_f` to a distribution of cells near the face (weights `w_i`, default uniform over the first `L_inj`). Per cell, liquid/unburned pools `m_ub,ox`, `m_ub,f` (no volume):
```
dm_ub,k/dt = w_i ṁ_k − m_ub,k/τ_v            k = ox, fuel
gas sources per cell:  S_ρ = Σ_k m_ub,k/τ_v /V_i
                       S_ρZ = (m_ub,f/τ_v)/V_i
                       S_ρE = Σ_k (m_ub,k/τ_v) h_inj,k /V_i      (injection total enthalpy, liquid reference consistent with tables)
                       S_ρc = 0 (enters unburned)
burning:               S_ρc += ρ (1 − c) (1 − Y_I)/τ_c · ignited(x, t)
```
`τ_v` vaporization time (from spec 05 droplet model or user, default 1 ms), `τ_c` reaction time (default 0.1 ms). `ignited` is true where the igniter is on or `T > T_ign` (default 1000 K). Unburned propellant leaving the nozzle is tracked as a c* loss. Gaseous injection (FFSC) uses `τ_v → 0` (direct source).

**Exit boundary:** static pressure outlet at `p_a` (spec 02 §4). Mesh: ≥ 150 cells, clustered at the throat.

**Thrust:** exit-face momentum + pressure thrust times `λ` (divergence) and a boundary-layer factor `η_bl` (default 0.99); overridden by §2.1 when the criterion triggers (quasi-1D would otherwise place a normal shock in the nozzle).

**Stability (chug).** Linearize the full L1 engine residual about a steady state by finite differences, form `M δU̇ = J δU`, and compute eigenvalues; report modes with positive real part and their frequency. Sweep `τ_v` to map the stability boundary.

**0D chamber check model** (unit tests only): `dp_c/dt = (R T_c/V_c)(ṁ_in − p_c A_t/c*)`.

## 4. Chamber and nozzle contour

Parameters: throat radius `R_t`, contraction ratio `ε_c`, characteristic length `L* = V_c/A_t`, convergence half-angle, `ε`, bell fraction `K`.
- Converging section: cylinder → arc (radius `1.5 R_t` upstream of throat) → throat.
- Bell (Rao parabolic approximation): throat downstream arc radius `0.382 R_t` to inflection point N at angle `θ_n`; quadratic Bézier from N to exit E with end tangents `θ_n`, `θ_e`; length `L_n = K (√ε − 1) R_t / tan 15°`, `K = 0.8` default. `θ_n(ε, K)`, `θ_e(ε, K)` from Rao's charts, tabulated in `data/nozzle/rao_angles.json` `[VERIFY: digitize from Huzel & Huang or Sutton]`.
- Typical `L*` `[VERIFY]`: LOX/RP-1 1.0–1.3 m; LOX/CH4 0.8–1.5 m.

## 5. L2 axisymmetric reacting RANS (`res-axi`)

Coordinates `(x, r)`, velocities `(u, v)`. Conservative form:
```
∂(r U)/∂t + ∂(r (F − F_v))/∂x + ∂(r (G − G_v))/∂r = S

U   = [ρ, ρu, ρv, ρE, ρk, ρω, ρZ, ρZ''²]
F   = [ρu, ρu² + p, ρuv, (ρE + p)u, ρuk, ρuω, ρuZ, ρuZ''²]
G   = [ρv, ρuv, ρv² + p, (ρE + p)v, ρvk, ρvω, ρvZ, ρvZ''²]
F_v = [0, τ_xx, τ_xr, uτ_xx + vτ_xr − q_x, (μ+σ_k μ_t)k_x, (μ+σ_ω μ_t)ω_x, D_eff Z_x, D_eff (Z''²)_x]
G_v = [0, τ_xr, τ_rr, uτ_xr + vτ_rr − q_r, (μ+σ_k μ_t)k_r, (μ+σ_ω μ_t)ω_r, D_eff Z_r, D_eff (Z''²)_r]
S   = [0, 0, p − τ_θθ, 0, r S_k, r S_ω, 0, r S_Z''²]

∇·V  = u_x + v_r + v/r                    μ_eff = μ + μ_t
τ_xx = μ_eff (2u_x − ⅔∇·V)    τ_rr = μ_eff (2v_r − ⅔∇·V)    τ_θθ = μ_eff (2v/r − ⅔∇·V)    τ_xr = μ_eff (u_r + v_x)
q    = −(k + c_p μ_t/Pr_t) ∇T − Σ_k h_k ρ D_eff ∇Y_k,      D_eff = μ/Sc + μ_t/Sc_t
Pr_t = 0.9,  Sc_t = 0.7,  Sc = 0.7
```

### 5.1 Turbulence: k–ω SST (Menter 2003)
```
S_k = P̃_k − β* ρ k ω
S_ω = (α/ν_t) P̃_k − β ρ ω² + 2 (1 − F1) ρ σ_ω2 (1/ω) ∇k·∇ω
P̃_k = min( μ_t S², 10 β* ρ k ω ),   S = √(2 S_ij S_ij)
μ_t = ρ a1 k / max(a1 ω, S F2),   a1 = 0.31
F1 = tanh(arg1⁴),  arg1 = min[ max( √k/(β* ω y), 500 ν/(y² ω) ),  4 ρ σ_ω2 k/(CD_kω y²) ]
CD_kω = max( 2 ρ σ_ω2 (1/ω) ∇k·∇ω, 1e-10 )
F2 = tanh(arg2²),  arg2 = max( 2√k/(β* ω y), 500 ν/(y² ω) )
blend: φ = F1 φ1 + (1 − F1) φ2
set 1: σ_k = 0.85, σ_ω = 0.5,   β = 0.075,  α = 5/9
set 2: σ_k = 1.0,  σ_ω = 0.856, β = 0.0828, α = 0.44
β* = 0.09
wall: k = 0,  ω = 60 ν/(β1 Δy1²);   inflow: turbulence intensity 5%, μ_t/μ = 10
```
`y` = wall distance (precomputed).

### 5.2 Combustion closure
**Default: non-adiabatic steady flamelet with presumed β-PDF.**
```
S_Z''² = 2 (μ_t/Sc_t) |∇Z̃|² − ρ̄ χ̃,     χ̃ = C_χ β* ω Z''²,   C_χ = 2.0
```
`tools/gen_flamelets.py` solves counterflow diffusion flamelets (Cantera) over stoichiometric scalar dissipation `χ_st` (equilibrium limit to quenching) and enthalpy defect `Δh` (0 to the value giving wall temperature), then integrates with a β-PDF in Z. Table: `(Z̃, Z''² normalized, χ_st, Δh)` → `Ỹ_k, T, M_w, c_p, μ, k, γ`. The solver transports total energy; `Δh = h̃ − h_ad(Z̃)` with `h_ad` the adiabatic mixing-line enthalpy; `χ_st` from `χ̃` using the standard error-function profile mapping.

**Option: finite-rate chemistry.** Transport `ρY_k` instead of `Z''²`:
```
ω̇_k = W_k Σ_j (ν''_kj − ν'_kj) q_j,    q_j = k_f,j Π_i [X_i]^ν'_ij − k_r,j Π_i [X_i]^ν''_ij
k_f = A T^b exp(−E_a/(R_u T)),   k_r = k_f/K_c
```
Strang splitting: half step transport, full stiff chemistry sub-step per cell (variable-order BDF or Rosenbrock, tolerance 1e-6), half step transport. Skeletal CH4/O2 mechanism of ≤ 25 species; no validated compact RP-1 mechanism is assumed (use flamelets for RP-1).

**Option: equilibrium** (fast, robust startup field): composition from the HP/TP tables at local `(Z̃, h̃, p)`.

Equation of state: ideal-gas mixture first; PR (spec 01 §3.4) as Phase 8 option.

### 5.3 Discretization
- Structured multi-block, cell-centered finite volume; cell "volumes" and face "areas" include the factor r (per radian).
- Inviscid flux: AUSM⁺-up (spec 02 §2.2 extended to 2D with face-normal velocity), MUSCL on `(p, u, v, T, scalars)` with van Albada.
- Viscous flux: central; face gradients from Green–Gauss on the dual cell.
- Sources: point-implicit for `S_k`, `S_ω` (negative parts) and the axisymmetric term.
- Axis: reflect ghost cells; axis faces have zero area.

### 5.4 Time integration
Steady: implicit LU-SGS with local time step (CFL ramp 1 → 50+):
```
D_i = V_i/Δt_i + ½ Σ_j λ_ij + (implicit source Jacobian diagonal)
λ_ij = κ (|V·n| + c)_ij S_ij + 2 μ_eff,ij S_ij² / (ρ_ij V_i · min(Pr, 1)),    κ = 1.01
forward:   D_i ΔU*_i = −R_i − ½ Σ_{j ∈ L(i)} [ ΔF*_j · n_ij S_ij − λ_ij ΔU*_j ]
backward:  ΔU_i = ΔU*_i − D_i⁻¹ ½ Σ_{j ∈ U(i)} [ ΔF_j · n_ij S_ij − λ_ij ΔU_j ]
ΔF_j = F(U_j + ΔU_j) − F(U_j)
```
Convergence: density residual down 5 orders and thrust, `p_c`, integrated wall heat load each changing < 0.01% over 500 iterations.

Unsteady: dual time stepping, BDF2 in physical time, LU-SGS inner iterations (2 orders residual drop or 30 iterations).

### 5.5 Boundary conditions
| Boundary | Treatment |
|---|---|
| Injector face | Mass-flux inlet: per-ring `ṁ''`, `Z`, total enthalpy from spec 05 (or uniform); pressure extrapolated |
| Film-cooling slot | Mass-flux inlet at wall-adjacent faces |
| Walls | No-slip; isothermal `T_w(x)` from CHT, or adiabatic; `q_w = −k ∂T/∂n` exported |
| Axis | Symmetry |
| Nozzle exit / far field | Domain extends ≥ 10 exit radii downstream and ≥ 5 radially; characteristic far-field at `p_a, T_a`; small co-flow (M = 0.01) at vacuum-like cases uses supersonic extrapolation at the exit plane instead |

### 5.6 Mesh requirements
Baseline 400 × 120 (chamber + nozzle) plus plume block; first cell `y⁺ ≤ 1`, growth ≤ 1.2; three-level refinement study with GCI (spec 08 §1.4) required for any published result.

### 5.7 Outputs
Fields (all variables + Mach, species), wall distributions `q_w(x)`, `p_w(x)`, `T_aw` estimate, thrust, `I_sp`, `c*` efficiency vs equilibrium, separation location, boundary-layer displacement thickness at exit.

## 6. Lagrangian spray (L2, liquid injection)

Parcels with drag and evaporation, two-way coupled through source terms:
```
m_d du_d/dt = ½ ρ_g C_D A_d |u_g − u_d| (u_g − u_d)
C_D = (24/Re_d)(1 + 0.15 Re_d^0.687)  for Re_d < 1000,  else 0.44
dm_d/dt = −π d ρ_g D Sh* ln(1 + B_M)                    (Abramzon–Sirignano)
m_d c_l dT_d/dt = π d k_g Nu* ln(1 + B_T)/B_T (T_g − T_d) − (−dm_d/dt) L_v
```
`B_M = (Y_s − Y_∞)/(1 − Y_s)`; `Sh*`, `Nu*` the film-corrected values of `2 + 0.6 Re^½ Sc^⅓`. Vapor enters the gas as a source in `ρ`, `ρZ` (fuel) or as oxidizer, with momentum and energy sources. At supercritical chamber pressure for a propellant, skip parcels and inject as dense gas.

## 7. Bartz (L1 hot-gas heat transfer and L2 sanity check)
```
h_g = [ 0.026/D_t^0.2 · (μ^0.2 c_p/Pr^0.6)_0 · (p_c/c*)^0.8 · (D_t/r_c)^0.1 ] (A_t/A)^0.9 σ
σ   = [ ½ (T_wg/T_c)(1 + ((γ−1)/2) M²) + ½ ]^(−0.68) [ 1 + ((γ−1)/2) M² ]^(−0.12)
T_aw = T_c [1 + r ((γ−1)/2) M²] / [1 + ((γ−1)/2) M²],    r = Pr^(1/3)
q   = h_g (T_aw − T_wg)
```
SI throughout (no g conversion factor); subscript 0 = chamber stagnation properties; `r_c` = throat wall curvature radius. Film cooling at L1: replace `T_aw` by a film-effectiveness blend `T_aw,f = T_aw − η_film (T_aw − T_film)` with `η_film(x)` from a user table.
