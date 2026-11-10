# Spec 06 — Turbomachinery design and models (`res-turbo`)

Pipeline: requirements → meanline design → geometry → off-design maps → L1 branch element. Throughflow, rotordynamics and L3 CFD refine the maps later (Phase 9).

Angle convention: blade/flow angles `β` (relative) and `α` (absolute) are measured **from the tangential direction**. `U` blade speed, `c` absolute velocity, `w` relative velocity, subscripts `m` meridional, `u` tangential; station 1 = rotor inlet, 2 = rotor outlet.

## 1. Pumps

### 1.1 Requirements and similarity
```
head            H = Δp_t/(ρ g0)
specific speed  N_s  = ω √Q / (g0 H)^(3/4)                 (dimensionless, per stage)
specific diam.  D_s  = D_2 (g0 H)^(1/4) / √Q
suction sp. sp. N_ss = ω √Q / (g0 NPSH_r)^(3/4)
power           P = ṁ g0 H/η,        torque τ = P/ω
NPSH_available  = (p_t,in − p_sat(T_in))/(ρ g0)
```
Design choices: shaft speed limited by `N_ss` (inducer capability, default ≤ 25 in the dimensionless form above ≈ 68 000 US units `[VERIFY]`), tip speed limit by material (`U_2 ≤ 550 m/s` Ti/Inconel class for dense propellants `[VERIFY]`), stage count so each stage has `0.2 ≲ N_s ≲ 1.5`. Initial `D_s` and efficiency estimate from a Cordier/Balje fit stored in `data/turbo/cordier.json` `[VERIFY]`.

### 1.2 Inducer
```
flow coefficient    φ_1 = c_m1/U_1,tip         (design 0.07–0.10)
NPSH_r = λ_c c_m1²/(2 g0) + λ_w w_1,tip²/(2 g0),    λ_c ≈ 1.1–1.3,  λ_w ≈ 0.03–0.06 (inducers)   [VERIFY: Gülich]
inlet tip blade angle  β_1b,tip = atan(φ_1) + incidence (2–4°)
head coefficient    ψ_ind = g0 H_ind/U_tip² ≈ 0.06–0.15
```
Inducer head must cover the impeller's `NPSH_r` with margin ≥ 1.3.

### 1.3 Impeller meanline
```
Euler:      g0 H_th = U_2 c_u2 − U_1 c_u1
continuity: c_m2 = Q (1 + leakage fraction) / (π D_2 b_2 B_2),   B_2 = blockage (0.85–0.95)
slip (Wiesner):  σ = 1 − √(sin β_2b) / Z^0.7
                 valid for r_1/r_2 ≤ ε_lim = exp(−8.16 sin β_2b / Z); beyond it multiply by [1 − ((r_1/r_2 − ε_lim)/(1 − ε_lim))³]
outlet:     c_u2 = σ U_2 − c_m2 / tan β_2b
coefficients: ψ = g0 H/U_2²,   φ_2 = c_m2/U_2
```
Design unknowns: `D_2, b_2, β_2b, Z, D_1h, D_1t, β_1b`. Solve for `D_2` such that `H = η_h H_th`.

### 1.4 Loss model (enthalpy losses per unit mass; `η_h = 1 − ΣΔh_loss/(g0 H_th)`)
```
incidence:        Δh_inc = f_inc (w_u1 − w_u1,opt)²/2,              f_inc = 0.5–0.7
skin friction:    Δh_sf  = 2 C_f (L_b/D_hyd) w̄²,                    w̄ = (w_1 + w_2)/2, C_f from Churchill f/4
blade loading:    Δh_bl  = 0.05 D_f² U_2²,                          D_f = 1 − w_2/w_1 + 0.75 (g0 H_th/U_2²)/[(w_1/w_2)((Z/π)(1 − D_1t/D_2) + 2 D_1t/D_2)]
mixing/wake:      optional; take the Johnston–Dean form from the cited sources                    [VERIFY]
diffuser/volute:  Δh_vol = K_vol c_2²/2,                            K_vol = 0.2–0.4 at design; add incidence term off-design
```
Parasitic (add to shaft power, not head):
```
disk friction:    P_df = ½ C_m ρ ω³ r_2⁵ (both sides),   C_m = 0.0102 (s/r_2)^0.1 / Re^0.2,  Re = ρ ω r_2²/μ     (Daily & Nece regime IV)
leakage:          Q_L from the liquid restriction law across wear-ring clearance; η_v = Q/(Q + Q_L)
mechanical:       bearings and seals, τ_mech = c_0 + c_1 ω
```
Overall `η = η_h η_v · P_hyd/(P_hyd + P_df + P_mech)`. Loss coefficients are the Coppage/Jansen/Oh et al. family `[VERIFY each against Gülich, "Centrifugal Pumps" and Oh, Yoon & Chung 1997]`; all coefficients live in `data/turbo/loss_models.json`.

### 1.5 Off-design map and cavitation
Evaluate the meanline at fixed geometry over a grid of `(Q, ω)` → `H, τ, η, NPSH_r`. Store non-dimensionally `ψ(φ), η(φ)` plus Reynolds correction. Checks: affinity laws `Q ∝ ω`, `H ∝ ω²`, `P ∝ ω³` hold to within the Reynolds correction.

Cavitation head breakdown: `H = H_nc · g(NPSH_a/NPSH_r)`, `g = 1` above 1.0, falling to 0.97 at ratio 1.0 (3% definition) and to 0 at ratio 0.6 by a smooth cubic `[VERIFY shape]`.

Start-up (zero and low speed, reverse flow not required): extend the map with Suter variables
```
θ = atan2(v, α_n),   WH(θ) = h/(α_n² + v²),   WB(θ) = b/(α_n² + v²)
h = H/H_R,  v = Q/Q_R,  α_n = ω/ω_R,  b = τ/τ_R
```
using the meanline for the first quadrant and a locked-rotor loss `Δp = K_lr ρ u²/2` at `ω = 0`.

### 1.6 L1 element
Branch with inertance (spec 02 §4):
```
(L/A)_pump dṁ/dt = p_a − p_b + ρ g0 H(Q, ω, NPSH_a)
h_t,b = h_t,a + g0 H/η                (all losses heat the fluid)
τ_pump = ṁ g0 H/(η ω)   (from the WB curve near ω = 0)
```

## 2. Turbines

### 2.1 Basics
```
isentropic drop   Δh_s = c_p T_t,in [1 − (p_out/p_t,in)^((γ−1)/γ)]        (real-gas: h_t,in − h(p_out, s_in))
spouting velocity C_0 = √(2 Δh_s)
velocity ratio    ν = U_m/C_0
power             P = η_ts ṁ Δh_s,      τ = P/ω
mass flow         nozzle throat by the gas restriction law (spec 02 §4.2) with C_d A_noz; usually choked for GG turbines
```

### 2.2 Impulse stage (gas-generator cycle: high pressure ratio, low flow, often partial admission)
```
nozzle exit       c_1 = φ_n C_0 (stage reaction ≈ 0),    φ_n = 0.92–0.96
rotor             w_2 = ψ_r w_1,                          ψ_r = 0.80–0.90 (function of turning, Mach)
blading efficiency  η_u = 2 ν (φ_n cos α_1 − ν)(1 + ψ_r cos β_2/cos β_1)
optimum           ν_opt = φ_n cos α_1 / 2
two-row velocity-compounded option: ν_opt ≈ φ_n cos α_1 / 4
```
Additional losses subtracted from `η_u`: partial admission (windage + sector end losses, function of admission arc `e`), disk friction (as §1.4 with gas density), tip leakage, exit kinetic energy (total-to-static). Models from NASA SP-8110 and Aungier `[VERIFY]`.

### 2.3 Reaction stage (FFSC: low pressure ratio, full admission, very high flow)
```
stage loading   ψ_t = Δh_0/U²          flow coefficient φ_t = c_x/U         reaction R = Δh_rotor/Δh_stage
work            Δh_0 = U (c_u1 − c_u2)   (axial; c_u signed)
efficiency      from loss coefficients Y = Y_profile + Y_secondary + Y_tip + Y_TE   (Kacker–Okapuu)   [VERIFY]
                η_tt = 1/(1 + (ζ_N c_1² + ζ_R w_2²)/(2 Δh_0))
```
Preliminary efficiency from a digitized Smith chart `η(φ_t, ψ_t)` in `data/turbo/smith.json` `[VERIFY]`.

### 2.4 Map and L1 element
Map: `ṁ √T_t,in / p_t,in` and `η_ts` vs pressure ratio and `ν`. L1 branch: mass flow from map (or nozzle law), outlet `h_t,b = h_t,a − η_ts Δh_s`, torque `τ = ṁ η_ts Δh_s/ω`. Below 5% of design speed compute torque directly from the velocity triangles, `τ = ṁ r_m (c_u1 − c_u2)` (c_u signed), which stays finite at `ω = 0` (stall torque).

## 3. Shaft and rotor

```
I dω/dt = Σ τ_turbine − Σ τ_pump − τ_mech(ω)
```
One Shaft per mechanically connected group (GG single-shaft: one turbine, two pumps; FFSC: two independent shafts). `I` from generated geometry (disks, shaft, entrained fluid factor 1.0–1.3).

Spin-start: a gas restriction feeding the turbine from a start bottle (He/N2) is an ordinary graph element.

Axial thrust: sum of pressure × area over shroud/hub faces with a linear radial pressure model in side cavities (`p(r) = p_2 − ½ ρ (K ω)² (r_2² − r²)`, `K = 0.5`), plus momentum terms; report net bearing load and balance-piston requirement.

Rotordynamic screening (Phase 9): Timoshenko beam finite elements with lumped disks and bearing stiffness/damping:
```
M q̈ + (C + Ω G) q̇ + K q = 0
```
Campbell diagram; flag critical speeds within ±20% of any operating speed.

## 4. Geometry generation

- Meridional channel: hub/shroud Bézier curves through the meanline stations.
- Blade camber surface from an angle distribution `β(m)` along the meridional coordinate `m`:
  ```
  dθ/dm = 1/(r tan β(m))
  ```
  `β(m)` cubic between `β_1b` and `β_2b` (per span for inducers: free-vortex or constant-pitch helix `tan β(r) = (r_tip/r) tan β_tip`).
- Thickness distribution, splitter blades, volute (constant-velocity scroll: area ∝ wrap angle).
- Turbine: nozzle (convergent or C–D for supersonic), bucket profiles from circular-arc/parabolic camber.
- Export: viewer meshes; single-passage structured grid description for L3.

## 5. Throughflow (Phase 9)
Streamline-curvature solution of radial equilibrium on the meridional plane with the §1.4/§2 loss models distributed spanwise. Implement per Aungier, "Centrifugal Compressors"/"Turbine Aerodynamics"; write the detailed spec as `docs/spec/06b-throughflow.md` before coding.
