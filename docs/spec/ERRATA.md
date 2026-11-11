# Errata and recorded deviations

PLAN §5 rule 1: where the implementation differs from the specification, or
the specification is silent, the difference is recorded here with its
justification before the code deviates. Entries are numbered and never reused.

---

## E-001 — RP-1 reference density (spec 01 §3.1, `[VERIFY]`)

**Spec:** "density scaled to RP-1 (`ρ ≈ 810 kg/m³` at 288 K `[VERIFY]`)".

**Checked against:** Magee et al., *Thermophysical Properties Measurements and
Models for Rocket Propellant RP-1: Phase I*, NISTIR 6646 (NIST, 2007), Table 8
(Archimedes sinker, ±0.10 %, original sample):

| T (°C) | p (kPa) | ρ (kg/m³) |
|---|---|---|
| 2.90 | 83.59 | 813.2 |
| 23.32 | 83.69 | 799.0 |
| 25.07 | 83.1 | 798.0 |
| 43.1 | 83.1 | 785.0 |

Linear interpolation gives 804.8 kg/m³ at 288.15 K (807.1 kg/m³ for the
ultra-low-sulfur sample, Table 9). The spec's 810 is about 0.6 % high.

**Implemented:** the surrogate is anchored to the measured point
799.04 kg/m³ at 296.469 K, 83.69 kPa (`data/fluids/rp1_surrogate.json`, with
the citation). "Density scaled" is implemented as a molar-mass scaling of the
n-dodecane EOS (`ρ' = kρ`, all mass-specific quantities divided by `k`,
`k = 1.0697`), which keeps `de = T ds − p dv` exact; scaling density alone
would not.

## E-002 — Interpolation next to the saturation line (spec 01 §3.1)

**Spec:** "bicubic Hermite … in single-phase regions; inside the dome and
within two cells of the saturation line use bilinear to avoid overshoot."

**Problem:** subcooled liquid at ordinary feed pressures lies within two cells
of the saturation line in `(ρ, e)`. There `(∂p/∂ρ)_e ≈ c² ≈ 10⁶ Pa per kg/m³`,
so the bilinear error is `h²/8 · ∂²p/∂X²` ≈ 1 MPa on the default grid — the
0.1 % criterion cannot be met in exactly the states the feed system runs at.
Bilinear data also makes `c` (from derivatives) piecewise constant, which
cannot meet 0.5 % in the dome.

**Implemented:** two sheets on one grid. The single-phase sheet is the
Helmholtz EOS continued two nodes into the dome (metastable states, evaluated
directly at `(ρ, T(ρ,e))`); the dome sheet is the HEM mixture continued two
nodes outside it with the same analytic relations (`x < 0` or `x > 1`). A
query chooses its sheet from `e < e_dome(ρ)` and is interpolated with bicubic
Hermite everywhere. Neither sheet has a kink at the line, so there is no
overshoot to avoid. Measured accuracy: `docs/vv/phase0.md`.

Two-phase states within `θ = √(1 − T/T_c) < 0.06` of the critical point
(`T` within 0.36 % of `T_c`), and cells touching the triple-point isotherm,
are solved directly on the saturation line (a bracketed 1D Newton solve)
instead of interpolated; this is the only iterative path in a `(ρ, e)` lookup.

## E-003 — Transport properties and `c_p` in the dome (spec 01 §3.1, gap)

**Spec:** lists `μ, k, c_p` as table outputs but gives no two-phase closure.

**Implemented:** McAdams viscosity `1/μ = x/μ_v + (1−x)/μ_l`, void-fraction
weighted conductivity `k = α k_v + (1−α) k_l`, and mass-weighted `c_p` of the
saturated phases. These are conventional HEM closures, exposed through
`FluidTable::transport`; they should be confirmed or replaced when two-phase
heat transfer is implemented (Phase 5).

## E-004 — Secondary `(p,h)` and `(p,s)` tables (spec 01 §3.1)

**Spec:** separate secondary tables `(p,h) → ρ, T, s, x` and `(p,s) → h, ρ`.

**Problem:** an independently interpolated secondary table disagrees with the
primary `(ρ, e)` table at its own interpolation error (~10⁻⁴). A boundary
condition built from it would inject states whose `p(ρ, e)` differs from the
flux loop's, which is incompatible with the 1e-8 conservation requirement
(PLAN §5 rule 4).

**Implemented:** `state_ph`, `state_ps` and `state_pt` solve on the primary
table, so the returned state satisfies it exactly; the saturation line
(`T_sat(p)`, `ρ_l`, `ρ_v`, `h_l`, `h_v`) is tabulated as specified and supplies
the starting points. `(p,h)` is a bracketed 1D solve (table pressure is
monotone in ρ along `e = h − p/ρ`, with slope `c²`); `(p,T)` and `(p,s)` are
damped 2D Newton. These are not in the flux loop. Round trips are tested on
10⁴ states per fluid with no failures (`inverse_lookups_round_trip`).

## E-005 — Table grid (spec 01 §3.1)

**Spec:** "Grid default 400 × 400, refined near the critical point."

**Implemented:** piecewise-uniform axes (still a rectangular grid, O(1)
lookup): density in three segments — gas, critical region `ρ_c/3 … 2ρ_c`,
liquid `ρ > 2ρ_c` — with 150 + 240 + 240 cells, and energy in up to four
segments with 600 cells, the densest covering the cold liquid. Total
631 × 601 nodes, 64 MB per fluid.

**Why:** with 400 × 400 the worst single-phase pressure error for oxygen was
5.8 % (70 Pa on 1.2 kPa, liquid at 58 K). The reference EOS has large
high-order derivatives in cold dense liquid; the error fell to 4.7·10⁻⁴ only
after refining the cold-liquid energy spacing and taking the cross derivative
`∂²p/∂ρ∂e` analytically from CoolProp rather than by finite differences on the
grid.

## E-006 — Critical points (spec 01 §3.1, `[VERIFY]`)

The spec's values are the published critical parameters, which each reference
EOS uses as reducing parameters. Against CoolProp 8.0.0 the temperatures
(`T_reducing`) agree to better than 0.01 % and the critical pressures to
better than 0.1 % for O2, CH4 and N2 (tested in
`critical_points_match_the_spec`); n-dodecane reads 658.1 K / 1.8176 MPa
against the spec's 658.1 K / 1.817 MPa. The table itself uses the critical point
*of the EOS* as located by CoolProp, which for oxygen (Schmidt & Wagner) is
154.599 K / 5.0464 MPa / 426.9 kg/m³ rather than the published
154.581 K / 5.043 MPa / 436.1 kg/m³. The dome tip must be where the EOS puts
it or the two sheets would not join. Values and citations are stored in
`data/fluids/index.json` and in each table header.

## E-007 — Table range details (spec 01 §3.1)

* The dome below `p_min = 1 kPa` is out of range like any other state (for
  oxygen, two-phase states colder than about 62 K).
* The range limits carry a relative slack of 1e-6 (`RANGE_TOL`) so that a
  state generated exactly on a limit is not rejected by interpolation error.
* Above each EOS's own validity limit (CH4 625 K, n-dodecane 700 K) the table
  holds the EOS extrapolated to 1000 K as the spec's range requires; the limit
  is recorded in the table header (`eos_T_max`).
* H2 is CoolProp "Hydrogen" (normal hydrogen), not parahydrogen.
* Phase labels outside the dome: liquid if `T < T_c` and `ρ > ρ_c`
  (`x = −1`); otherwise gas or supercritical (`x = 2`).

## E-008 — `Cap` component (spec 01 §2)

The validation rule says every port is connected "exactly once (or to
Ambient/cap)" but the component table has no cap. A `Cap` type (one fluid
port, wall boundary of spec 02 §4) is added so that unused ports are closed
explicitly.

## E-009 — Atmosphere above 84.852 km (spec 01 §4)

The 1976 standard's lower-atmosphere layers end at 84.852 km geopotential
(86 km geometric). The spec says "geopotential altitude" and "above 86 km use
`p = 0`". Implemented: the last layer (−2.0 K/km) is continued to 86 km
geopotential and the pressure is zero above that. The difference affects
pressures below 0.4 Pa.

## E-010 — "Lossless" round trip of `engine.json` (PLAN §6 Phase 0)

Implemented and tested as: parse → serialize → parse is the identity; the
serialized text is a fixed point; and the output is the same JSON document as
the input with numbers compared by value (`2` and `2.0` are the same number —
typed `f64` fields are written with a decimal point). Unknown keys at every
level, raw parameter objects and key order are preserved. Optional members
that the input omits (`level`, `params`) are written with their defaults.

---

# Phase 1 — L1 flow network (`res-net1d`, `res-valve`)

## E-011 — Hydrostatic reconstruction of the pressure (spec 02 §2.1, V2)

**Spec:** MUSCL on `(ρ, u, e)`; `p, c, H` from the table at the face states;
the `p_i ΔA` term makes a fluid at rest with *uniform* p exactly steady.

**Problem:** V2 requires a fluid at rest with a *hydrostatic* gradient to stay
at rest to 10⁻¹⁰ m/s. With `p_L = p(ρ_L, e_L)` the face pressures of a
discrete hydrostatic state differ from side to side by the curvature of
`p(x)`, the AUSM⁺-up pressure-diffusion term turns that into a mass flux,
and a wall face sees the cell pressure instead of the hydrostatically
extrapolated one (an acceleration of g/2 in the end cell).

**Implemented:** the pressure is reconstructed as its deviation from a local
discrete hydrostatic balance, `p' = p − p_eq` with
`p_eq,i+1 − p_eq,i = −g (ρ_i Δx/2 + ρ_{i+1} Δx/2)`, `g = a_b sin θ`.
Only differences of `p'` are needed, so the stencil stays local:
`d_{i+½} = p_{i+1} − p_i + g (ρ_i + ρ_{i+1}) Δx/2`, slope `s_i` from the
limiter, and `p_L,i+½ = p_i − g ρ_i Δx/2 + s_i/2`. ρ, u, e are reconstructed
as specified and give `c` and `H = e + p/ρ + u²/2` at the face. The gravity
source is `−g ρ_i (Δx/2)(A_{i−½} + A_{i+½})` with the trapezoidal cell
volume, so the momentum balance of the discrete equilibrium vanishes
identically; boundary ghost states are defined at the face. With `g = 0`
this is MUSCL on p, which also avoids the pressure oscillation at contact
discontinuities named as a known issue in §2.1. Result: V2 max |u| ≤ 5·10⁻¹²
m/s over 10⁴ steps.

## E-012 — Cut-off Mach number in explicit runs (spec 02 §2.2)

**Spec:** `M_∞` default 0.01, configurable per pipe.

**Problem:** with `M_o = M_∞ = 0.01`, `f_a ≈ 0.02` and the pressure-diffusion
term of `M½` acts as a mass diffusion with coefficient `D ≈ K_p c Δx / f_a`.
SSP-RK3 is stable only for `D Δt/Δx² ≲ 0.6`, i.e. `Δt ≲ 0.6 f_a Δx/(K_p c)
≈ 0.05 Δx/c`, ten times below the specified CFL 0.5. The low-Mach scaling is
a steady-state preconditioning.

**Implemented:** explicit (time-accurate) evaluations use `M_∞ = 1`
(`f_a = 1`, plain AUSM⁺-up, `CUTOFF_MACH_EXPLICIT`); implicit steps and the
steady solver use the pipe's `cutoff_mach` (default 0.01).

## E-013 — Pipe ends attached to branches (spec 02 §4, gap)

**Spec:** branches sit "between two junctions or pipe ends", but the pipe-end
boundary condition for a branch is not given.

**Implemented:** the branch flow is imposed at the face: mass `ṁ`, energy
`ṁ H_upstream`, momentum `ṁ u_face + p_face A` with `u_face = ṁ/(ρ A)` and
the face pressure from the outgoing acoustic characteristic,
`p_face = p_s + ρc (u_out,cell − u_out,face)` (`p_s` the hydrostatically
extrapolated cell pressure). The branch sees `p_a = p_a0 − Z_a ṁ` with
`Z = c/A`. A closed branch is then an exact wall with the Joukowsky response
(V4). The same imposed flux is used for the mass-flow inlet, so that the
prescribed flow enters exactly (the spec's ghost-cell form would not
conserve it).

## E-014 — Branch flow in explicit stages (spec 02 §3–§4, gap)

The inertance equation `(L/A) dṁ/dt = Δp − R ṁ|ṁ|` is stiff for small
openings. Inside each SSP-RK3 Euler stage it is advanced by an exact implicit
Euler step (a quadratic in `ṁ`) with the stage's resistance `R`, impedances
`Z` and node compliances `∂p/∂m` held; the compliance term acts on the change
of the branch flow only, since the node pressures are frozen at the stage
start. Both sides of the branch use the stage-start `ṁ`, so the stage stays
conservative. Like any point-implicit relaxation term inside an explicit
Runge–Kutta method it is first order in the coupling; with pipe CFL steps
the lag is negligible, and without pipes (V5) `dt_max` bounds the step.

## E-015 — Quasi-steady branch resistance and inertance (spec 02 §4)

`Δp_loss = R ṁ|ṁ|` with `R = Δp/ṁ_law(p_a, p_b)²` from the restriction law,
so the steady flow is exactly the law's (also when choked). Below
`Δp = 10⁻⁶ p_up` the small-Δp limit `R = 1/(2ρ C_dA²)` (common to all laws)
is used. Default `(L/A)_eff = 2d/A` with `A = C_dA_max/0.7` and `d` its
diameter; configurable as `inertance`.

## E-016 — Law selection and the gas law for real fluids (spec 02 §4, §6.1)

"Within 5 % of saturation": a liquid with `p − p_sat(T) < 0.05 p`, a vapour
with `T < 1.05 T_sat(p)`. Supercritical and two-phase upstream states use
HEM. A single-phase gas from a property table uses law 2 with the local
isentropic exponent `κ = ρc²/p` and `RT = p/ρ`.

The HEM flux (law 3) traces the isentrope on the primary `(ρ, e)` table: RK4
in `ln p` (`dρ/d ln p = p/c²`, `de/d ln p = p²/(ρ²c²)`) in single-phase
regions, closed form from the saturation line inside the dome, with the
entry point located by bisection; the maximum is bracketed on samples and
refined by golden section. V6(b): agrees with CoolProp to 1.3·10⁻⁷.

## E-017 — Unverified defaults (`[VERIFY]`, spec 02 §4, §6.1)

* **Ball / butterfly characteristics:** the spec names a vendor curve in
  `data/valves/` but cites none, and no published curve has been checked.
  These characteristics are refused unless the valve gives
  `characteristic_table: [[x, χ], …]`; no default table is shipped.
* **Contraction coefficient `C_c = 0.62`** is kept as the spec's value,
  marked `[VERIFY]` in `data/valves/restriction_defaults.json`, and is
  configurable per element (`cc`).
* **Jet angle 69°** is the value of Merritt (1967) for a sharp-edged port.
* **Actuator default sets** (`data/valves/*.json`) are engineering choices
  inside the spec's ranges (pneumatic opening ≈ 30 ms; servo ω_n = 50 rad/s),
  not vendor data.

## E-018 — Actuator integration and conventions (spec 02 §6.2, gap)

Actuators are advanced separately from the flow equations: over each flow
step, with the valve's port pressures held, by RK4 on an internal step
(10 µs pneumatic and poppet, `min(0.02/ω_n, 10⁻⁴ s)` servo); the stroke used
by the flow stages is interpolated linearly in time. Servo angles are in
stroke units (0..1). The pilot solenoid is on/off: commanded open when
`x_cmd > 0.5`. Check and relief valves use the poppet model (§6.2c) with the
pressure difference on the seat area and viscous damping; the spring follows
from the cracking and full-open pressure differences. A relief valve's
`p_set` is the upstream pressure at cracking with discharge at ambient.

## E-019 — V1 convergence order (spec 09 V1)

**Spec:** "L1 error convergence order ≥ 0.9 (shocks)".

For a contact discontinuity a scheme of order p has an L1 error of order
`p/(p+1)` (2/3 for MUSCL), so the density error of the Sod problem, which
jumps at the contact, cannot converge at order 0.9 asymptotically (measured
0.95 → 0.86 → 0.84 between successive refinements). Velocity and pressure
are continuous across the contact; their errors are shock- and
rarefaction-dominated. **Implemented:** the criterion is applied to u and p
(measured 0.954 and 0.988); the density order (0.881) is reported.

## E-020 — Steady-state solver safeguards (spec 02 §3)

Switched evolution relaxation as specified stalls when a slow mode (a liquid
column taking seconds to accelerate) dominates the residual: the residual
barely changes, and neither does Δt. Implemented per iteration: the SER
ratio is clamped to [0.25, 4]; if the residual did not rise, Δt grows at
least ×2; a step that raises the residual more than ×10 (or leaves the
property range) is rejected and Δt quartered. The pseudo-transient path can
lock into a cycle across the switch of a law (the cavitation limit), so
`Sim::solve_steady` restarts from the initial state with first steps of 10,
1, 100 and 0.1 explicit CFL steps until one converges. Convergence: Newton
step `‖Δy/y_scale‖∞ < 10⁻¹⁰` after the residual dropped by 10⁻³.

## E-021 — Smoothed van Albada limiter (spec 02 §2.1)

**Spec:** `φ(r) = (r² + r)/(r² + 1)` for `r > 0`, else 0.

**Problem:** this slope has a kink wherever two cell differences are near
zero, which in a smooth low-Mach liquid flow is nearly everywhere (velocity
differences between cells of 10⁻⁸ m/s). The residual is then not
differentiable at the solution, finite-difference Jacobian columns flip
limiter branches, and Newton stalls at a residual of ~10⁻⁵ (V4's initial
steady state did not converge at 200 cells).

**Implemented:** the ε² form of van Albada, van Leer & Roberts (1982),
weighted to zero at extrema whose differences exceed ε:
`s_ε = [Δ⁻(Δ⁺² + ε²) + Δ⁺(Δ⁻² + ε²)]/(Δ⁻² + Δ⁺² + 2ε²)`, and
`s = s_ε ε²/(ε² − Δ⁻Δ⁺)` when `Δ⁻Δ⁺ < 0`; `ε = 0` is the spec's limiter. ε
is per variable and cell, `κ·(ρ, c, c², ρc²)` for `(ρ, u, e, p)` with
`κ = 10⁻⁷` (`limiter_epsilon`): about seven times the finite-difference
perturbation, so Newton converges to round-off, while the ripples it leaves
unlimited are below 10⁻⁷ ρc² (≈ 100 Pa in liquid oxygen). With κ = 10⁻⁵ an
unlimited precursor ripple grew to 12 % of the water-hammer amplitude at 800
cells; with 10⁻⁷ the V4 peak error is 1.3 % independent of the grid.

## E-022 — Stagnation inlet and static-pressure outlet ghosts (spec 02 §4)

**Spec:** "Stagnation inlet `(p₀, T₀)`: ghost at `p₀, T₀, u = u_interior`."

A ghost at static pressure `p₀` moving at `u` has total pressure
`p₀ + ½ρu²`, which overstates the supply by up to 2 % in a feed line at
10 m/s. **Implemented:** the ghost is the static state on the isentrope of
`(p₀, T₀)` with `h = h₀ − u²/2` (warm-started 2D Newton on the table) and
total enthalpy `h₀`; for outflow the boundary is a static-pressure outlet at
`p₀`. The static-pressure outlet ghost has `p = p_b`, the density of the
linearized isentrope of the interior state (`ρ_g = ρ + (p_b − p)/c²`,
`de = p/ρ² dρ`) and the interior velocity; back flow enters as from the
stagnation state `(p_b, T_backflow)`. Tank outlets, ullage ports and
reservoirs use the stagnation form, ambient boundaries and outlets the
static form.

## E-023 — Tank model details (spec 02 §5)

* The ullage is evaluated with the pressurant's own equation of state
  (`ρ_g = m_g/V_g`, `e_g = U_g/m_g` → p, T); for an ideal gas this is the
  spec's `p_u = m_g R_g T_g/V_g`, and helium at 20 MPa is not ideal.
* `V_g = V − m_l/ρ_l(T_l, p_u)` is solved together with `p_u` by fixed point;
  the work term uses `dV_g/dt = −(dm_l/dt)/ρ_l` (the liquid compressibility
  rate is omitted).
* A tank with `fill_fraction = 0` is a gas bottle whose outlet delivers
  ullage gas; a liquid tank that runs empty stops the run with an error (gas
  ingestion is not modelled).
* The liquid's energy is not a state (`T_l` is constant without interface
  transfer), so energy carried through a liquid outlet crosses the boundary
  of the energy-conservation domain.

## E-024 — Wall boundary flux (spec 02 §4)

**Spec:** wall/cap ghost is the mirror state `(ρ, −u, e)` of the cell.

With a nonzero limited slope in the wall cell (E-021), the mirror of the
*cell* state differs from the reconstructed face state, and AUSM⁺-up then
leaks mass through the wall at 10⁻¹² relative per step. **Implemented:** the
ghost is the mirror of the reconstructed face state, for which the AUSM⁺-up
mass flux is exactly zero; mass and energy fluxes are set to that exact zero.

## E-025 — Implicit step control and scales (spec 02 §3)

The "BDF1–BDF2 difference" error estimate is implemented as the difference
between the BDF2 solution and the linear extrapolation of the last two steps
(explicit Euler from the current state on the first step), which is the
local error of a first-order step: `Δt_new = Δt·clamp(0.9 √(rtol/est), 0.2,
1.5)`, rejected if `est > rtol`. The norm is the maximum over states of
`|Δ|/y_scale` with `y_scale = max(|y|, floor)`; floors are `ρ`, `ρc`, `ρc²`
for cell states (velocity relative to the sound speed), node mass and
energy, and `ρ c C_dA_max` for branch flows (the analogue of the momentum
floor). Closed branches are algebraic rows `ṁ = 0`. The multistep history
restarts at each command breakpoint (a discontinuity of the input).
