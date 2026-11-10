# Spec 02 — L1 flow network (`res-net1d`, `res-valve`)

The whole engine at L1 is one system of conservation laws on a graph: **pipes** (1D finite-volume domains), **junctions** (0D volumes), **branches** (zero-length elements with a mass-flow law: orifices, valves, injectors, pumps, turbines) and **boundaries** (tanks, ambient).

## 1. Governing equations in a pipe

Variable area `A(x)`, inclination `θ(x)`, body acceleration `a_b` (vehicle acceleration + gravity, from `environment`):

```
∂(ρA)/∂t  + ∂(ρuA)/∂x          = 0
∂(ρuA)/∂t + ∂((ρu² + p)A)/∂x   = p dA/dx − (f/(2 D_h)) ρ u|u| A − ρ a_b A sinθ − ½ K'(x) ρ u|u| A
∂(ρEA)/∂t + ∂((ρE + p)uA)/∂x   = q_w P_w − ρ a_b u A sinθ
```
- `P_w` wetted (heated) perimeter, `D_h = 4A/P_w`.
- `K'(x)` is a distributed minor-loss coefficient per unit length (a bend with loss K over one cell of length Δx has `K' = K/Δx`).
- Closure `p = p(ρ, e)`, `T = T(ρ, e)` from spec 01 §3.1.
- Optional extra transported scalars: HRM quality `x` (spec 01 §3.2); in reacting domains `Z, Y_inert, c` (spec 03 §3).

Friction factor, Churchill (all regimes, Darcy):
```
Re = ρ|u|D_h/μ
f  = 8 [ (8/Re)^12 + (A_c + B_c)^(−1.5) ]^(1/12)
A_c = [ 2.457 ln( 1 / ((7/Re)^0.9 + 0.27 ε_r/D_h) ) ]^16
B_c = (37530/Re)^16
```
For `Re < 1` use `Re = 1` in the formula (the friction term itself goes to zero with u).

Wall heat flux `q_w = h_c (T_w − T)`; default Gnielinski (3000 < Re < 5e6):
```
Nu = (f/8)(Re − 1000) Pr / (1 + 12.7 √(f/8) (Pr^(2/3) − 1))
```
laminar `Nu = 3.66`; blend linearly in Re between 2300 and 3000. Coolant channels use spec 04 §3 instead. `T_w` comes from a thermal port, or the pipe is adiabatic.

## 2. Spatial discretization

Cell-centered finite volume. Cell i has length `Δx_i`, face areas `A_{i±½}`, volume `V_i`. With `U = (ρ, ρu, ρE)`:

```
V_i dU_i/dt = −(F̂_{i+½} A_{i+½} − F̂_{i−½} A_{i−½}) + (0, p_i (A_{i+½} − A_{i−½}), 0) + S_i V_i
```
The `p_i ΔA` term makes a fluid at rest with uniform p exactly steady (test this).

### 2.1 Reconstruction
MUSCL on `(ρ, u, e)` with the van Albada limiter:
```
q_L,i+½ = q_i + ½ φ(r_i)(q_i − q_{i−1}),   r_i = (q_{i+1} − q_i)/(q_i − q_{i−1})
φ(r) = (r² + r)/(r² + 1) for r > 0, else 0
```
Evaluate `p, c, H` at the face states from the table. If a reconstructed state leaves the table range or crosses the saturation line relative to the cell state, fall back to first order at that face (log count). Known issue: conservative real-fluid schemes can produce pressure oscillations at contact discontinuities; the fallback plus `K_u` dissipation below is the v1 mitigation.

### 2.2 Numerical flux: AUSM⁺-up (Liou 2006), all-speed
```
a½ = ½(c_L + c_R)        M_L = u_L/a½     M_R = u_R/a½       ρ½ = ½(ρ_L + ρ_R)
M̄² = (u_L² + u_R²)/(2 a½²)
M_o² = min(1, max(M̄², M_∞²))            f_a = M_o (2 − M_o)

M1±(M) = ½(M ± |M|)
M2±(M) = ± ¼ (M ± 1)²
M4±(M) = M1±(M)                                   if |M| ≥ 1
       = M2±(M) (1 ∓ 16 β M2∓(M))                 otherwise,   β = 1/8
P5±(M) = M1±(M)/M                                 if |M| ≥ 1
       = M2±(M) [ (±2 − M) ∓ 16 α M M2∓(M) ]      otherwise,   α = (3/16)(−4 + 5 f_a²)

M½ = M4+(M_L) + M4−(M_R) − (K_p/f_a) max(1 − σ M̄², 0) (p_R − p_L)/(ρ½ a½²)
p½ = P5+(M_L) p_L + P5−(M_R) p_R − K_u P5+(M_L) P5−(M_R) (ρ_L + ρ_R)(f_a a½)(u_R − u_L)

ṁ½ = a½ M½ ρ_L   if M½ > 0   else   a½ M½ ρ_R
F̂ = ṁ½ (1, u, H)_upwind + (0, p½, 0)
```
Constants `K_p = 0.25`, `K_u = 0.75`, `σ = 1`. Cut-off Mach `M_∞` default 0.01 (configurable per pipe). Transported scalars are upwinded with `ṁ½`.

### 2.3 Mesh
Uniform cells per pipe from `n_cells`, or automatic: `Δx = min(L/10, c_ref/(20 f_max))` with `f_max` the highest frequency of interest (default 500 Hz); at least 3 cells between area changes.

## 3. Time integration

**Explicit (wave-accurate transients: water hammer, priming, valve slam).** SSP-RK3:
```
U¹   = Uⁿ + Δt L(Uⁿ)
U²   = ¾ Uⁿ + ¼ (U¹ + Δt L(U¹))
Uⁿ⁺¹ = ⅓ Uⁿ + ⅔ (U² + Δt L(U²))
Δt = CFL · min_i Δx_i/(|u_i| + c_i),   CFL = 0.5
```
Friction and wall heat sources are integrated point-implicitly inside each stage when `Δt·f|u|/(2D_h) > 0.1`.

**Implicit (long runs, steady state).** Variable-step BDF2 on the global residual `R(U) = V dU/dt − L(U)`:
```
ω = Δt_n/Δt_{n−1}
[(1+2ω)/(1+ω)] Uⁿ⁺¹ − (1+ω) Uⁿ + [ω²/(1+ω)] Uⁿ⁻¹ = Δt_n V⁻¹ L(Uⁿ⁺¹)
```
First step backward Euler. Newton iteration with a sparse analytic-or-colored-finite-difference Jacobian and sparse LU (`faer`); convergence `‖ΔU/U_scale‖∞ < 1e-8`, max 12 iterations, otherwise halve Δt. Step-size control from the BDF1–BDF2 difference (local error estimate), tolerance 1e-4 relative, growth ≤ 1.5×. Controller sample instants and scheduled valve events are hard time-step boundaries.

**Mode selection** per run: `explicit`, `implicit`, or `auto` (implicit, switching to explicit for a configured window after any valve command or ignition event).

**Steady state.** Pseudo-transient continuation with backward Euler and growing Δt (`Δt_{k+1} = Δt_k · ‖R_{k−1}‖/‖R_k‖`), then pure Newton when `‖R‖` has dropped by 1e-3.

## 4. Junctions, boundaries, branches

**Junction (0D volume V_J).** States `(m, U_tot)` (+ scalars):
```
dm/dt = Σ_k ṁ_k        dU_tot/dt = Σ_k ṁ_k H_k + Q̇
```
Each attached pipe end sees the junction as a ghost cell with state `(ρ_J, u = 0, e_J)` and uses the same AUSM flux at the shared face; the resulting face mass and energy fluxes are the `ṁ_k`, `ṁ_k H_k` above. An optional loss `K_k` per connection is applied as a momentum sink in the adjacent pipe cell. `V_J` must be the real manifold volume; minimum allowed is the adjacent cell volume.

**Boundaries (ghost-cell states).**
- Stagnation inlet `(p_0, T_0)`: ghost at `p_0, T_0, u = u_interior` for inflow.
- Static pressure outlet `p_b`: ghost `p = p_b` with interior `ρ` entropy-consistent and `u` extrapolated; if interior is supersonic outward, extrapolate everything.
- Wall/cap: mirror state `(ρ, −u, e)`.
- Mass-flow inlet: ghost density/energy from specified `T` or `h`, `u = ṁ/(ρA)`.

**Branch (zero-length element between two junctions or pipe ends).** Provides `ṁ` and outlet total enthalpy. Either algebraic (`ṁ = g(state_a, state_b, opening)`) or with inertance:
```
(L/A)_eff dṁ/dt = p_a − p_b − Δp_loss(ṁ, opening)
```
Use the inertance form by default (it removes an algebraic loop and is physical); `(L/A)_eff` from geometry. Reverse flow uses the same law with roles swapped unless the element declares otherwise.

Restriction laws (effective area `C_d A`):

1. Single-phase liquid:
   ```
   ṁ_SPI = C_d A √(2 ρ_a (p_a − p_b))
   ```
   Cavitation limit: `ṁ ≤ C_c A √(2 ρ_a (p_a − p_sat(T_a)))`, `C_c` default 0.62 (sharp-edged) `[VERIFY]`.
2. Ideal gas, `r = p_b/p_a`, `r_crit = (2/(γ+1))^(γ/(γ−1))`:
   ```
   r > r_crit:  ṁ = C_d A p_a √( 2γ/((γ−1) R T_a) · [ r^(2/γ) − r^((γ+1)/γ) ] )
   r ≤ r_crit:  ṁ = C_d A p_a √(γ/(R T_a)) (2/(γ+1))^((γ+1)/(2(γ−1)))
   ```
3. General real fluid / two-phase (default when the upstream state is within 5% of saturation or supercritical): homogeneous-equilibrium isentropic flux, maximized over throat pressure:
   ```
   G(p_t) = ρ(p_t, s_a) √( 2 (h_a − h(p_t, s_a)) ),    ṁ = C_d A · max_{p_b ≤ p_t ≤ p_a} G(p_t)
   ```
4. Flashing injector (Dyer blend, optional):
   ```
   κ = √( (p_a − p_b)/(p_sat − p_b) ),    ṁ = [κ/(1+κ)] ṁ_SPI + [1/(1+κ)] ṁ_HEM
   ```

## 5. Tank

States: liquid mass `m_l`, liquid temperature `T_l`, ullage gas mass `m_g` and internal energy `U_g`.
```
V_g = V_tank − m_l/ρ_l(T_l, p_u)
p_u = m_g R_g T_g / V_g
dm_l/dt = −ṁ_out
dm_g/dt = ṁ_press − ṁ_vent
dU_g/dt = ṁ_press h_press − ṁ_vent h_g − p_u dV_g/dt + Q̇_wall + Q̇_interface
p_out = p_u + ρ_l a_b h_liq(m_l)          (liquid head; tank geometry gives h_liq)
```
Outlet is a stagnation inlet for the feed line at `(p_out, T_l)`. Interface heat/mass transfer (boil-off, pressurant collapse) is off by default; hook provided.

## 6. Valves (`res-valve`)

### 6.1 Flow
A valve is a branch with `C_d A = CdA_max · χ(x)`, `x ∈ [0,1]` the stroke. Conversion from flow coefficient: `CdA [m²] = 1.698e-5 · Cv` (`= 1.964e-5 · Kv`). Characteristic `χ(x)`:

| Type | χ(x) |
|---|---|
| linear | x |
| equal-percentage | R^(x−1), rangeability R default 50; forced to 0 below x = 0.02 |
| quick-opening | √x |
| ball / butterfly | lookup table vs angle (vendor curve; default table in `data/valves/` `[VERIFY]`) |
| poppet | min(1, π d_seat x_lift / A_seat) |

Leakage: `CdA_leak` when closed. The restriction law is chosen from §4 by upstream phase.

### 6.2 Actuators
All actuators take a command `x_cmd(t)` from the controller and produce stroke `x(t)`.

**(a) Pneumatic piston with pilot solenoid** (main propellant valves):
```
pilot:    ds/dt = (s_cmd(t − t_d) − s)/τ_sol                        s = pilot spool opening, 0..1
chamber:  dp_act/dt = (γ/V_act(x)) [ R T (ṁ_in − ṁ_exh) − p_act A_p ẋ ]
          ṁ_in, ṁ_exh from the gas restriction law (§4.2) with CdA_pilot·s and CdA_pilot·(1−s)
motion:   m_p ẍ = A_p (p_act − p_amb) − k_s (x + x_pre) − F_fric − F_flow,   0 ≤ x ≤ x_max
```
Hard stops are inelastic (velocity set to zero on contact, contact force replaces the constraint).

Friction (LuGre):
```
dz/dt = v − σ0 |v| z / g(v),   g(v) = F_c + (F_s − F_c) exp(−(v/v_s)²)
F_fric = σ0 z + σ1 dz/dt + σ2 v
```
Steady flow force on a poppet/spool: `F_flow = 2 C_d A(x) Δp cos(θ_jet)`, closing direction, `θ_jet = 69°` `[VERIFY]`.

**(b) Electromechanical / hydraulic servo** (throttle valves):
```
θ̈ = ω_n² (θ_cmd(t − t_d) − θ) − 2 ζ ω_n θ̇,     |θ̇| ≤ θ̇_max,  |θ̈| ≤ θ̈_max
```
plus backlash (dead band `b` on the output) and position quantization.

**(c) Check / relief valve**: motion equation of (a) with `p_act` replaced by upstream pressure on the seat area, no pilot.

Default parameter sets (`data/valves/*.json`): opening times 20–200 ms for pneumatic main valves, `ω_n` 30–100 rad/s for servo throttles `[VERIFY]`. All are user-editable.
