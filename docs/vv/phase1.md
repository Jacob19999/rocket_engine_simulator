# Phase 1 — L1 flow network: acceptance record

Date: 2026-11-10. Platform: Windows 11 x86-64, `rustc 1.89.0`
(`stable-x86_64-pc-windows-msvc`), CoolProp 8.0.0 (tables and the V6(b)
reference), release build, single thread.

## Acceptance criteria (PLAN §6: V1–V6 of spec 09)

| Case | Criterion (spec 09 §1) | Result | Key numbers |
|---|---|---|---|
| V1 Sod shock tube | L1 order ≥ 0.9 (shocks); no negative ρ/p; shock and contact within 1 cell at 400 cells | **Pass** | order u 0.954, p 0.988 (ρ 0.881, contact-limited, E-019); shock 0.16 cells, contact 0.30 cells |
| V2 hydrostatic rest | \|u\| < 1e-10 m/s for 10⁴ steps | **Pass** | ≤ 5.3e-12 m/s, O2 and N2, SSP-RK3 and BDF2 |
| V3 pipe friction | Δp within 0.5 % of Darcy–Weisbach (Churchill f), liquid and gas | **Pass** | 3.6e-9 (RP-1), 5.8e-9 (N2) |
| V4 water hammer | first peak within 2 % of ρcΔu; period within 1 % of 4L/c | **Pass** | 1.33 %; 0.034 % |
| V5 tank blowdown | p/p₀ within 0.5 % of the analytic law | **Pass** | 0.32 % (SSP-RK3), 0.007 % (BDF2) |
| V6 restrictions and valves | (a) < 0.5 %; (b) 1 %; (c) 0.5 %; (d) 5 % | **Pass** | (a) 0.12 %; (b) 1.3e-7; (c) 0.046 %; (d) 0.89 % |
| Conservation (PLAN §5 rule 4) | mass, energy 1e-10 per explicit step, 1e-8 per converged implicit step | **Pass** | ≤ 3e-15 in every case |

Checked by `cargo test -p res-net1d --test vv` and `res vv run phase1` (or
`res vv run V1` … `V6`). Case descriptions: `cases/vv/V1` … `V6/case.md`.
Deviations from the specification: `docs/spec/ERRATA.md` E-011 to E-025.

## Detailed results

Output of `res vv run phase1`:

#### V1 — Sod shock tube, ideal gas, vs exact Riemann solution

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| no negative ρ/p (100 cells) | 0.0000e0 | 0.0e0 | pass | min ρ = 0.1250 kg/m³, min p = 10000.0 Pa |
| conservation per step (100 cells) | 1.7670e-15 | 1.0e-10 | pass | max relative mass/energy change per step (closed tube) |
| no negative ρ/p (200 cells) | 0.0000e0 | 0.0e0 | pass | min ρ = 0.1250 kg/m³, min p = 10000.0 Pa |
| conservation per step (200 cells) | 1.9633e-15 | 1.0e-10 | pass | max relative mass/energy change per step (closed tube) |
| no negative ρ/p (400 cells) | 0.0000e0 | 0.0e0 | pass | min ρ = 0.1250 kg/m³, min p = 10000.0 Pa |
| conservation per step (400 cells) | 2.5523e-15 | 1.0e-10 | pass | max relative mass/energy change per step (closed tube) |
| no negative ρ/p (800 cells) | 0.0000e0 | 0.0e0 | pass | min ρ = 0.1250 kg/m³, min p = 10000.0 Pa |
| conservation per step (800 cells) | 2.9450e-15 | 1.0e-10 | pass | max relative mass/energy change per step (closed tube) |
| L1 convergence order of u (shock-dominated) | 9.5429e-1 | 9.0e-1 | pass | least-squares slope over 100–800 cells |
| L1 convergence order of p (shock-dominated) | 9.8797e-1 | 9.0e-1 | pass | least-squares slope over 100–800 cells |
| shock position error at 400 cells (cells) | 1.5615e-1 | 1.0e0 | pass | numerical 0.85082 m, exact 0.85043 m |
| contact position error at 400 cells (cells) | 3.0370e-1 | 1.0e0 | pass | numerical 0.68473 m, exact 0.68549 m |

L1 order of ρ (contact-limited, informative): 0.881

Exact solution: p* = 30313.017805 Pa, u* = 293.286270 m/s, t = 6.324555e-4 s. L1 errors are normalized by the jump in each variable.

| cells | L1(ρ) | L1(u) | L1(p) | min ρ | min p | steps | mass err | energy err |
|---|---|---|---|---|---|---|---|---|
| 100 | 8.5108e-3 | 1.6122e-2 | 6.6593e-3 | 0.1250 | 10000.0 | 87 | 1.8e-15 | 1.5e-15 |
| 200 | 4.4190e-3 | 8.1621e-3 | 3.3284e-3 | 0.1250 | 10000.0 | 174 | 2.0e-15 | 1.7e-15 |
| 400 | 2.4289e-3 | 4.1915e-3 | 1.6757e-3 | 0.1250 | 10000.0 | 350 | 2.6e-15 | 2.5e-15 |
| 800 | 1.3569e-3 | 2.2199e-3 | 8.5390e-4 | 0.1250 | 10000.0 | 700 | 2.9e-15 | 2.7e-15 |

| refinement | order ρ | order u | order p |
|---|---|---|---|
| 100 → 200 | 0.946 | 0.982 | 1.001 |
| 200 → 400 | 0.863 | 0.961 | 0.990 |
| 400 → 800 | 0.840 | 0.917 | 0.973 |

#### V2 — Fluid at rest in a variable-area, inclined pipe with hydrostatic gradient

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| max abs u, O2, SSP-RK3 | 5.2816e-12 | 1.0e-10 | pass | 10000 steps, t = 2.747e-1 s |
| max abs u, O2, BDF2 | 3.8882e-12 | 1.0e-10 | pass | 10000 steps, t = 9.996e0 s |
| max abs u, N2, SSP-RK3 | 1.7584e-12 | 1.0e-10 | pass | 10000 steps, t = 6.879e-1 s |
| max abs u, N2, BDF2 | 3.1012e-12 | 1.0e-10 | pass | 10000 steps, t = 9.996e0 s |

Pipe 4 m, diameter 40 → 80 mm (linear), 30° above horizontal, 80 cells, capped ends, g = 9.80665 m/s². Initial state: discrete hydrostatic balance with the table pressure.

| fluid | integrator | steps | max abs u (m/s) | Δp hydrostatic (Pa) |
|---|---|---|---|---|
| O2 | SSP-RK3 | 10000 | 5.282e-12 | 22158.5 |
| O2 | BDF2 | 10000 | 3.888e-12 | 22158.5 |
| N2 | SSP-RK3 | 10000 | 1.758e-12 | 1091.2 |
| N2 | BDF2 | 10000 | 3.101e-12 | 1091.2 |

#### V3 — Steady pipe friction, liquid and gas, vs Darcy–Weisbach with the Churchill f

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| Δp error, RP1 | 3.6374e-9 | 5.0e-3 | pass | steady state in 71 iterations |
| Δp error, N2 | 5.7995e-9 | 5.0e-3 | pass | steady state in 16 iterations |

Reservoir → 10 m × 20 mm pipe (ε = 15 µm, 100 cells) → static-pressure outlet; steady state by pseudo-transient continuation + Newton. Δp between the centres of cells 20 and 80 (6 m); reference `f(Re) (L/D) ṁ''² ⟨1/ρ⟩/2 + ṁ''² Δ(1/ρ)`.

| fluid | ṁ (kg/s) | u (m/s) | Re | f | Δp solver (Pa) | Δp Darcy–Weisbach (Pa) | error |
|---|---|---|---|---|---|---|---|
| RP1 | 1.11537 | 4.4505 | 5.2754e4 | 0.02325 | 55115.089 | 55115.089 | 3.64e-9 |
| N2 | 0.04420 | 12.5399 | 1.5627e5 | 0.02053 | 5459.245 | 5459.245 | 5.80e-9 |

#### V4 — Water hammer: instant valve closure at the end of a liquid line

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| first peak Δp vs ρcΔu | 1.3296e-2 | 2.0e-2 | pass | Δp = 1.0580e6 Pa, ρcΔu = 1.0441e6 Pa (ρ = 1146.26, c = 914.94, Δu = 0.9956) |
| period vs 4L/c | 3.4432e-4 | 1.0e-2 | pass | 0.087465 s vs 0.087435 s over 4 cycles |
| conservation per step | 2.6311e-15 | 1.0e-10 | pass | relative mass/energy balance per step incl. boundary fluxes |

LOX at 90 K: reservoir 2.00e6 Pa → 20 m × 50 mm line (200 cells) → valve → outlet 1.00e6 Pa. Initial steady flow, then instant closure (ideal actuator). c = 914.97 m/s at the supply state; 7217 explicit steps.

#### V5 — Adiabatic tank blowdown through a choked orifice, ideal gas

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| max rel. error of p, SSP-RK3 | 3.1928e-3 | 5.0e-3 | pass | 0 ≤ t ≤ 3 t_c, 1500 steps |
| mass conservation per step, SSP-RK3 | 2.7134e-16 | 1.0e-10 | pass | tank mass + outflow |
| max rel. error of p, BDF2 | 6.9337e-5 | 5.0e-3 | pass | 0 ≤ t ≤ 3 t_c, 556 steps |
| mass conservation per step, BDF2 | 3.3321e-16 | 1.0e-8 | pass | tank mass + outflow |

Air (γ = 1.4) bottle V = 0.1 m³ at 2.0e6 Pa, 300 K, orifice C_dA = 2.0e-5 m² to 1 kPa ambient (choked throughout). t_c = 24.8834 s.

| integrator | steps | max rel. error of p | at t/t_c | mass err |
|---|---|---|---|---|
| SSP-RK3 | 1500 | 3.193e-3 | 3.000 | 2.7e-16 |
| BDF2 | 556 | 6.934e-5 | 3.000 | 3.3e-16 |

#### V6 — Restrictions and valves

| Check | Value | Limit | Result | Detail |
|---|---|---|---|---|
| (a) cavitating venturi: flow variation over back pressure | 1.1839e-3 | 5.0e-3 | pass | ṁ = 2.17612 kg/s, p_b 0.5–2.4 MPa |
| (b) HEM flux vs CoolProp | 1.3027e-7 | 1.0e-2 | pass | 10 cases, CoolProp 8.0.0 |
| (c) servo step vs analytic 2nd-order response | 4.5522e-4 | 5.0e-3 | pass | ω_n = 50 rad/s, ζ = 0.5, delay 0.01 s, step 0.2 → 0.6; max error / step |
| (d) pneumatic opening time vs hand calculation | 8.9002e-3 | 5.0e-2 | pass | simulated 86.49 ms, hand 87.27 ms |

(a) LOX 3 MPa / 90 K → 1 m line → venturi (throat 6 mm, C_c = 0.95, overall C_dA = 6.935e-5 m², 85 % recovery) → 1 m line → back pressure; steady states.

| p_b (MPa) | ṁ (kg/s) | p_a (MPa) |
|---|---|---|
| 0.50 | 2.177007 | 2.96065 |
| 1.00 | 2.176817 | 2.96066 |
| 1.50 | 2.176496 | 2.96067 |
| 2.00 | 2.175834 | 2.96069 |
| 2.40 | 2.174431 | 2.96074 |

(b) HEM maximum mass flux against `tools/gen_vv_hem.py` (independent CoolProp evaluation).

| fluid | upstream | p_b (Pa) | G CoolProp | G res | error | p_t CoolProp | p_t res |
|---|---|---|---|---|---|---|---|
| O2 | subcooled liquid, 1 K below saturation | 1.000e5 | 8530.86 | 8530.86 | 1.90e-9 | 4.6528e5 | 4.6528e5 |
| O2 | far subcooled liquid | 5.000e4 | 65978.67 | 65978.67 | 2.91e-9 | 9.5451e4 | 9.5451e4 |
| O2 | two-phase x = 0.001 | 2.000e5 | 11417.22 | 11417.22 | 2.40e-11 | 7.8571e5 | 7.8571e5 |
| O2 | two-phase x = 0.05 | 1.000e5 | 9613.67 | 9613.67 | 2.06e-12 | 7.2076e5 | 7.2076e5 |
| O2 | supercritical | 1.000e6 | 29177.29 | 29177.29 | 8.18e-9 | 3.8489e6 | 3.8489e6 |
| O2 | gas | 5.000e5 | 4948.85 | 4948.85 | 5.26e-8 | 1.0538e6 | 1.0538e6 |
| N2 | two-phase x = 0.001 | 1.000e5 | 8904.93 | 8904.93 | 3.44e-12 | 6.2076e5 | 6.2076e5 |
| N2 | two-phase x = 0.2 | 1.000e5 | 3804.77 | 3804.77 | 4.05e-10 | 3.2096e5 | 3.2096e5 |
| CH4 | subcooled liquid, 1 K below saturation | 2.000e5 | 7327.10 | 7327.10 | 9.56e-9 | 8.1417e5 | 8.1417e5 |
| CH4 | far subcooled liquid | 1.500e5 | 48105.61 | 48105.61 | 1.30e-7 | 1.8015e5 | 1.8015e5 |

## What was built

| Deliverable (PLAN §6 Phase 1) | State |
|---|---|
| `res-net1d`: FV pipes | Done. AUSM⁺-up, MUSCL / van Albada (smoothed, E-021) with hydrostatic pressure reconstruction (E-011), `p ΔA` source, linear diameter taper, inclination and body force, Churchill friction, distributed minor losses, Gnielinski wall heat transfer to a given wall temperature, first-order fallback at faces that leave the table or cross the saturation line (counted). |
| Junctions, boundary conditions | Done. Junction (0D volume, ghost state), stagnation inlet / reservoir, static-pressure outlet, ambient (standard atmosphere), wall (cap), mass-flow inlet. Per-connection loss `K` on pipe–junction connections. |
| Branch elements | Done. Orifice and injector (fixed), valve, check valve, relief valve, in inertance form with the quasi-steady resistance of the restriction law (E-015). |
| Restriction laws (`res-valve`) | Done. Liquid with cavitation limit, ideal gas (subcritical and choked), HEM isentropic flux traced on the property table (E-016), Dyer blend; automatic choice by upstream phase. |
| Tanks | Done (spec 02 §5): liquid mass, liquid temperature, ullage mass and energy, liquid head, pressurant inflow and vent; gas bottles. Interface heat/mass transfer off (hook only, as specified). |
| SSP-RK3 and BDF2 | Done. SSP-RK3 with point-implicit friction, wall heat and branches; variable-step BDF2 with Newton, colored finite-difference sparse Jacobian and `faer` sparse LU, error control (E-025), hard step boundaries at commands; `auto` mode; steady state by pseudo-transient continuation (E-020). |
| `res-valve`: characteristics and actuators | Done. Linear, equal-percentage, quick-opening, vendor table, poppet; ideal, servo (rate/acceleration limits, delay, backlash, quantization), pneumatic piston with pilot solenoid, LuGre friction, flow force and hard stops, check/relief poppet. Default sets in `data/valves/`. |
| `res run` | Runs engines made of Phase 1 components (`res run cases/engines/cold_flow_demo/engine.json`) and writes the result store; valve commands from `run.yaml` (`commands:`), no controller before Phase 2. `res serve` launches the same jobs from the app (`"dummy": false`). |

New engine: `cases/engines/cold_flow_demo` — LOX cold-flow stand (helium
ullage, relief valve, inclined feed line, pneumatic main valve, manifold,
injector). Its 1.5 s run (`run.yaml`) takes about 4 s.

Tests: 70 pass in the workspace (`cargo test --workspace --release`),
including the six V&V cases, an explicit-vs-implicit steady-state agreement
test on a network with a junction and two branches, and an end-to-end
`engine.json` → result store run. `cargo fmt --check` and `cargo clippy
--workspace --all-targets -- -D warnings` are clean.

## Not done, and open items

* **Controller.** `controller.yaml` is not executed; valve commands are timed
  steps and ramps in `run.yaml`. `res-control` (sequencer, PI loops) is
  Phase 2. Runs of engines with a controller log a warning event.
* **Not in Phase 1 scope, refused with the phase that adds them:** pumps,
  turbines, shafts (Phase 3), chambers and nozzles (Phase 2), cooling jackets
  (Phase 5). `pressure_fed_demo` therefore still cannot run.
* **Not implemented from spec 02:** HRM non-equilibrium quality transport
  (§3.2, optional), extra transported scalars, thermal-port coupling (a pipe
  takes a fixed `wall_temperature`), mixing junctions with different fluids,
  pipe-to-pipe connections without a junction (refused with a message), ball
  and butterfly default curves (E-017), tank interface transfer.
* **Unverified constants** (E-017): `C_c = 0.62`, actuator default sets.
* **Performance** is single-threaded and the Jacobian is by finite
  differences only; see `docs/vv/perf.md`. Recording an output sample costs
  one right-hand-side evaluation.
* **App.** Real runs use the same signal and field names as the Phase 0
  synthetic runs (`<id>.<port>.p | .mdot | .T`, `<valve>.position`, fields
  `p, u, T`) plus `rho`, `x` and tank signals; playback of a real run in the
  app was checked by hand: the cold-flow run loads, seeks and shows live
  values on the schematic in physical order, with no console errors; no
  automated UI tests yet.
* **CI** now generates the He and RP1 tables as well (needed by V3 and the
  demo test); the workflow has still not been run (nothing pushed).
* **macOS** build untested locally.
