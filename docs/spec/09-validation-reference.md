# Spec 09 — Verification, validation, reference engines

Every case lives in `cases/vv/<id>/` with inputs, a reference (analytic function or data file with citation), and a pass criterion checked by `res vv run`.

## 1. Verification and validation cases

### Phase 1 — flow network
| ID | Case | Pass criterion |
|---|---|---|
| V1 | Sod shock tube, ideal gas, vs exact Riemann solution | L1 error convergence order ≥ 0.9 (shocks); no negative ρ/p; contact and shock positions within 1 cell at 400 cells |
| V2 | Fluid at rest in a variable-area, inclined pipe with hydrostatic gradient | Velocities stay < 1e-10 m/s for 10⁴ steps |
| V3 | Steady pipe friction, liquid and gas | Δp within 0.5% of Darcy–Weisbach with the Churchill f |
| V4 | Water hammer: instant valve closure at the end of a liquid line | First peak `Δp = ρ c Δu` within 2%; period `4L/c` within 1% |
| V5 | Adiabatic tank blowdown through a choked orifice, ideal gas | `p/p_0 = [1 + ((γ−1)/2) t/t_c]^(−2γ/(γ−1))`, `t_c = V/(C_d A c_0 Γ)`, `Γ = (2/(γ+1))^((γ+1)/(2(γ−1)))`; within 0.5% |
| V6 | Restrictions and valves: (a) cavitating venturi flow independent of back pressure; (b) HEM flashing flux vs independent CoolProp script; (c) servo actuator step vs analytic 2nd-order response; (d) pneumatic actuator opening time vs hand calculation | (a) < 0.5% variation; (b) 1%; (c) 0.5%; (d) 5% |

### Phase 2 — thermochemistry and quasi-1D chamber
| ID | Case | Pass criterion |
|---|---|---|
| V7 | Equilibrium tables vs NASA CEA (RocketCEA) over O/F × p_c grids, LOX/CH4 and LOX/RP-1 | `T_c`, `c*`, vacuum `I_sp` (shifting and frozen) within 0.5% |
| V8 | Steady quasi-1D nozzle, constant γ | Mach and pressure vs area–Mach relation within 0.5% (grid-converged); `C_F` within 0.3% |
| V9 | Over-expanded quasi-1D nozzle: normal shock location vs analytic; thrust vs altitude with separation model | Shock within 2 cells; thrust continuous and monotonic in `p_a` |
| V10 | Chamber dynamics: step in injected flow vs 0D model; time-domain growth/decay vs eigenvalue prediction near the chug boundary | Time constant within 5%; growth rate sign and frequency within 5% |

### Phase 3 — turbomachinery
| ID | Case | Pass criterion |
|---|---|---|
| V11 | Pump meanline vs a published pump with known geometry and measured H–Q–η (candidates: NASA rocket turbopump test reports cited in SP-8109) `[VERIFY: select and archive data]` | Best-efficiency head within 5%, η within 3 points, curve shape correct |
| V12 | Impulse turbine η vs velocity ratio against published data (SP-8110) `[VERIFY]` | Peak η within 3 points; `ν_opt` within 10% |
| V13 | Shaft spin-up with prescribed torques; map affinity consistency | Energy balance 1e-8; affinity laws within Reynolds correction |

### Phase 4 — axisymmetric solver
| ID | Case | Pass criterion |
|---|---|---|
| V14 | Method of manufactured solutions (Euler, Navier–Stokes, scalar transport, axisymmetric sources) | Observed order ≥ 1.8 |
| V15 | Flat plate: laminar (Blasius) and turbulent SST (NASA Turbulence Modeling Resource) | `C_f` within 2% (laminar), 3% (turbulent) |
| V16 | JPL axisymmetric nozzle (Back, Massier & Gier) | Wall pressure within 3%; heat-transfer coefficient within 15% |
| V17 | Over-expanded nozzle with separation (cold-flow axisymmetric experiment `[VERIFY: select case, e.g. DLR TIC nozzle]`) | Separation location within 10% of nozzle length |
| V18 | Reacting: (a) long chamber vs equilibrium `c*`; (b) TUM single-element GOX/GCH4 chamber | (a) within 1%; (b) wall pressure within 3%, heat-flux profile within 20% |

### Phase 5 — heat transfer
| ID | Case | Pass criterion |
|---|---|---|
| V19 | Conduction: semi-infinite solid step heating (erfc), steady hollow cylinder (log profile), temperature-dependent k manufactured solution | Error < 0.5% |
| V20 | Uniformly heated tube with real fluid | Bulk enthalpy rise = Q/ṁ within 0.1%; wall temperature vs hand-evaluated correlation within 0.5% |
| V21 | Coupled CHT: interface consistency and a published regeneratively cooled chamber `[VERIFY: select case]` | Interface heat-flow mismatch < 0.5%; coolant temperature rise within 10%, peak wall temperature within 15% of reference |

### Phase 6 — injector
| ID | Case | Pass criterion |
|---|---|---|
| V22 | Swirl injector `C_d` and spray angle vs published data `[VERIFY: select]` | Within 10% |
| V23 | Pintle spray angle vs TMR data; orifice `C_d` | Within 10% |
| V24 | Helmholtz modes of a closed cylinder | Frequencies within 1% of analytic |

## 2. Engine-level acceptance

| ID | Case | Pass criterion |
|---|---|---|
| E1 | `gg_merlin_like` | Sea-level and vacuum thrust, `I_sp`, `p_c` within 3% of §3.1 after fitting with all fitted parameters inside their bounds; start sequence reaches 90% `p_c` with no redline; controlled shutdown; throttle to the stated minimum stable |
| E2 | `ffsc_raptor_like` | Power balance closes at stated `p_c`; thrust and `I_sp` within 5% of §3.2; preburner temperatures within limits through start |

Also required for both: global mass and energy balance of the whole engine closed to 1e-6 relative over the run.

## 3. Reference engines

Only headline figures are public. Everything below is `[VERIFY]` against current public sources before use, and all internals are assumptions to be fitted (spec 07 §3.3). Name these engines "-like" in all outputs.

### 3.1 Gas-generator: Merlin-1D-like
| Quantity | Target |
|---|---|
| Propellants | LOX / RP-1 |
| Cycle | Open gas generator, fuel-rich; single-shaft turbopump (one turbine, LOX and RP-1 pumps) |
| Thrust | ≈ 845 kN sea level, ≈ 914 kN vacuum (later versions higher) |
| `I_sp` | ≈ 282 s sea level, ≈ 311 s vacuum |
| Chamber pressure | ≈ 9.7 MPa |
| Area ratio | ≈ 16 (sea-level version) |
| Chamber O/F | ≈ 2.3–2.4 |
| Injector | Pintle |
| Cooling | Regenerative with RP-1; fuel film cooling |
| Ignition | TEA-TEB pyrophoric (model as igniter energy source) |
| Turbine exhaust | Dumped overboard through its own nozzle |

Assumed starting values for fitting: pump efficiencies 0.65–0.75; turbine total-to-static efficiency 0.45–0.60; gas-generator temperature 850–950 K; turbine pressure ratio 15–25; injector stiffness 0.15–0.20; `η_c*` 0.96–0.98; shaft speed 30 000–36 000 rpm.

Indicative start sequence (to be tuned, not published procedure): chill-down bleed → helium spin-start of turbine → igniter fluid to chamber and gas generator → main oxidizer valve partial → main fuel valve → gas-generator valves → ramp to mainstage under closed-loop `p_c` control.

### 3.2 Full-flow staged combustion: Raptor-like
| Quantity | Target |
|---|---|
| Propellants | LOX / CH4 (both subcooled) |
| Cycle | Full-flow staged combustion: ox-rich preburner drives the LOX turbopump, fuel-rich preburner drives the CH4 turbopump; all propellant reaches the main chamber as gas |
| Thrust | ≈ 2.3 MN sea level |
| `I_sp` | ≈ 327 s sea level, ≈ 350 s vacuum (sea-level nozzle) |
| Chamber pressure | ≈ 30 MPa |
| Chamber O/F | ≈ 3.6 |
| Area ratio | ≈ 35–40 (sea-level version) |
| Main injector | Gas–gas coaxial swirl (reported) |
| Cooling | Regenerative with CH4, plus film cooling |
| Ignition | Torch igniters (model as igniter energy source in preburners and chamber) |

Assumed starting values for fitting: pump efficiencies 0.70–0.80; turbine efficiencies 0.70–0.85; ox-rich preburner 600–750 K; fuel-rich preburner 750–900 K; turbine pressure ratios 1.5–2.0; pump discharge pressures 60–90 MPa.

Model notes: real-gas properties are required for the ox-rich preburner gas and for CH4 coolant (supercritical throughout); the main chamber injection is gaseous (`τ_v → 0`); two independent shafts make the start sequence a two-loop problem—bring up both preburners at low mixture-ratio authority before opening the main injection paths.

### 3.3 Pressure-fed demo (Phase 2 test article)
Small LOX/CH4 engine, 10 kN, `p_c` 2 MPa, ε = 4, helium-pressurized tanks, two main valves, ablative/heat-sink chamber. Fully specified in `cases/engines/pressure_fed_demo/` by the implementing agent from the cycle-sizing tool; used for V10 and UI development.

## 4. Primary references

- Sutton & Biblarz, *Rocket Propulsion Elements*; Huzel & Huang, *Modern Engineering for Design of Liquid-Propellant Rocket Engines*.
- NASA SP-8000 series: SP-8052 (inducers), SP-8087 (fluid-cooled chambers), SP-8089 (injectors), SP-8109 (centrifugal pumps), SP-8110 (turbines), SP-8107 (turbopump systems).
- Liou, "A sequel to AUSM, Part II: AUSM⁺-up for all speeds", JCP 2006.
- Menter, Kuntz & Langtry, "Ten years of industrial experience with the SST turbulence model", 2003.
- Bartz, "A simple equation for rapid estimation of rocket nozzle convective heat transfer coefficients", 1957.
- Churchill, "Friction-factor equation spans all fluid-flow regimes", 1977; Gnielinski 1976.
- Downar-Zapolski et al., "The non-equilibrium relaxation model for one-dimensional flashing liquid flow", 1996.
- Bazarov & Yang, "Liquid-propellant rocket engine injector dynamics", 1998; Dressler & Bauer, "TRW pintle engine heritage and performance characteristics", 2000; Lefebvre, *Atomization and Sprays*.
- Gülich, *Centrifugal Pumps*; Aungier, *Turbine Aerodynamics*; Kacker & Okapuu 1982; Wiesner 1967; Daily & Nece 1960.
- Back, Massier & Gier, JPL nozzle heat-transfer experiments, 1964–65; Schmucker 1973 (separation).
- Abramzon & Sirignano, "Droplet vaporization model for spray combustion calculations", 1989.
- Roache, grid convergence index, 1994.
