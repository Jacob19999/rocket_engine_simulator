# Spec 07 — Controller, coupling, design solver, ROM (`res-control`, `res-couple`)

## 1. Engine controller

The controller is a discrete-time program running at sample time `T_s` (default 1 ms). It sees only sensor signals and writes only actuator commands. Solver time steps always land on sample instants.

### 1.1 Sensors
```
true value y(t) from any port/state
lag:        τ_s dy_f/dt = y − y_f
sampled:    y_k = quantize( y_f(k T_s) + bias + N(0, σ²), LSB ),  clipped to range
```
Presets in `data/sensors/`: pressure transducer (τ 1 ms), thermocouple (τ 50–200 ms), RTD, shaft speed pickup, valve position (LVDT/resolver), turbine flowmeter. Noise uses a seeded RNG (determinism).

### 1.2 Sequencer
A state machine defined in `controller.yaml`:
```yaml
sample_time: 0.001
states:
  - name: chilldown
    on_enter: [ { set: lox_bleed.cmd, value: 1.0 } ]
    transitions:
      - { when: "T_pump_inlet < 95 and t_state > 2.0", goto: spin_start }
  - name: spin_start
    on_enter: [ { set: spin_valve.cmd, value: 1.0 }, { set: igniter.cmd, value: 1 } ]
    transitions:
      - { when: "N_shaft > 800", goto: main_start }
      - { when: "t_state > 1.5", goto: abort }
  - name: main_start
    schedule:                       # time since state entry
      - { t: 0.00, set: mov.cmd,  value: 0.2 }
      - { t: 0.05, set: mfv.cmd,  value: 0.3 }
      - { t: 0.20, ramp: mov.cmd, to: 1.0, rate: 4.0 }
    transitions:
      - { when: "Pc > 0.9 * Pc_ref", goto: mainstage }
  - name: mainstage
    loops: [ pc_loop, mr_loop ]
  - name: shutdown
  - name: abort
redlines:
  - { signal: T_turbine_inlet, max: 1000, persist: 3, action: abort }
  - { signal: N_shaft, max: 4100, persist: 2, action: abort }
```
Expressions use sensor names, `t`, `t_state`, references and arithmetic/boolean operators only (small safe expression parser; no general scripting in v1). `persist` = consecutive samples required. Units in the YAML are SI (N_shaft in rad/s).

### 1.3 Control laws
Discrete PI with anti-windup, feed-forward, output rate limit:
```
e_k = r_k − y_k
u*  = u_ff(r_k) + K_p e_k + I_k
u_k = clamp( rate_limit(u*, u_{k−1}, du_max T_s), u_min, u_max )
I_{k+1} = I_k + K_i T_s e_k + K_aw T_s (u_k − u*)
```
Gain scheduling by table on a scheduling signal (e.g. `Pc_ref`). Standard loops: chamber pressure via gas-generator/preburner valve or throttle valve; mixture ratio via fuel-side trim valve (MR from flowmeters or inferred); FFSC adds preburner temperature limiters (override/min-select logic). References (throttle profile) are time tables.

Automatic tuning helper: linearize the L1 plant about steady state (same Jacobian as the chug analysis), reduce to the SISO transfer function, propose gains for a target crossover and ≥ 45° phase margin including valve and sensor dynamics.

### 1.4 Fault injection
Scheduled or conditional: valve stuck / slow / leaking, sensor bias / dropout / freeze, pump efficiency loss, blocked injector fraction, igniter failure, pressurant regulator failure. Faults are part of the run configuration, not of `engine.json`.

## 2. Orchestration and coupling

### 2.1 L1: monolithic
All L1 components contribute states and residuals to one global system `M U̇ = L(U, t, commands)`, integrated as in spec 02 §3. Component trait (Rust):
```rust
trait L1Component {
    fn n_states(&self) -> usize;
    fn init(&self, u: &mut [f64], ctx: &InitCtx);
    fn residual(&self, t: f64, u: &[f64], ports: &PortView, du: &mut [f64], port_out: &mut PortFluxes);
    fn sparsity(&self, pattern: &mut SparsityBuilder);
    fn outputs(&self, t: f64, u: &[f64], out: &mut OutputWriter);
    fn events(&self) -> &[Event];          // hard time-step boundaries, state resets (stops, ignition)
}
```
Per step: (1) controller samples sensors and updates commands at sample instants; (2) actuator ODEs are part of `U`; (3) integrate to the next boundary; (4) write outputs at the output cadence.

### 2.2 L2 in the loop
Three modes, chosen per run:

| Mode | Use | Mechanism |
|---|---|---|
| Operating-point (default) | Steady performance, heat loads, maps | L1 steady state gives boundary conditions → L2 steady solve → corrections (`η_c*`, `η_F`, `h_g(x)`, separation) fed back to L1 → repeat until thrust and `p_c` change < 0.1% |
| ROM-coupled transient | Start/shutdown, throttling | L1 transient queries the L2 ROM (§4) each step for corrections |
| Fully coupled transient | Short windows only (ignition, separation transition) | Partitioned co-simulation with macro step `H`: L1 advances `[t, t+H]` with frozen L2 interface data; L2 advances the same interval (dual time) with L1 boundary histories; fixed-point iterate the interface until converged |

Interface variables (flow/effort pairs): fluid port — one side imposes `(ṁ, H, composition)`, the other returns `p`; thermal — `T_w` one way, Robin `(h_ref, T_ref)` back; shaft — `ω` one way, `τ` back.

Fixed-point acceleration (Aitken), for interface vector `x`, residual `r_k = x̃_k − x_k`:
```
x_{k+1} = x_k + ω_k r_k
ω_k = −ω_{k−1} · r_{k−1}·(r_k − r_{k−1}) / |r_k − r_{k−1}|²,     ω_0 = 0.5, clamp to [0.05, 1]
```

### 2.3 Time scales
| Process | Scale | Handling |
|---|---|---|
| Chemistry | ns–µs | Tabulated (flamelet/equilibrium) or implicit sub-steps |
| Acoustics in liquids/gas | 10 µs–ms | Explicit windows or implicit damping when not of interest |
| Valves, combustion lag | ms | Resolved |
| Controller | 1 ms | Hard step boundaries |
| Shaft | 10–100 ms | Resolved |
| Wall heating | 0.1–10 s | Implicit, may sub-cycle slower than flow |

## 3. Steady-state and design solvers

### 3.1 Cycle sizing (creates a new `engine.json` from requirements)
Inputs: cycle, propellants, thrust at a reference ambient pressure, `p_c`, chamber O/F, `ε`, tank/inlet pressures, component efficiency and pressure-drop assumptions.

Thrust chamber (both cycles):
```
A_t = F_c/(η_F C_F p_c)        ṁ_c = p_c A_t/(η_c* c*)
ṁ_ox,c = ṁ_c (O/F)/(1 + O/F)   ṁ_f,c = ṁ_c/(1 + O/F)
```

**Gas-generator cycle** (unknown `ṁ_gg`; iterate to convergence):
```
O/F_gg: solve T_HP(O/F_gg, p_gg) = T_gg,max on the fuel-rich side          (default T_gg,max = 900 K [VERIFY])
pump discharge:  p_d,k = p_c (1 + δ_inj,k) + Δp_cool,k + Δp_line,k + Δp_valve,k
pump power:      P_k = ṁ_k (p_d,k − p_in,k)/(ρ_k η_p,k),   ṁ_ox = ṁ_ox,c + ṁ_gg O/F_gg/(1+O/F_gg),  ṁ_f = ṁ_f,c + ṁ_gg/(1+O/F_gg)
turbine work:    w_t = η_t c_p,gg T_gg [1 − (p_t,out/p_gg)^((γ_gg−1)/γ_gg)]
balance:         ṁ_gg = (Σ_k P_k + P_mech)/w_t
engine:          F = F_c + F_exhaust,   I_sp = F/((ṁ_c + ṁ_gg) g0)
```
`F_exhaust` from expanding turbine exhaust through its own nozzle (overboard) or injecting it as nozzle film (vacuum variant).

**Full-flow staged combustion** (unknown turbine pressure ratios `PR_o`, `PR_f`; 2-equation Newton):
```
all oxidizer through the ox-rich preburner (ORPB) with fuel ṁ_f,o;  all fuel through the fuel-rich preburner (FRPB) with oxidizer ṁ_o,f
ṁ_ox = ṁ_ox,ORPB + ṁ_o,f           ṁ_f = ṁ_f,FRPB + ṁ_f,o
O/F_OR = ṁ_ox,ORPB/ṁ_f,o  solves T_HP = T_OR,max     (default 700 K [VERIFY])
O/F_FR = ṁ_o,f/ṁ_f,FRPB   solves T_HP = T_FR,max     (default 850 K [VERIFY])
pressure chain (k = o, f):   p_t,out,k = p_c (1 + δ_inj,main,k)
                             p_pb,k    = PR_k · p_t,out,k
                             p_d,k     = p_pb,k (1 + δ_inj,pb,k) + Δp_cool,k + Δp_line,k + Δp_valve,k
power balance per shaft:     η_t,k ṁ_pb,k Δh_s(T_pb,k, PR_k) = ṁ_k (p_d,k − p_in,k)/(ρ_k η_p,k) + P_mech,k
```
`Δh_s` real-gas (spec 01 §3.4) for the ox-rich side. No solution (PR diverges) means the requested `p_c` is infeasible with the assumed efficiencies; report the maximum feasible `p_c`. The minor cross-feed streams need the higher of the two discharge pressures; add a kick stage if `p_d` of the supplying pump is insufficient.

After sizing: generate contour (spec 03 §4), cooling jacket (spec 04, sized so the fuel/ox coolant stays within limits), injector (spec 05), pumps and turbines (spec 06), lines (velocity limits: liquids 5–10 m/s suction, 15–30 m/s discharge `[VERIFY]`), valves (`Δp` ≈ 1–3% of line pressure fully open), and a default controller. Write `engine.json`.

### 3.2 Steady solver on an existing graph
Solve `L(U) = 0` with valve positions fixed (or control references imposed as extra equations with valve positions as unknowns): pseudo-transient continuation then Newton (spec 02 §3). Initial guess from §3.1 values. Used for design-point checks, throttle maps (`p_c` vs valve position), altitude sweeps.

### 3.3 Parameter fitting (reference engines)
Least-squares fit of uncertain parameters `θ` (efficiencies, loss coefficients, `η_c*`) to published targets `y_pub` with bounds: minimize `Σ ((y_i(θ) − y_pub,i)/σ_i)² + regularization toward nominal`. Levenberg–Marquardt with finite-difference Jacobian on the steady solver.

## 4. Reduced-order models

Purpose: make L2 results usable inside L1 transients and in real time.

1. **Sampling.** Latin hypercube + corner points over `μ = (p_c, O/F, p_a, T_w level, throttle)`, 40–100 L2 steady solutions.
2. **Scalars and profiles** (`η_c*`, `η_F`, separation location, `h_ref(x)`, `T_aw(x)`, `p_w(x)`): direct interpolation over `μ` (radial basis functions, thin-plate or cubic, with linear polynomial tail).
3. **Fields** (for playback): POD.
   ```
   snapshot matrix X = [x(μ_1) − x̄, …, x(μ_N) − x̄]       (per variable, scaled)
   X = U Σ Vᵀ;  keep r modes with Σ_{i≤r} σ_i² / Σ σ_i² ≥ 0.999
   coefficients a(μ_j) = U_rᵀ (x(μ_j) − x̄);  interpolate a(μ) by RBF
   x(μ) ≈ x̄ + U_r a(μ)
   ```
4. **Error control.** Leave-one-out error for every output; add samples where error exceeds tolerance (thrust 1%, peak heat flux 5%). Queries outside the sampled hull raise a warning flag in results and clamp `μ`.
5. **Regime change.** Separated and attached nozzle flow are fitted as separate ROMs with a classifier on `p_a/p_c` (hysteresis band configurable); do not interpolate across the transition.
6. **Real-time build (Phase 9).** L1 with ROM corrections compiled to WASM for the app; fixed step 0.2–1 ms with coarsened pipe meshes; validated against the offline L1 run of the same case (thrust and `p_c` traces within 2%).
