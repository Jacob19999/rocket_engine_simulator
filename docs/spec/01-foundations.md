# Spec 01 — Conventions, engine graph, fluid properties

## 1. Conventions

- SI units: Pa, K, kg, m, s, J, W, rad, rad/s. Mass-specific quantities unless stated.
- Constants: `g0 = 9.80665`, `R_u = 8.314462618 J/(mol·K)`, `σ_SB = 5.670374419e-8 W/(m²·K⁴)`.
- Flow in a pipe or branch is positive from port `a` to port `b`.
- Total quantities: `E = e + u²/2`, `H = h + u²/2 = E + p/ρ`.
- Shaft torque is positive when it accelerates the shaft in its positive rotation direction.

| Symbol | Meaning | Symbol | Meaning |
|---|---|---|---|
| ρ, p, T | density, pressure, temperature | e, h, s | internal energy, enthalpy, entropy |
| u, c, M | velocity, sound speed, Mach | ṁ, Q | mass flow, volume flow |
| A, D_h | flow area, hydraulic diameter | f | Darcy friction factor |
| μ, k, Pr | viscosity, conductivity, Prandtl | γ, M_w | ratio of specific heats, molar mass |
| Z | mixture fraction (fuel-origin mass fraction) | O/F | oxidizer/fuel mass ratio, `Z = 1/(1+O/F)` |
| p_c, T_c, c* | chamber pressure, temperature, characteristic velocity | ε | nozzle area ratio A_e/A_t |

## 2. Engine graph (`engine.json`)

```json
{
  "schema": "res.engine/1",
  "name": "gg_merlin_like",
  "fluids": { "ox": "O2", "fuel": "RP1", "pressurant": "He" },
  "environment": { "altitude_m": 0.0, "p_ambient_Pa": null, "accel_m_s2": 9.80665 },
  "components": [
    { "id": "lox_tank", "type": "Tank",  "level": "L1", "params": { } },
    { "id": "lox_line", "type": "Pipe",  "level": "L1", "params": { "length": 2.0, "diameter": 0.15, "roughness": 1e-5, "n_cells": 40 } },
    { "id": "mov",      "type": "Valve", "level": "L1", "params": { "cv_max": 900, "characteristic": "ball", "actuator": "pneumatic" } }
  ],
  "connections": [ { "a": "lox_tank.out", "b": "lox_line.a" }, { "a": "lox_line.b", "b": "mov.a" } ],
  "controller": "controller.yaml"
}
```

Port kinds and the variables exchanged:

| Kind | Variables | Rule |
|---|---|---|
| fluid | p, ṁ, H, composition (fluid id or Z, Y_inert, c) | Only fluid↔fluid; composition must be compatible |
| shaft | τ, ω | All components on one shaft share ω |
| thermal | q (W or W/m² field), T (field) | Field ports carry an axial coordinate array |
| signal | scalar, sample time | Sensor → controller → actuator |

Component types (all have an L1 implementation):

| Type | Fluid ports | Other ports | Spec |
|---|---|---|---|
| Tank | out, press_in, vent | signal | 02 §5 |
| Pipe | a, b | thermal (wall) | 02 §1–§3 |
| Junction | n ports | — | 02 §4 |
| Orifice / Injector | a, b | — | 02 §4, 05 |
| Valve / CheckValve / ReliefValve | a, b | signal (cmd, position) | 02 §6 |
| Pump | a, b | shaft | 06 §1 |
| Turbine | a, b | shaft | 06 §2 |
| Shaft | — | shaft ×n | 06 §3 |
| Chamber (main, gas generator, preburner) | ox_in, fuel_in, out | thermal, signal (igniter) | 03 |
| Nozzle | in (from chamber), ambient | thermal | 03 |
| CoolingJacket | a, b | thermal (to chamber/nozzle wall) | 04 |
| Sensor | taps any port | signal | 07 §1 |
| Ambient | a | — | 01 §4 |

Validation on load: every port connected exactly once (or to Ambient/cap), no fluid mixing outside Chamber/Junction-with-mixing, positive geometry, one Shaft per connected shaft group, controller signals resolve.

## 3. Fluid properties (`res-props`)

### 3.1 Pure real fluids (L1 pipes, coolant)

Generated offline by `tools/gen_fluid_tables.py` with CoolProp (Helmholtz EOS) and stored per fluid.

- Primary table on a rectangular grid in `(log10 ρ, e)`: outputs `p, T, c, x (vapor quality, −1 liquid / 2 gas outside dome), s, μ, k, cp`. This matches the conservative variables of the 1D solver, so no iteration is needed in the flux loop.
- Secondary tables: `(p, h)` → ρ, T, s, x; `(p, s)` → h, ρ (for isentropic restrictions); saturation line `T_sat(p)`, `ρ_l, ρ_v, h_l, h_v`.
- Interpolation: bicubic Hermite with stored first derivatives in single-phase regions; inside the dome and within two cells of the saturation line use bilinear to avoid overshoot. Grid default 400 × 400, refined near the critical point.
- Inside the dome use homogeneous equilibrium (HEM):
  ```
  v = (1−x) v_l + x v_g        e = (1−x) e_l + x e_g        at T = T_sat(p)
  ```
- Sound speed anywhere (single- or two-phase) from the table derivatives (exact identity):
  ```
  c² = (∂p/∂ρ)_e + (p/ρ²)(∂p/∂e)_ρ
  ```
- Range per fluid: triple point to 1000 K, 1 kPa to 100 MPa. Out-of-range lookups are an error, not clamped.

Fluids for v1: O2, CH4, N2, He, H2, RP-1. RP-1 is not in CoolProp: use n-dodecane as surrogate with density scaled to RP-1 (`ρ ≈ 810 kg/m³` at 288 K `[VERIFY]`), source noted in table metadata. Critical points `[VERIFY]`: O2 154.58 K / 5.043 MPa; CH4 190.56 K / 4.599 MPa; N2 126.19 K / 3.396 MPa; n-dodecane 658.1 K / 1.817 MPa.

### 3.2 Homogeneous relaxation (optional non-equilibrium flashing)

Adds a transported vapor quality `x` to the 1D system:
```
∂(ρ x A)/∂t + ∂(ρ u x A)/∂x = ρ A (x_eq − x)/Θ
Θ = Θ0 · α^a · ψ^b
low pressure  (p < 10 bar): Θ0 = 6.51e-4 s, a = −0.257, b = −2.24, ψ = (p_sat − p)/p_sat
high pressure (p ≥ 10 bar): Θ0 = 3.84e-7 s, a = −0.54,  b = −1.76, ψ = (p_sat − p)/(p_crit − p_sat)
```
`α` is void fraction (floor 1e-6). Coefficients are Downar-Zapolski et al. (1996), fitted to water `[VERIFY]`; expose as parameters.

### 3.3 Ideal-gas mixtures (combustion products, pressurant, L2)

NASA 7-coefficient polynomials per species (two temperature ranges):
```
cp/R   = a1 + a2 T + a3 T² + a4 T³ + a5 T⁴
h/(RT) = a1 + a2 T/2 + a3 T²/3 + a4 T³/4 + a5 T⁴/5 + a6/T
s/R    = a1 ln T + a2 T + a3 T²/2 + a4 T³/3 + a5 T⁴/4 + a7
```
Mixture: `h = Σ Y_k h_k`, `R = R_u Σ Y_k/W_k`, `p = ρ R T`. Temperature from energy by Newton iteration on `e(T) = Σ Y_k h_k(T) − R T`.

Transport: species viscosity/conductivity from Cantera fits (polynomial in ln T); mixture viscosity by Wilke:
```
μ = Σ_i  X_i μ_i / Σ_j X_j Φ_ij
Φ_ij = [1 + (μ_i/μ_j)^½ (W_j/W_i)^¼]² / [8 (1 + W_i/W_j)]^½
```
Mixture conductivity: `k = ½ [Σ X_i k_i + 1/Σ(X_i/k_i)]`.

### 3.4 Cubic EOS for dense mixtures (L2 real-gas option, FFSC preburner gas)

Peng–Robinson:
```
p = R_u T/(v − b) − a α(T)/(v² + 2 b v − b²)          (v molar volume)
a = 0.45724 R_u² T_c²/p_c      b = 0.07780 R_u T_c/p_c
α = [1 + κ (1 − √(T/T_c))]²    κ = 0.37464 + 1.54226 ω − 0.26992 ω²
mixing: (aα)_m = Σ_i Σ_j X_i X_j √((aα)_i (aα)_j) (1 − k_ij)     b_m = Σ_i X_i b_i
```
Departure functions for h, e, cp, c are derived analytically from this EOS; implement with unit tests against CoolProp's PR backend.

## 4. Atmosphere

US Standard Atmosphere 1976, geopotential altitude h (m). Implement all layers to 86 km from the standard's table; first three:
```
0–11 km:   T = 288.15 − 0.0065 h            p = 101325 (T/288.15)^5.25588
11–20 km:  T = 216.65                       p = 22632.06 exp(−(h − 11000)/6341.62)
20–32 km:  T = 216.65 + 0.001 (h − 20000)   p = 5474.889 (T/216.65)^(−34.1632)
```
Above 86 km use `p = 0`. `environment.p_ambient_Pa`, if not null, overrides altitude. Altitude may be a time series (ascent profile).
