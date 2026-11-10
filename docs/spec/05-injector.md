# Spec 05 — Injector design (`res-injector`)

The module turns requirements (`ṁ_ox`, `ṁ_f`, `p_c`, propellant states, chamber diameter) into element geometry, then exports (a) L1 branch parameters (`C_d A`, inertance, `τ_v`), (b) L2 inlet boundary profiles and spray parcels, (c) 3D geometry for the viewer, (d) stability screening.

## 1. Common sizing

```
Δp_inj = (ṁ/(C_d A))² / (2 ρ)                    liquid
gas side: use the compressible law of spec 02 §4.2
stiffness = Δp_inj/p_c        targets: liquid 0.15–0.25, gas 0.05–0.15  [VERIFY]
inertance per element: (L/A)_eff = (L_orifice + 0.8 d)/A
```
Discharge coefficients default: sharp-edged 0.62–0.65, rounded inlet 0.9, short tube (L/d 3–5) 0.8 `[VERIFY]`; user-overridable or imported from L3.

## 2. Element types

### 2.1 Pintle (gas-generator reference engine)
Central propellant exits radially through slots/annulus at the pintle tip; the other flows axially as an annular sheet.
```
total momentum ratio  TMR = (ṁ u)_radial / (ṁ u)_axial
blockage factor       BF  = N_slots w_slot / (π D_p)            (0.3–0.7)
spray half-angle      cos θ = 1/(1 + TMR)                        [VERIFY: Cheng et al.; alt. θ = α·atan(β·TMR)]
geometry guides       D_c/D_p = 3–5,   skip distance L_s/D_p ≈ 1 [VERIFY: Dressler & Bauer 2000]
```
Throttling: movable sleeve changes both areas; expose sleeve position as an actuator (spec 02 §6.2b).

### 2.2 Pressure-swirl / coaxial swirl (FFSC reference engine; liquid or gas-centered)
Inviscid swirl theory (Abramovich / Bazarov). Geometry: nozzle radius `r_n`, inlet port radius `r_in`, `n` tangential ports, swirl arm `R_in`.
```
geometric characteristic   A_g = R_in r_n / (n r_in²)
filling coefficient φ from  A_g = (1 − φ) √2 / (φ √φ)                     (solve numerically)
discharge coefficient       C_d = φ √(φ/(2 − φ))                           (referred to π r_n²)
air-core ratio              S = r_core/r_n = √(1 − φ)
spray half-angle            tan α = 2 C_d A_g / √((1 + S)² − 4 C_d² A_g²)
film thickness              t = r_n (1 − √(1 − φ))
```
Viscous correction (friction in the vortex chamber) reduces the effective `A_g`; implement Bazarov's correction as an option `[VERIFY]`. Coaxial bi-swirl: size inner and outer swirlers separately; recess length is a parameter.

### 2.3 Shear coaxial
```
momentum flux ratio   J = ρ_g u_g² / (ρ_l u_l²)
velocity ratio        VR = u_g/u_l
Weber number          We = ρ_g (u_g − u_l)² d_l / σ
liquid core length    L_c/d_l ≈ 6/√J                                       [VERIFY]
```
### 2.4 Impinging (unlike doublet/triplet, like-on-like)
```
resultant angle   tan β = (ṁ1 u1 sin α1 − ṁ2 u2 sin α2)/(ṁ1 u1 cos α1 + ṁ2 u2 cos α2)
Rupe optimum mixing (unlike doublet):  ρ1 u1² d1 / (ρ2 u2² d2) = 1
```

## 3. Atomization and vaporization

Drop size (Sauter mean diameter) correlations, selected per element type, all `[VERIFY]` against source before use:
```
pressure-swirl (Lefebvre):  SMD = 2.25 σ^0.25 μ_l^0.25 ṁ_l^0.25 Δp^(−0.5) ρ_g^(−0.25)
impinging / pintle / coax:  from NASA SP-8089 and literature; store as named correlations in data/injector/smd.json
```
Size distribution: Rosin–Rammler with spread `q = 2.5` default.

Vaporization time for L1 (`τ_v`): integrate the single-droplet model of spec 03 §6 at chamber conditions for the SMD droplet with initial relative velocity; `τ_v` = time to 90% mass evaporated. Vaporized fraction at the throat from the L1 pools gives the c* efficiency.

L2 export: per radial ring of the injector face, either a gas mass-flux inlet (supercritical / gas-gas) or a set of parcels (position, velocity vector from spray angle, diameter samples, temperature).

## 4. Pattern and manifold

- Element count `N_el = ṁ_total/ṁ_el`; layout generators: concentric rings, hex pack; outer ring may be biased fuel-rich; film-cooling orifices at the wall with fraction `ξ_film` of fuel (default 3% `[VERIFY]`).
- Mixing efficiency from pattern non-uniformity: divide the face into stream tubes with local `(O/F)_i` and mass fraction `x_i`:
  ```
  η_c*,mix = Σ_i x_i c*((O/F)_i) / c*((O/F)_mean)
  ```
- Manifold flow distribution: build an L1 sub-network (manifold volumes + one branch per element or per ring) and solve steady flow; report per-element mass-flow maldistribution.

## 5. Geometry export
Parametric solids for the viewer: face plate with element holes, pintle body, swirl elements (instanced), manifolds/domes. Stored in `engine.json` under the Injector component so 2D/3D/physics share one definition.

## 6. Stability screening

1. **Chug (low frequency):** eigenvalue analysis of the linearized L1 model (spec 03 §3).
2. **Chamber acoustic modes:** closed cylinder estimate
   ```
   f_mnq = (c/(2π)) √( (α_mn/R_c)² + (q π/L_c)² )
   α_mn (roots of J_m'): 1T 1.8412, 2T 3.0542, 1R 3.8317, 3T 4.2012
   ```
   and, for the real contour, an axisymmetric finite-element Helmholtz eigen-solve with azimuthal order m:
   ```
   ∇·(c̄² ∇p̂) − (m² c̄²/r²) p̂ + ω² p̂ = 0,   walls: ∂p̂/∂n = 0,   throat: ∂p̂/∂n = 0 at the sonic plane (short-nozzle approx.)
   ```
   `c̄(x, r)` from the L1 or L2 mean field.
3. **Injector-coupled response:** compare element characteristic times (`τ_v`, orifice transit `L/u`, Hewitt parameter `d_o/u_j` for impinging elements `[VERIFY: read stability boundary from Hewitt chart]`) with mode periods; flag modes where `0.2 < τ f < 0.8`.
4. **Damping devices:** quarter-wave cavity `L = c_cav/(4 f)`; Helmholtz resonator `f = (c/(2π)) √(A_neck/(V L_eff))`; baffle count suggestion from the highest flagged tangential mode.

Output is a screening report with flags. It is not a prediction of stability.

## 7. L3 hook
Generate an OpenFOAM case for a single element (periodic sector), run externally, import `C_d`, spray angle, and face profiles back into the element definition.
