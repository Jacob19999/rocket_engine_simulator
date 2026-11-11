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
