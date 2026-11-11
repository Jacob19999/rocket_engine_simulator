# V2 — Fluid at rest, variable area, inclined pipe (spec 09 §1, Phase 1)

**Run:** `res vv run V2`. Inputs in `crates/res-net1d/src/vv.rs` (`v2_hydrostatic`).

**Inputs.** Pipe 4 m long, diameter 40 mm at end a to 80 mm at end b
(linear), 30° above horizontal, 80 cells, both ends capped, body
acceleration 9.80665 m/s². Two fluids from the property tables: liquid
oxygen (1 MPa, 90 K at the bottom cell) and nitrogen gas (5 MPa, 300 K).
The initial state is the discrete hydrostatic balance of the scheme,
`p_{i+1} = p_i − g (ρ_i + ρ_{i+1}) Δx/2` with the table pressure, solved
to round-off at fixed internal energy (`vv::hydrostatic_state`).

**Reference.** u = 0 everywhere.

**Pass criterion.** max |u| < 10⁻¹⁰ m/s over 10⁴ steps, for SSP-RK3 (CFL 0.5)
and for BDF2 (step 10⁻³ s). Relies on the hydrostatic reconstruction of
ERRATA E-011.
