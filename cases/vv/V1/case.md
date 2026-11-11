# V1 — Sod shock tube (spec 09 §1, Phase 1)

**Run:** `res vv run V1` (also `cargo test -p res-net1d --test vv v1`). Inputs are
built in `crates/res-net1d/src/vv.rs` (`v1_sod`).

**Inputs.** Calorically perfect ideal gas, γ = 1.4, R = 287.05 J/(kg·K). Tube
1 m, capped ends, no friction, no body force. Left state ρ = 1 kg/m³,
p = 10⁵ Pa; right state ρ = 0.125 kg/m³, p = 10⁴ Pa; u = 0; diaphragm at
0.5 m. End time t = 0.2 L/√(p_L/ρ_L) = 6.3246·10⁻⁴ s. Explicit SSP-RK3,
CFL 0.5, on 100, 200, 400 and 800 cells.

**Reference.** Exact Riemann solution (Toro, *Riemann Solvers and Numerical
Methods for Fluid Dynamics*, ch. 4), implemented in `vv::Riemann`.

**Pass criteria.**
* L1 convergence order ≥ 0.9 for the shock-dominated variables u and p
  (least-squares slope over the four grids); the density order is reported
  and is limited by the contact discontinuity (ERRATA E-019).
* No negative ρ or p at any step.
* Shock and contact positions within one cell at 400 cells (crossing of the
  mid-level between the adjacent exact states).
* Mass and energy conserved to 10⁻¹⁰ relative per step (PLAN §5 rule 4).
