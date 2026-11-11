# V4 — Water hammer (spec 09 §1, Phase 1)

**Run:** `res vv run V4`. Inputs in `crates/res-net1d/src/vv.rs` (`v4_water_hammer`).

**Inputs.** Liquid oxygen. Reservoir at 2 MPa, 90 K → line 20 m × 50 mm,
roughness 10 µm, 200 cells → valve (C_dA = 4.69·10⁻⁵ m², ideal actuator) →
outlet at 1 MPa. The initial state is the steady flow (≈ 1 m/s); at t = 0
the valve closes instantly. Explicit SSP-RK3, CFL 0.5, for 4.5 periods.

**Reference.** Joukowsky `Δp = ρ c Δu` with ρ, c and u of the last cell
before closure; period `4L/c` with c at the supply state.

**Pass criteria.** First peak of the valve-face pressure (maximum within the
first half period) within 2 % of ρcΔu; mean period from upward crossings of
the supply pressure within 1 % of 4L/c; per-step conservation 10⁻¹⁰.

The peak includes line packing (≈ 0.4 %) and the start-up transient of the
instantaneous closure at the wall (≈ 1 %).
