# V3 — Steady pipe friction, liquid and gas (spec 09 §1, Phase 1)

**Run:** `res vv run V3`. Inputs in `crates/res-net1d/src/vv.rs` (`v3_friction`).

**Inputs.** Reservoir → pipe 10 m × 20 mm, roughness 15 µm, 100 cells →
static-pressure outlet. RP-1 surrogate at 300 K, 2.0 → 1.9 MPa (liquid);
nitrogen at 300 K, 1.0 → 0.99 MPa (gas, Mach ≈ 0.04). Steady state by
pseudo-transient continuation and Newton (spec 02 §3).

**Reference.** Darcy–Weisbach with the Churchill friction factor between the
centres of cells 20 and 80 (6 m):
`Δp = f(Re) (L/D) ṁ''² ⟨1/ρ⟩ / 2 + ṁ''² (1/ρ₂ − 1/ρ₁)`, with Re and the
viscosity at the mid state and `⟨1/ρ⟩` the trapezoidal mean along the taps
(the second term is the gas acceleration). The reference is evaluated at the
solver's own states, so the check verifies the friction source term, its
discretization and the steady solver; `churchill` itself is checked against
the laminar, Blasius and fully rough limits by unit tests.

**Pass criterion.** |Δp/Δp_ref − 1| < 0.5 % for both fluids.
