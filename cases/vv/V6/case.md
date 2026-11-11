# V6 — Restrictions and valves (spec 09 §1, Phase 1)

**Run:** `res vv run V6`. Inputs in `crates/res-net1d/src/vv.rs` (`v6_*`).

**(a) Cavitating venturi.** Liquid oxygen at 3 MPa, 90 K → 1 m × 20 mm line →
venturi (throat 6 mm, C_c = 0.95, overall C_dA = C_c A_t/√0.15, i.e. 85 %
diffuser recovery; liquid law with cavitation limit) → 1 m line → back
pressure 0.5, 1.0, 1.5, 2.0, 2.4 MPa; steady states.
*Criterion:* (max − min)/mean of the flow < 0.5 %.

**(b) HEM flashing flux.** `res_valve::restriction::hem_flux` (isentrope traced
on the property table) against `hem_reference.json`, written by
`uv run --project tools python tools/gen_vv_hem.py` directly from CoolProp
(HEOS, equilibrium (p, s) flashes): O2, N2 and CH4 from subcooled, two-phase,
supercritical and gaseous upstream states.
*Criterion:* G_max within 1 %.

**(c) Servo actuator step.** ω_n = 50 rad/s, ζ = 0.5, delay 10 ms, no rate or
acceleration limit, no backlash or quantization; command step 0.2 → 0.6.
*Reference:* `x(τ) = x₀ + Δ[1 − e^(−ζω_n τ)(cos ω_d τ + ζ/√(1−ζ²) sin ω_d τ)]`.
*Criterion:* max |x − x_ref|/Δ < 0.5 %.

**(d) Pneumatic actuator opening time.** Default parameter set
(`data/valves/pneumatic_main.json`) with C_dA_pilot = 5·10⁻⁷ m², moving mass
0.1 kg, F_s = F_c and σ₂ = 0, so that the quasi-static hand calculation
applies (`vv::pneumatic_hand_opening_time`): solenoid delay + τ_sol + fill of
the dead volume at choked supply flow to the breakaway pressure + stroke
against spring and Coulomb friction with the gas energy balance
`ẋ = R T ṁ / (p A_p + k V/(γ A_p))`. No flow force (no flow).
*Criterion:* opening time within 5 %.
