# V5 — Adiabatic tank blowdown (spec 09 §1, Phase 1)

**Run:** `res vv run V5`. Inputs in `crates/res-net1d/src/vv.rs` (`v5_blowdown`).

**Inputs.** Ideal gas (air, γ = 1.4, R = 287.05 J/(kg·K)) in a gas-only tank,
V = 0.1 m³, 2 MPa, 300 K; orifice C_dA = 2·10⁻⁵ m² to 1 kPa ambient (choked
throughout). Run to 3 t_c with SSP-RK3 (step ≤ 2·10⁻³ t_c; the network has no
pipe, so no CFL limit) and with BDF2 (rtol 10⁻⁴, step ≤ 10⁻² t_c).

**Reference.**
`p/p₀ = [1 + ((γ−1)/2) t/t_c]^(−2γ/(γ−1))`, `t_c = V/(C_d A c₀ Γ)`,
`Γ = (2/(γ+1))^((γ+1)/(2(γ−1)))` (spec 09 §1).

**Pass criteria.** max |p/p_ref − 1| ≤ 0.5 % over 0 ≤ t ≤ 3 t_c; mass
conserved per step (10⁻¹⁰ explicit, 10⁻⁸ implicit).
