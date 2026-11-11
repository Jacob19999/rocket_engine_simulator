"""Reference HEM (homogeneous-equilibrium isentropic) mass fluxes for V&V case V6(b).

Usage (PowerShell or any shell):

    uv run --project tools python tools/gen_vv_hem.py

Writes `cases/vv/V6/hem_reference.json`. Independent of the Rust property
tables: every state comes directly from CoolProp (HEOS backend), with
two-phase states from CoolProp's own equilibrium flash for (p, s) inputs.

For each case the upstream state a is given by (p_a, T_a) or (p_a, quality
x_a), and the maximum isentropic mass flux of spec 02 §4.3 is computed,

    G(p_t) = rho(p_t, s_a) * sqrt(2 (h_a - h(p_t, s_a))),   G_max = max over p_b <= p_t <= p_a,

by a dense scan in ln p followed by golden-section refinement.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import CoolProp
import CoolProp.CoolProp as CP

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "cases" / "vv" / "V6" / "hem_reference.json"

# (table fluid, CoolProp name, label, p_a [Pa], T_a [K] or None, x_a or None, p_b [Pa])
CASES = [
    ("O2", "Oxygen", "subcooled liquid, 1 K below saturation", 0.5e6, "Tsat-1", None, 0.1e6),
    ("O2", "Oxygen", "far subcooled liquid", 2.0e6, 90.0, None, 0.05e6),
    ("O2", "Oxygen", "two-phase x = 0.001", 1.0e6, None, 0.001, 0.2e6),
    ("O2", "Oxygen", "two-phase x = 0.05", 1.0e6, None, 0.05, 0.1e6),
    ("O2", "Oxygen", "supercritical", 6.0e6, 160.0, None, 1.0e6),
    ("O2", "Oxygen", "gas", 2.0e6, 300.0, None, 0.5e6),
    ("N2", "Nitrogen", "two-phase x = 0.001", 0.8e6, None, 0.001, 0.1e6),
    ("N2", "Nitrogen", "two-phase x = 0.2", 0.5e6, None, 0.2, 0.1e6),
    ("CH4", "Methane", "subcooled liquid, 1 K below saturation", 1.0e6, "Tsat-1", None, 0.2e6),
    ("CH4", "Methane", "far subcooled liquid", 3.0e6, 120.0, None, 0.15e6),
]


def flux_function(st: CP.AbstractState, s_a: float, h_a: float):
    def g(p: float) -> float:
        st.update(CP.PSmass_INPUTS, p, s_a)
        dh = h_a - st.hmass()
        return st.rhomass() * math.sqrt(2.0 * max(dh, 0.0))

    return g


def maximize(g, p_lo: float, p_hi: float) -> tuple[float, float]:
    n = 400
    qs = [math.log(p_lo) + (math.log(p_hi) - math.log(p_lo)) * k / n for k in range(n + 1)]
    gs = [g(math.exp(q)) for q in qs]
    j = max(range(len(gs)), key=lambda k: gs[k])
    if j == 0:
        return gs[0], p_lo
    a, b = qs[max(j - 1, 0)], qs[min(j + 1, n)]
    r = 0.5 * (math.sqrt(5.0) - 1.0)
    x1, x2 = b - r * (b - a), a + r * (b - a)
    f1, f2 = g(math.exp(x1)), g(math.exp(x2))
    while b - a > 1e-12:
        if f1 < f2:
            a, x1, f1 = x1, x2, f2
            x2 = a + r * (b - a)
            f2 = g(math.exp(x2))
        else:
            b, x2, f2 = x2, x1, f1
            x1 = b - r * (b - a)
            f1 = g(math.exp(x1))
    best = max((f1, x1), (f2, x2), (gs[j], qs[j]))
    return best[0], math.exp(best[1])


def main() -> None:
    out = []
    for fluid, cp_name, label, p_a, t_a, x_a, p_b in CASES:
        st = CP.AbstractState("HEOS", cp_name)
        if t_a == "Tsat-1":
            st.update(CP.PQ_INPUTS, p_a, 0.0)
            t_a = st.T() - 1.0
        if x_a is not None:
            st.update(CP.PQ_INPUTS, p_a, x_a)
        else:
            st.update(CP.PT_INPUTS, p_a, t_a)
        s_a, h_a = st.smass(), st.hmass()
        g_max, p_t = maximize(flux_function(st, s_a, h_a), p_b, p_a)
        out.append(
            {
                "fluid": fluid,
                "label": label,
                "p_a": p_a,
                "t_a": t_a,
                "x_a": x_a,
                "p_b": p_b,
                "g_max": g_max,
                "p_throat": p_t,
            }
        )
        print(f"{fluid:4s} {label:42s} G_max = {g_max:10.3f} kg/(m2 s) at p_t = {p_t:.5e} Pa")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(
        json.dumps(
            {
                "generator": "tools/gen_vv_hem.py",
                "coolprop_version": CoolProp.__version__,
                "citation": "CoolProp HEOS backend (Bell et al., Ind. Eng. Chem. Res. 53 (2014) 2498); equilibrium (p, s) flash",
                "definition": "G_max = max over p_b <= p_t <= p_a of rho(p_t, s_a) sqrt(2 (h_a - h(p_t, s_a))) (spec 02 §4.3)",
                "cases": out,
            },
            indent=1,
        )
        + "\n"
    )
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
