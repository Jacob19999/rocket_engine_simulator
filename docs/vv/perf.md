# Performance record

PLAN §3 asks for measurements at Phases 1, 4 and 5 against the budget
targets. All numbers are wall time of release builds on a single thread
(no `rayon` yet), Windows 11 x86-64 development machine with 24 logical
processors, `rustc 1.89.0`.

## Phase 1 (2026-11-10)

| PLAN target | Target | Measured | Case |
|---|---|---|---|
| L1 explicit water-hammer window, 0.2 s simulated | < 2 min | 3.6 s for 0.39 s simulated (incl. the initial steady solve) | V4: LOX line, 200 cells, 7 217 SSP-RK3 steps |
| L1 whole-engine transient, 5 s simulated, implicit | < 5 min | 7.7 s (implicit), 8.5 s (auto), 21.0 s (explicit) | `cold_flow_demo`, 5 s with the main valve open from 0.1 s to 4.5 s |

The second row is **not** a whole engine: no engine with turbomachinery and
combustion exists before Phases 2–3. `cold_flow_demo` has one 40-cell line,
four nodes (tank, manifold, two ambient boundaries) and three branches
(relief valve, pneumatic main valve, injector). Step counts for the 5 s run:

| Mode | Steps | Rejected | Wall time |
|---|---|---|---|
| implicit (BDF2) | 3 307 | 721 | 7.7 s |
| auto (implicit, explicit 50 ms after each command) | 7 035 (3 683 explicit) | 770 | 8.5 s |
| explicit (SSP-RK3, CFL 0.5) | 184 126 | 0 | 21.0 s |

Times include writing the result store: 5 000 series samples and 1 000
field frames, each recorded sample costing one right-hand-side evaluation.

Other timings from the V&V suite (`res vv run phase1`, 30 s in total): V1
four grids 0.2 s; V2 4 × 10⁴ steps 25 s (half of them BDF2 steps with a
Jacobian each); V3 0.2 s; V5 < 0.1 s; V6 0.6 s.

### Where the time goes

* Property lookups dominate the right-hand side: one per cell and two per
  interior face per evaluation, plus a transport lookup per cell with
  friction.
* The implicit Jacobian is built by colored finite differences: about 15
  colors for a pipe network (5-cell stencil × 3 variables), i.e. ~15
  right-hand-side evaluations per Jacobian. An analytic Jacobian of the
  flux, or reuse across steps, is the main implicit speed-up still open.
* Reasonable next steps when whole engines exist: `rayon` over pipes with
  fixed chunking (PLAN §5 rule 7), and a cheaper error norm.
