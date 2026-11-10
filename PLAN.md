# Rocket Engine Simulator — Master Plan

Status: specification only. No code exists yet. This file plus `docs/spec/*.md` is the complete build brief for an implementing agent.

## 1. Product

A desktop/web tool to design and simulate liquid rocket engines with physics-based, mesh-resolved solvers.

| # | Requirement | Where specified |
|---|---|---|
| 1 | 3D view of engine and components; 2D schematic | spec 08 |
| 2 | Liquid engines: gas-generator (Merlin-1D-like) and full-flow staged combustion (Raptor-like) | spec 09 |
| 3 | User designs their own engines | spec 01 (graph), 05, 06, 07 (sizing) |
| 4 | Physically based flow of cryogenic liquids, gases, two-phase | spec 01, 02 |
| 5 | Engine controller, valve actuation with realistic dynamics | spec 02 §6, 07 §1 |
| 6 | Combustion and nozzle with ambient pressure effects | spec 03 |
| 7 | Material heat transfer (regenerative cooling) | spec 04 |
| 8 | Injector design, turbomachinery design | spec 05, 06 |

Simulation is **offline**: a solver job writes a result store; the app plays it back. Real time is achieved later with reduced-order models (spec 07 §4).

Non-goals: solid/hybrid motors, 3D LES of full engine, structural FEA beyond wall thermal stress, flight dynamics.

## 2. Architecture

```
            engine.json  (single source of truth: components, ports, connections, params)
                 │
   ┌─────────────┼──────────────────────────────┐
   │             │                              │
 Designer     Mesher (res-mesh)           Design tools
 (app)           │                        (injector, turbo, cycle sizing)
                 ▼
          Orchestrator (res-couple)  ◄── controller (res-control)
        ┌────────┼─────────┬──────────┐
       L1       L2        L2         L3 adapters
     net1d     axi       cht       (OpenFOAM/SU2)
        └────────┴────┬────┴──────────┘
                      ▼
               result store (res-io)  ──►  ROM builder ──► real-time model
                      │
                      ▼
          Playback app: 2D schematic + 3D viewer + plots
```

### Fidelity ladder

| Level | Model | Scope |
|---|---|---|
| L1 | 1D finite-volume, real-fluid, two-phase, transient; quasi-1D reacting chamber/nozzle; meanline turbomachinery maps | Whole engine, monolithic implicit/explicit system |
| L2 | 2D axisymmetric reacting RANS (chamber, preburner, nozzle + ambient); 3D transient wall conduction with 1D coolant | Per component, co-simulated or run at operating points |
| L3 | External 3D CFD (single injector element, pump/turbine passage) | Optional; case generation + import |
| ROM | POD + interpolation of L2/L3 results | Real-time playback and what-if |

Each component in `engine.json` declares its level. L1 must always exist for every component (it is the fallback and the initial condition for L2).

## 3. Technology

| Part | Choice | Notes |
|---|---|---|
| Solvers | Rust workspace (stable toolchain) | `faer` for dense/sparse LU, `rayon` for parallel loops, `serde` for IO |
| Table generation | Python 3.11+ (`uv` project in `tools/`) with CoolProp, Cantera | Never linked into Rust; outputs binary tables |
| Result store | Directory: `manifest.json` + zstd-compressed little-endian array chunks | Readable from Rust, Python and the browser; `res export --vtk` for ParaView |
| App | Vite + React + TypeScript; `@xyflow/react` (2D); `three` + `@react-three/fiber` (3D); `uplot` (plots) | Talks to `res serve` (local HTTP) |
| L3 | SU2 (native Windows) / OpenFOAM (via WSL2) through generated case directories | Optional, not required for any acceptance test before Phase 9 |

In-house time integrators (SSP-RK3, BDF2/ESDIRK + Newton) are specified in spec 02; do not add SUNDIALS/PETSc FFI unless a phase explicitly needs it.

### Target hardware and compute budget

Target machine: AMD Ryzen 9 9900X (12 cores / 24 threads), 64 GB RAM, NVIDIA RTX 5070 (12 GB VRAM). OS: **Windows 11 (x86-64)**. Windows is the primary build, test and performance platform; macOS is a secondary development platform only (this repository was created on macOS), so the workspace must also compile there, without the `gpu` feature.

Windows requirements:
- Rust `stable-x86_64-pc-windows-msvc` with Visual Studio Build Tools (MSVC + Windows SDK). No dependency may require MSYS/MinGW or a Unix shell to build.
- All tooling is invoked through `cargo`, `uv` and `npm` scripts that work in PowerShell; no bash-only scripts. Use `std::path` everywhere, never hard-coded `/` separators; keep result-store paths short (long-path limit).
- CI runs on `windows-latest` (required) and `macos-latest` (compile + unit tests).
- Python tools: CoolProp and Cantera from PyPI wheels (both ship Windows builds) under `uv`.
- CUDA (Phase 9): NVIDIA driver + CUDA Toolkit for Windows; `cudarc` with dynamic loading so the non-GPU build has no CUDA dependency.
- L3 external solvers: OpenFOAM runs under WSL2 (Ubuntu) on Windows; the adapter writes the case to a WSL-accessible path and launches via `wsl.exe`. SU2 has native Windows binaries and is the preferred first L3 backend.
- `res serve` binds to `127.0.0.1` only.

- **CPU first.** All solvers are f64 and parallelized with `rayon` (12 physical cores; pin to physical cores, not SMT threads, for memory-bound loops). Parameter sweeps run several single-case jobs concurrently (default 6 jobs × 2 threads).
- **GPU for solvers is a Phase 9 option**, behind a `gpu` cargo feature: CUDA via `cudarc`, f64, for `res-axi` (multicolor point-implicit instead of LU-SGS, which is sequential) and `res-cht` (Jacobi/Chebyshev-preconditioned CG). WGSL has no f64, so `wgpu` compute is not used for physics. Main payoff is batched operating-point sweeps for ROM training.
- **GPU for rendering** from Phase 0: WebGL2/WebGPU in the app; axisymmetric volume ray-marching of plume fields.
- **Memory.** L1/L2 cases are < 2 GB. 3D CHT sector meshes up to ~5 M cells fit in RAM; GPU CHT up to ~2 M cells in 12 GB. L3 external RANS is practical to ~5 M cells (64 GB).

Budget targets (estimates; measure and record in `docs/vv/perf.md` at Phases 1, 4, 5):

| Job | Target wall time |
|---|---|
| L1 whole-engine transient, 5 s simulated, implicit | < 5 min |
| L1 explicit water-hammer window, 0.2 s simulated | < 2 min |
| L2 steady chamber+nozzle, 50–100 k cells, flamelet | 10–40 min |
| L2 operating map, 60 points | overnight (CPU), < 3 h (GPU batch, Phase 9) |
| CHT sector, 1 M cells, 10 s transient | < 30 min |
| L3 single-passage RANS, 3 M cells (OpenFOAM) | 6–24 h |
| LES of injector/chamber | out of scope on this machine |

## 4. Repository layout

```
PLAN.md
docs/spec/                 specifications (this brief)
crates/
  res-core/                units, errors, engine graph schema, component registry
  res-props/               fluid/EOS table lookup, ideal-gas mixtures, transport
  res-thermochem/          equilibrium/flamelet table lookup, nozzle relations
  res-net1d/               L1 network solver (pipes, junctions, branches, tanks)
  res-valve/               valve flow + actuator models
  res-turbo/               pump/turbine meanline, maps, shaft, rotor checks
  res-injector/            injector element design + stability tools
  res-axi/                 L2 axisymmetric reacting RANS solver
  res-cht/                 L2 wall conduction + coolant coupling
  res-control/             sensors, sequencer, control laws, fault injection
  res-couple/              orchestrator, co-simulation, steady/design solver, ROM
  res-mesh/                contour generation, TFI/elliptic grids, swept hex, Gmsh IO
  res-io/                  result store, VTK export
  res-cli/                 `res` binary: run, sweep, design, mesh, export, serve
tools/                     Python: gen_fluid_tables.py, gen_equil_tables.py, gen_flamelets.py
data/                      generated tables (git-lfs or build artifact), materials DB, citations
cases/
  vv/                      verification & validation cases (spec 09)
  engines/                 gg_merlin_like/, ffsc_raptor_like/, pressure_fed_demo/
app/                       React application
```

## 5. Rules for the implementing agent

1. Read spec 01 first, then the spec for the phase being built. Implement equations exactly as written; if an equation appears wrong, stop and record the discrepancy in `docs/spec/ERRATA.md` with a derivation or citation before deviating.
2. **`[VERIFY]` protocol.** Any constant, correlation coefficient or engine datum tagged `[VERIFY]` is from memory of the cited source. Before hard-coding it, check the cited source; store the value in `data/` with a citation string. Untagged equations are standard forms but still require the verification tests in spec 09.
3. SI units internally with no exceptions. Unit conversion happens only at IO boundaries.
4. Every solver crate ships: unit tests, at least one verification case from spec 09, and a conservation check (mass, energy to 1e-10 relative per step for explicit, 1e-8 for implicit converged steps).
5. Every phase ends with its acceptance tests automated under `cargo test` or `res vv run <case>`; record results in `docs/vv/<phase>.md`.
6. No physics shortcuts that are not in the spec (no hidden relaxation, clipping or smoothing). Any limiter/floor must be a named, logged, configurable parameter.
7. Determinism: same inputs produce bitwise-identical outputs on the same machine (fixed thread chunking for reductions).
8. Keep the app free of physics. It only edits `engine.json`, launches jobs, and renders results.

## 6. Phases

Each phase is independently useful. Do them in order; phases 5–7 can overlap once phase 4 is done.

### Phase 0 — Foundations
- Cargo workspace, CI (fmt, clippy, test), Python `tools/` project.
- `res-core`: units, engine graph schema + validation (spec 01 §2).
- `res-io`: result store writer/reader; `res-cli` skeleton (`res run`, `res serve`).
- `tools/gen_fluid_tables.py` and `res-props` table lookup (spec 01 §3).
- App skeleton: load an `engine.json`, show schematic, play a dummy result.
- **Accept:** table lookup reproduces CoolProp p, T, c within 0.1% (single phase) and 0.5% (two-phase dome) on 10⁴ random points for O2, CH4, N2; graph round-trips losslessly.

### Phase 1 — L1 flow network
- `res-net1d`: FV pipes, junctions, boundary conditions, branch elements (orifice, HEM restriction), tanks; SSP-RK3 and BDF2 (spec 02).
- `res-valve`: flow characteristic + actuator models.
- **Accept:** V1–V6 in spec 09.

### Phase 2 — Thermochemistry, quasi-1D chamber, pressure-fed engine
- `tools/gen_equil_tables.py`, `res-thermochem`, nozzle relations, separation model (spec 03 §1–§4).
- Chamber/nozzle as reacting 1D domain in `res-net1d`; igniter; pressure-fed demo engine.
- `res-control` sequencer + PI loops (spec 07 §1).
- App: schematic playback with live values and plots.
- **Accept:** V7–V10.

### Phase 3 — Turbomachinery and gas-generator cycle
- `res-turbo`: pump and turbine meanline design, off-design maps, shaft (spec 06).
- Cycle sizing / steady solver in `res-couple` (spec 07 §3).
- `cases/engines/gg_merlin_like` with start and shutdown sequences.
- **Accept:** V11–V13; E1 in spec 09.

### Phase 4 — L2 axisymmetric solver
- `res-mesh`: contour, TFI, clustering; `res-axi`: spec 03 §5–§7.
- `tools/gen_flamelets.py`.
- **Accept:** V14–V18.

### Phase 5 — Conjugate heat transfer
- `res-cht` (spec 04), L1 "CHT-lite" station model and L2 3D sector conduction; partitioned coupling to `res-axi` and `res-net1d`.
- **Accept:** V19–V21.

### Phase 6 — Injector design
- `res-injector` (spec 05): element sizing, pattern, spray boundary condition for `res-axi`, stability tools.
- **Accept:** V22–V24.

### Phase 7 — 3D viewer and designer
- Procedural geometry, field playback, full graph editor, design wizards (spec 08).
- **Accept:** a new GG engine is created from the wizard, simulated, and played back without editing files by hand.

### Phase 8 — Full-flow staged combustion
- Preburners (ox-rich, fuel-rich), dual shafts, gas-gas main injector, `cases/engines/ffsc_raptor_like`.
- **Accept:** E2 in spec 09.

### Phase 9 — ROM, real time, L3 and advanced turbomachinery
- POD ROM pipeline, real-time engine model in the app (WASM build of L1 + ROM).
- OpenFOAM/SU2 adapters; throughflow; rotordynamics.
- **Accept:** ROM reproduces held-out L2 cases within 2% on thrust, 5% on peak heat flux; L1+ROM runs ≥ 1× real time for the GG engine.

## 7. Risks

- Scope is multi-year for one developer. Phases 0–3 are the minimum viable simulator.
- Real-gas reacting flow at ~300 bar (FFSC) converges poorly; Phase 4 starts with ideal-gas products and adds real-gas mixing only after V14–V18 pass.
- Merlin/Raptor internal geometry is not public. Reference engines are fitted to public performance (spec 09 §3) and must be labelled "-like" everywhere in the UI.
- High-frequency combustion instability is screened (spec 05 §6), not predicted.
