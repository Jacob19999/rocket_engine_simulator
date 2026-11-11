# Rocket Engine Simulator

Design and simulate liquid rocket engines with physics-based solvers. The
build brief is [PLAN.md](PLAN.md) and [docs/spec/](docs/spec/); recorded
deviations are in [docs/spec/ERRATA.md](docs/spec/ERRATA.md).

**Status: Phase 1 (L1 flow network) complete.** Feed systems made of tanks,
lines, junctions, orifices, injectors and valves run as real-fluid,
two-phase, transient simulations (`res run`). Combustion chambers and
nozzles are Phase 2, turbomachinery Phase 3. See
[docs/vv/phase1.md](docs/vv/phase1.md) (acceptance V1–V6) and
[docs/vv/phase0.md](docs/vv/phase0.md) for what was verified, and
[docs/vv/perf.md](docs/vv/perf.md) for timings.

## Prerequisites (Windows 11)

* Rust `stable-x86_64-pc-windows-msvc` and Visual Studio Build Tools (C++ workload)
* [uv](https://docs.astral.sh/uv/) (Python tools; installs Python and CoolProp itself)
* Node.js LTS (app)

## Build and test

```powershell
# 1. property tables (build artifacts, ~64 MB per fluid, not in git)
uv run --project tools python tools/gen_fluid_tables.py

# 2. solvers and CLI
cargo test --workspace --release
cargo run --release -p res-cli -- vv run all

# 3. app
cd app; npm ci; npm run build; cd ..
cargo run --release -p res-cli -- serve      # then open http://127.0.0.1:7878
```

For app development run `cargo run --release -p res-cli -- serve` and, in
`app/`, `npm run dev` (Vite proxies `/api` to the server).

`tools/gen_vv_hem.py` regenerates the CoolProp reference of V&V case V6(b)
(`cases/vv/V6/hem_reference.json`, committed).

## Layout

| Path | Contents |
|---|---|
| `crates/res-core` | units, engine graph (`engine.json`) schema, component registry, validation |
| `crates/res-props` | real-fluid property tables in `(ρ, e)` with a two-phase dome; ideal gas |
| `crates/res-valve` | restriction laws (liquid/cavitating, gas, HEM, Dyer), valve characteristics, actuators |
| `crates/res-net1d` | L1 network: AUSM⁺-up pipes, junctions, tanks, branches; SSP-RK3, BDF2, steady state |
| `crates/res-io` | result store: manifest + zstd-compressed chunked arrays |
| `crates/res-cli` | the `res` binary: `validate`, `schema`, `props`, `run`, `vv`, `serve` |
| `tools/` | Python table and reference generators (CoolProp); never linked into Rust |
| `data/` | generated tables, table index with citations, surrogate and valve defaults |
| `cases/engines/` | engine definitions (`cold_flow_demo` runs at L1) |
| `cases/vv/` | verification cases V1–V6: inputs, references, criteria |
| `app/` | React application (no physics: edits graphs, launches jobs, renders results) |

## CLI

```powershell
res validate cases/engines/cold_flow_demo/engine.json
res props O2 --p 3e6 --t 90
res run cases/engines/cold_flow_demo/engine.json        # L1 run, uses run.yaml next to the engine
res run cases/engines/pressure_fed_demo/engine.json --dummy   # synthetic placeholder (chamber is Phase 2)
res vv run phase1        # V1–V6; also: tables, V1 … V6, all
res serve --port 7878
```

A run configuration (`run.yaml`) sets `t_end`, `dt_out`, `field_dt_out`,
`mode` (`explicit`, `implicit`, `auto`), solver tolerances, `initial_steady`
and timed valve `commands` (`{t, set: <valve>.cmd, value}` or
`{t, ramp: <valve>.cmd, to, rate}`) until the Phase 2 controller exists.
