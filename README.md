# Rocket Engine Simulator

Design and simulate liquid rocket engines with physics-based solvers. The
build brief is [PLAN.md](PLAN.md) and [docs/spec/](docs/spec/); recorded
deviations are in [docs/spec/ERRATA.md](docs/spec/ERRATA.md).

**Status: Phase 0 (foundations) complete.** There is no flow solver yet — that
is Phase 1. See [docs/vv/phase0.md](docs/vv/phase0.md) for what was verified.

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

## Layout

| Path | Contents |
|---|---|
| `crates/res-core` | units, engine graph (`engine.json`) schema, component registry, validation |
| `crates/res-props` | real-fluid property tables in `(ρ, e)` with a two-phase dome |
| `crates/res-io` | result store: manifest + zstd-compressed chunked arrays |
| `crates/res-cli` | the `res` binary: `validate`, `schema`, `props`, `run`, `vv`, `serve` |
| `tools/` | Python table generators (CoolProp); never linked into Rust |
| `data/` | generated tables, table index with citations, surrogate definitions |
| `cases/engines/` | engine definitions |
| `app/` | React application (no physics: edits graphs, launches jobs, renders results) |

## CLI

```powershell
res validate cases/engines/pressure_fed_demo/engine.json
res props O2 --p 3e6 --t 90
res run cases/engines/pressure_fed_demo/engine.json --dummy   # synthetic placeholder result
res vv run tables
res serve --port 7878
```
