# Spec 08 — Meshing, result store, CLI, application (`res-mesh`, `res-io`, `res-cli`, `app/`)

## 1. Meshing

### 1.1 1D
Per pipe: uniform or geometric-graded cells (spec 02 §2.3). Chamber/nozzle quasi-1D: cells clustered at the throat with a tanh distribution; area at faces from the contour.

### 1.2 Axisymmetric structured multi-block (L2 gas)
Blocks: chamber+nozzle (wall-fitted), plume core, plume outer/ambient. Interior nodes by transfinite interpolation from the four boundary curves `X_b, X_t, X_l, X_r` (ξ, η ∈ [0,1]):
```
X(ξ,η) = (1−η) X_b(ξ) + η X_t(ξ) + (1−ξ) X_l(η) + ξ X_r(η)
       − [ (1−ξ)(1−η) X_00 + ξ(1−η) X_10 + (1−ξ)η X_01 + ξη X_11 ]
```
Wall clustering (one-sided tanh, wall at η = 1): `s(η) = 1 + tanh(δ (η − 1))/tanh(δ)`; solve `δ` for the target first-cell height. Optional Laplace/Thomas–Middlecoff elliptic smoothing (≤ 200 SOR sweeps).

First-cell height estimate for target `y⁺`:
```
C_f ≈ 0.026 Re_x^(−1/7),   τ_w = ½ C_f ρ_e u_e²,   u_τ = √(τ_w/ρ_w),   Δy_1 = y⁺ μ_w/(ρ_w u_τ)
```
evaluated at the throat with L1 values. Quality gates: skewness angle > 20°, growth ≤ 1.2 (wall-normal) and ≤ 1.3 (streamwise), aspect ratio ≤ 10⁴ at the wall.

### 1.3 Swept hex (L2 solid)
2D cross-section of the half channel period (hot wall, rib, close-out) as structured patches; swept along the wall contour with per-station geometry (channel width/height vary axially). Cells conform at the hot-gas surface to the gas mesh axial spacing (or use conservative interpolation of heat flux).

### 1.4 Grid convergence
Three grids with refinement ratio `r` (≥ 1.3); for a result `f` (fine = 1):
```
p = ln((f_3 − f_2)/(f_2 − f_1)) / ln r
GCI_fine = F_s |(f_2 − f_1)/f_1| / (r^p − 1),    F_s = 1.25
```
`res mesh study` automates this and stores the GCI with the result.

### 1.5 Unstructured
Gmsh (`.msh` v4) import for manifolds and L3 case generation only.

## 2. Result store

A directory:
```
run_0001/
  manifest.json          schema, engine.json copy, run config, git hash, solver versions, table hashes, wall time
  series/                0D time series: one array per signal (time base shared per cadence group)
  fields1d/<pipe>/       arrays [n_frames × n_cells] per variable + x coordinates
  fields2d/<block>/      arrays [n_frames × ni × nj] per variable + grid
  fields3d/<solid>/      arrays [n_frames × n_cells] + mesh
  events.json            controller state changes, redlines, solver warnings (with time)
  rom/                   optional ROM bases and interpolants
```
Arrays: little-endian `f32` (fields) or `f64` (series), chunked along time (default 64 frames), zstd level 3; each array has a JSON sidecar `{dtype, shape, chunk, units, min, max}`. Field frames are stored at an output cadence independent of the solver step. `res export --vtk` writes `.vts/.vtu` + `.pvd` time collections.

## 3. CLI (`res`)

| Command | Purpose |
|---|---|
| `res validate engine.json` | Schema and connectivity checks |
| `res design cycle <requirements.yaml>` | Cycle sizing → new engine directory (spec 07 §3.1) |
| `res design injector|pump|turbine <spec.yaml>` | Component design tools |
| `res mesh <engine.json> [--study]` | Generate/inspect meshes |
| `res steady <engine.json>` | Steady solve; throttle/altitude sweeps with `--sweep` |
| `res run <engine.json> --config run.yaml` | Transient job → result store |
| `res l2 <engine.json> --component <id> --points <file>` | L2 solves at operating points |
| `res rom build <runs…>` | Build ROM |
| `res vv run <case|all>` | Verification/validation suite |
| `res export --vtk <run>` | ParaView export |
| `res serve [--port 7878]` | Local HTTP API for the app: list/launch jobs, stream progress, serve result chunks |

Jobs checkpoint every N minutes (restartable) and write progress + residual histories that the app can plot live.

## 4. Application

Layout: left palette/tree, center tabbed **Schematic (2D)** / **Engine (3D)**, right inspector (parameters of the selection), bottom timeline + plots. Modes: **Design** (edit graph, run design tools), **Run** (configure and launch jobs, monitor), **Playback**.

### 4.1 2D schematic
- P&ID-style symbols per component type; ports typed and colour-coded (ox, fuel, hot gas, pressurant, shaft, signal).
- Edit: drag from palette, connect ports (type-checked), parameter forms generated from the component schema, undo/redo, validation panel.
- Playback: line colour by selectable variable (fluid, p, T, phase, ṁ), line thickness by ṁ, animated dashes with speed ∝ velocity, valve glyphs show stroke, value badges on hover/pin, controller state banner, click any port to add its signal to a plot.

### 4.2 3D engine view
Procedural geometry from `engine.json` (no CAD import in v1):
- Chamber/nozzle: lathe of the contour; cutaway slider; cooling channels as instanced swept geometry; injector face and elements.
- Turbopump: inducer/impeller/turbine blades from spec 06 §4, volutes, shaft; exploded view.
- Lines: tubes along auto-routed splines between port anchors (user-adjustable control points stored in the graph's `layout3d`); valves and tanks as parametric bodies.
- Overlays: wall temperature and heat flux as vertex colours; axisymmetric gas fields on the cutaway plane; plume by ray-marching the axisymmetric field (sample a 2D texture at `(x, √(y²+z²))`), emission from temperature; L1-only runs use a simplified plume from exit conditions (expansion state from `p_e/p_a`).
- Selection is shared with the schematic; rotating parts animate with shaft speed (scaled).

### 4.3 Timeline and plots
Scrub/play at variable speed (default slow motion for start transients), event markers from `events.json`, multiple stacked strip charts, axial-profile plots (wall temperature, heat flux, pressure vs x) following the scrub time, export CSV/PNG.

### 4.4 Design wizards
Cycle sizing, injector, pump, turbine: form → call `res design …` → preview results (performance summary, generated geometry, warnings) → accept into the graph.

### 4.5 Rules
No physics in the app. All numbers shown come from the result store or CLI output. Reference engines are labelled "-like" with a note that internal parameters are fitted, not published.
