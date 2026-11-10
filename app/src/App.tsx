import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { formatValue, getJSON, loadArray, portsOf, postJSON, sampleIndex } from "./api";
import { Plot, type PlotSeries } from "./Plot";
import { Schematic } from "./Schematic";
import type { ComponentSpec, EngineListItem, EngineResponse, Manifest, Registry, RunEvent, RunListItem, SignalInfo } from "./types";

const SPEEDS = [0.05, 0.25, 1, 4];

export function App() {
  const [error, setError] = useState<string | null>(null);
  const [registry, setRegistry] = useState<Registry | null>(null);
  const [engines, setEngines] = useState<EngineListItem[]>([]);
  const [enginePath, setEnginePath] = useState<string | null>(null);
  const [engineResp, setEngineResp] = useState<EngineResponse | null>(null);
  const [runs, setRuns] = useState<RunListItem[]>([]);
  const [runId, setRunId] = useState<string | null>(null);
  const [manifest, setManifest] = useState<Manifest | null>(null);
  const [events, setEvents] = useState<RunEvent[]>([]);
  const [time, setTime] = useState<Float64Array | null>(null);
  const [data, setData] = useState<Map<string, Float64Array>>(new Map());
  const [selected, setSelected] = useState<string | null>(null);
  const [pinned, setPinned] = useState<string[]>([]);
  const [tab, setTab] = useState<"schematic" | "engine3d">("schematic");
  const [t, setT] = useState(0);
  const [playing, setPlaying] = useState(false);
  const [speed, setSpeed] = useState(0.25);
  const [busy, setBusy] = useState(false);

  const fail = useCallback((e: unknown) => setError(e instanceof Error ? e.message : String(e)), []);

  // ---- static data
  useEffect(() => {
    getJSON<Registry>("/api/schema").then(setRegistry, fail);
    getJSON<EngineListItem[]>("/api/engines").then((list) => {
      setEngines(list);
      setEnginePath((p) => p ?? list[0]?.path ?? null);
    }, fail);
  }, [fail]);

  const refreshRuns = useCallback(() => getJSON<RunListItem[]>("/api/runs").then(setRuns, fail), [fail]);
  useEffect(() => void refreshRuns(), [refreshRuns]);

  useEffect(() => {
    if (!enginePath) return;
    setEngineResp(null);
    getJSON<EngineResponse>(`/api/engine?path=${encodeURIComponent(enginePath)}`).then(setEngineResp, fail);
  }, [enginePath, fail]);

  const engine = engineResp?.engine ?? null;
  const specs = useMemo(() => new Map<string, ComponentSpec>((registry?.components ?? []).map((c) => [c.type, c])), [registry]);

  // runs of the selected engine; default to the newest
  const engineRuns = useMemo(() => runs.filter((r) => r.name === engine?.name && r.status === "complete"), [runs, engine]);
  useEffect(() => {
    setRunId((cur) => (cur && engineRuns.some((r) => r.id === cur) ? cur : (engineRuns[engineRuns.length - 1]?.id ?? null)));
  }, [engineRuns]);

  // ---- result store
  useEffect(() => {
    setManifest(null);
    setTime(null);
    setData(new Map());
    setEvents([]);
    setPlaying(false);
    setT(0);
    if (!runId) return;
    let live = true;
    (async () => {
      const m = await getJSON<Manifest>(`/api/runs/${runId}/manifest`);
      const ev = await getJSON<RunEvent[]>(`/api/runs/${runId}/events`);
      const group = m.series.main;
      const tb = group ? await loadArray(runId, group.time) : null;
      if (live) {
        setManifest(m);
        setEvents(ev);
        setTime(tb);
      }
    })().catch(fail);
    return () => {
      live = false;
    };
  }, [runId, fail]);

  const signals = useMemo(() => new Map<string, SignalInfo>((manifest?.series.main?.signals ?? []).map((s) => [s.name, s])), [manifest]);

  // Signals the schematic needs at every frame: p and ṁ on the `a` side of each
  // connection, the first fluid port of each component, valve strokes, sensors.
  const wanted = useMemo(() => {
    const names = new Set<string>(pinned);
    if (engine) {
      for (const c of engine.connections) {
        names.add(`${c.a}.p`);
        names.add(`${c.a}.mdot`);
      }
      for (const c of engine.components) {
        const ports = portsOf(specs.get(c.type), c);
        const first = ports.find((p) => p.kind === "fluid");
        if (first) names.add(`${c.id}.${first.name}.p`);
        names.add(`${c.id}.position`);
        names.add(c.id);
        if (c.id === selected) for (const p of ports) for (const q of ["p", "mdot", "T"]) names.add(`${c.id}.${p.name}.${q}`);
      }
    }
    return [...names].filter((n) => signals.has(n));
  }, [engine, specs, signals, pinned, selected]);

  useEffect(() => {
    if (!runId) return;
    const missing = wanted.filter((n) => !data.has(n));
    if (missing.length === 0) return;
    let live = true;
    Promise.all(missing.map((n) => loadArray(runId, signals.get(n)!.path).then((a) => [n, a] as const)))
      .then((loaded) => {
        if (live) setData((prev) => new Map([...prev, ...loaded]));
      })
      .catch(fail);
    return () => {
      live = false;
    };
  }, [runId, wanted, signals, data, fail]);

  // ---- playback clock
  const tEnd = time && time.length > 0 ? time[time.length - 1] : 0;
  const clock = useRef({ t, speed, tEnd });
  clock.current = { t, speed, tEnd };
  useEffect(() => {
    if (!playing) return;
    let raf = 0;
    let last = performance.now();
    const tick = (nowMs: number) => {
      const c = clock.current;
      const next = c.t + ((nowMs - last) / 1000) * c.speed;
      last = nowMs;
      if (next >= c.tEnd) {
        setT(c.tEnd);
        setPlaying(false);
        return;
      }
      setT(next);
      raf = requestAnimationFrame(tick);
    };
    raf = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(raf);
  }, [playing]);

  const index = time ? sampleIndex(time, t) : 0;
  const value = useCallback((name: string) => data.get(name)?.[index], [data, index]);

  const { pMax, mdotMax } = useMemo(() => {
    let p = 1;
    let m = 1e-9;
    for (const [name, arr] of data) {
      const isP = name.endsWith(".p");
      if (!isP && !name.endsWith(".mdot")) continue;
      for (let i = 0; i < arr.length; i++) {
        const v = Math.abs(arr[i]);
        if (isP) p = Math.max(p, v);
        else m = Math.max(m, v);
      }
    }
    return { pMax: p, mdotMax: m };
  }, [data]);

  const plotSeries: PlotSeries[] = useMemo(
    () => pinned.flatMap((n) => (data.has(n) && signals.has(n) ? [{ name: n, units: signals.get(n)!.units, values: data.get(n)! }] : [])),
    [pinned, data, signals],
  );

  const togglePin = (name: string) => setPinned((p) => (p.includes(name) ? p.filter((x) => x !== name) : [...p, name]));

  const newRun = async () => {
    if (!enginePath) return;
    setBusy(true);
    try {
      const { job, run } = await postJSON<{ job: number; run: string }>("/api/jobs", { engine: enginePath, dummy: true });
      for (;;) {
        await new Promise((r) => setTimeout(r, 150));
        const jobs = await getJSON<{ id: number; status: string; message: string }[]>("/api/jobs");
        const j = jobs.find((x) => x.id === job);
        if (!j || j.status === "failed") throw new Error(j?.message || "job failed");
        if (j.status === "complete") break;
      }
      await refreshRuns();
      setRunId(run);
    } catch (e) {
      fail(e);
    } finally {
      setBusy(false);
    }
  };

  const sel = engine?.components.find((c) => c.id === selected) ?? null;
  const selPorts = sel ? portsOf(specs.get(sel.type), sel) : [];
  const issues = engineResp?.report.issues ?? [];
  const state = [...events].reverse().find((e) => e.kind === "controller" && e.t <= t);

  return (
    <div className="app">
      <header>
        <h1>Rocket Engine Simulator</h1>
        <label>
          Engine
          <select value={enginePath ?? ""} onChange={(e) => setEnginePath(e.target.value)}>
            {engines.map((e) => (
              <option key={e.path} value={e.path}>
                {e.name}
              </option>
            ))}
          </select>
        </label>
        <label>
          Run
          <select value={runId ?? ""} onChange={(e) => setRunId(e.target.value || null)} disabled={engineRuns.length === 0}>
            {engineRuns.length === 0 && <option value="">no runs</option>}
            {engineRuns.map((r) => (
              <option key={r.id} value={r.id}>
                {r.id} · {r.created_utc.replace("T", " ").replace("Z", "")}
              </option>
            ))}
          </select>
        </label>
        <button onClick={newRun} disabled={busy || !engine} title="No solver exists before Phase 1: this writes synthetic placeholder data">
          {busy ? "Running…" : "New synthetic run"}
        </button>
        <span className="mode">Playback</span>
      </header>

      {manifest?.synthetic && <div className="banner">Synthetic placeholder data — not a simulation. No physics solver exists yet (Phase 1).</div>}
      {error && (
        <div className="banner err" onClick={() => setError(null)}>
          {error} (is <code>res serve</code> running?) — click to dismiss
        </div>
      )}

      <aside className="left">
        <h2>Components</h2>
        <ul className="tree">
          {engine?.components.map((c) => (
            <li key={c.id} className={c.id === selected ? "selected" : ""} onClick={() => setSelected(c.id)}>
              <span>{c.id}</span>
              <em>{c.type}</em>
            </li>
          ))}
        </ul>
        <h2>Validation</h2>
        <ul className="issues">
          {issues.length === 0 && <li className="ok">no issues</li>}
          {issues.map((i, k) => (
            <li key={k} className={i.severity} onClick={() => i.component && setSelected(i.component)}>
              {i.message}
            </li>
          ))}
        </ul>
      </aside>

      <main>
        <nav className="tabs">
          <button className={tab === "schematic" ? "on" : ""} onClick={() => setTab("schematic")}>
            Schematic (2D)
          </button>
          <button className={tab === "engine3d" ? "on" : ""} onClick={() => setTab("engine3d")}>
            Engine (3D)
          </button>
          {state && <span className="state">{state.message}</span>}
        </nav>
        <div className="canvas">
          {tab === "schematic" && engine && registry && <Schematic key={engine.name} engine={engine} specs={specs} selected={selected} onSelect={setSelected} value={value} pMax={pMax} mdotMax={mdotMax} />}
          {tab === "engine3d" && <div className="hint">The 3D engine view is built in Phase 7 (procedural geometry from engine.json).</div>}
        </div>
      </main>

      <aside className="right">
        <h2>Inspector</h2>
        {!sel && <div className="hint">Select a component.</div>}
        {sel && (
          <>
            <div className="sel-title">
              {sel.id} <em>{sel.type}</em> <em>{sel.level}</em>
            </div>
            <p className="doc">
              {specs.get(sel.type)?.doc} <span>spec {specs.get(sel.type)?.spec}</span>
            </p>
            <h3>Parameters</h3>
            <table>
              <tbody>
                {Object.entries(sel.params).map(([k, v]) => {
                  const unit = specs.get(sel.type)?.params.find((p) => p.name === k)?.unit;
                  return (
                    <tr key={k}>
                      <td>{k}</td>
                      <td>
                        {typeof v === "object" ? JSON.stringify(v) : String(v)} {unit}
                      </td>
                    </tr>
                  );
                })}
                {Object.keys(sel.params).length === 0 && (
                  <tr>
                    <td colSpan={2}>none</td>
                  </tr>
                )}
              </tbody>
            </table>
            <h3>Signals at t = {t.toFixed(3)} s</h3>
            <table>
              <tbody>
                {[...selPorts.flatMap((p) => ["p", "mdot", "T"].map((q) => `${sel.id}.${p.name}.${q}`)), `${sel.id}.position`, sel.id]
                  .filter((n) => signals.has(n))
                  .map((n) => (
                    <tr key={n} className={pinned.includes(n) ? "pinned" : ""} onClick={() => togglePin(n)} title="Click to plot">
                      <td>{n.startsWith(`${sel.id}.`) ? n.slice(sel.id.length + 1) : n}</td>
                      <td>{formatValue(value(n), signals.get(n)!.units)}</td>
                    </tr>
                  ))}
              </tbody>
            </table>
            {signals.size === 0 && <div className="hint">No run loaded.</div>}
          </>
        )}
      </aside>

      <footer>
        <div className="transport">
          <button onClick={() => (t >= tEnd ? (setT(0), setPlaying(true)) : setPlaying((p) => !p))} disabled={!time}>
            {playing ? "Pause" : "Play"}
          </button>
          <select value={speed} onChange={(e) => setSpeed(Number(e.target.value))} title="Playback speed">
            {SPEEDS.map((s) => (
              <option key={s} value={s}>
                {s}×
              </option>
            ))}
          </select>
          <div className="scrub">
            <input type="range" min={0} max={tEnd || 1} step={(tEnd || 1) / 2000} value={t} onChange={(e) => setT(Number(e.target.value))} disabled={!time} />
            {tEnd > 0 && events.map((e, k) => <i key={k} className={`ev k-${e.kind}`} style={{ left: `${(100 * e.t) / tEnd}%` }} title={`${e.t.toFixed(3)} s — ${e.message}`} />)}
          </div>
          <span className="clock">
            {t.toFixed(3)} / {tEnd.toFixed(3)} s
          </span>
        </div>
        {time ? <Plot time={time} series={plotSeries} t={t} onSeek={(x) => setT(Math.min(Math.max(x, 0), tEnd))} /> : <div className="plot"><div className="hint">No run loaded. Use “New synthetic run”.</div></div>}
      </footer>
    </div>
  );
}
