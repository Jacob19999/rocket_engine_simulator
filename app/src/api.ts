import { decompress } from "fzstd";
import type { ArrayMeta, ComponentSpec, EngineComponent, Port } from "./types";

export async function getJSON<T>(url: string, init?: RequestInit): Promise<T> {
  const r = await fetch(url, init);
  if (!r.ok) {
    const body = (await r.json().catch(() => null)) as { error?: string } | null;
    throw new Error(body?.error ?? `${r.status} ${r.statusText}`);
  }
  return (await r.json()) as T;
}

export function postJSON<T>(url: string, body: unknown): Promise<T> {
  return getJSON<T>(url, { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
}

const arrayCache = new Map<string, Promise<Float64Array>>();

/**
 * Load a result-store array (spec 08 §2): JSON sidecar + `.bin` of concatenated
 * zstd frames, one per chunk. Values are returned as float64 whatever the
 * stored dtype.
 */
export function loadArray(run: string, rel: string): Promise<Float64Array> {
  const key = `${run}/${rel}`;
  let p = arrayCache.get(key);
  if (!p) {
    p = fetchArray(run, rel);
    arrayCache.set(key, p);
    p.catch(() => arrayCache.delete(key));
  }
  return p;
}

async function fetchArray(run: string, rel: string): Promise<Float64Array> {
  const base = `/api/runs/${encodeURIComponent(run)}/file/${rel.split("/").map(encodeURIComponent).join("/")}`;
  const meta = await getJSON<ArrayMeta>(`${base}.json`);
  const r = await fetch(`${base}.bin`);
  if (!r.ok) throw new Error(`${rel}.bin: ${r.status}`);
  const buf = new Uint8Array(await r.arrayBuffer());
  const width = meta.dtype === "f32" ? 4 : 8;
  const out = new Float64Array(meta.shape.reduce((a, b) => a * b, 1));
  let pos = 0;
  for (const c of meta.chunks) {
    const raw = decompress(buf.subarray(c.offset, c.offset + c.size));
    const view = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
    const n = raw.byteLength / width;
    for (let i = 0; i < n; i++) {
      out[pos++] = width === 4 ? view.getFloat32(4 * i, true) : view.getFloat64(8 * i, true);
    }
  }
  return out;
}

/** Ports of a component instance, expanding counted families (p1..pn, s1..sn). */
export function portsOf(spec: ComponentSpec | undefined, c: EngineComponent): Port[] {
  if (!spec) return [];
  const ports: Port[] = spec.ports.map((p) => ({ name: p.name, kind: p.kind }));
  const d = spec.dynamic_ports;
  if (d) {
    const raw = c.params[d.count_param];
    const n = typeof raw === "number" ? raw : d.default_count;
    for (let k = 1; k <= n; k++) ports.push({ name: `${d.prefix}${k}`, kind: d.kind });
  }
  return ports;
}

/** Index of the last sample at or before `t` in a sorted time base. */
export function sampleIndex(time: Float64Array, t: number): number {
  let lo = 0;
  let hi = time.length - 1;
  if (hi < 0) return 0;
  while (lo < hi) {
    const mid = (lo + hi + 1) >> 1;
    if (time[mid] <= t) lo = mid;
    else hi = mid - 1;
  }
  return lo;
}

/** Engineering formatting with SI prefixes for the units the store uses. */
export function formatValue(v: number | undefined, units: string): string {
  if (v === undefined || !Number.isFinite(v)) return "–";
  if (units === "Pa") {
    const a = Math.abs(v);
    if (a >= 1e6) return `${(v / 1e6).toFixed(3)} MPa`;
    if (a >= 1e3) return `${(v / 1e3).toFixed(2)} kPa`;
    return `${v.toFixed(1)} Pa`;
  }
  const a = Math.abs(v);
  const text = a !== 0 && (a >= 1e5 || a < 1e-3) ? v.toExponential(3) : v.toPrecision(4);
  return units ? `${text} ${units}` : text;
}
