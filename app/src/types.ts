// Shapes of what `res serve` returns. The app holds no physics: every number
// it shows comes from the result store or from CLI output (spec 08 §4.5).

export type PortKind = "fluid" | "shaft" | "thermal" | "signal";

export interface PortSpec {
  name: string;
  kind: PortKind;
  doc: string;
}

export interface ParamSpec {
  name: string;
  unit: string;
  required: boolean;
  doc: string;
}

export interface ComponentSpec {
  type: string;
  doc: string;
  spec: string;
  ports: PortSpec[];
  dynamic_ports: { prefix: string; count_param: string; default_count: number; kind: PortKind } | null;
  params: ParamSpec[];
}

export interface Registry {
  components: ComponentSpec[];
}

export interface EngineComponent {
  id: string;
  type: string;
  level: string;
  params: Record<string, unknown>;
}

export interface Engine {
  schema: string;
  name: string;
  fluids: Record<string, string>;
  components: EngineComponent[];
  connections: { a: string; b: string }[];
  layout2d?: Record<string, [number, number]>;
  notes?: string;
}

export interface Issue {
  severity: "error" | "warning";
  code: string;
  message: string;
  component: string | null;
}

export interface EngineResponse {
  engine: Engine;
  report: { issues: Issue[] };
}

export interface EngineListItem {
  path: string;
  name: string;
  n_components: number;
}

export interface RunListItem {
  id: string;
  name: string;
  status: string;
  synthetic: boolean;
  created_utc: string;
}

export interface SignalInfo {
  name: string;
  path: string;
  units: string;
}

export interface Manifest {
  schema: string;
  name: string;
  status: string;
  synthetic: boolean;
  created_utc: string;
  git_hash: string;
  solver_versions: Record<string, string>;
  series: Record<string, { time: string; signals: SignalInfo[] }>;
  fields1d: Record<string, { time: string; x: string; n_cells: number; vars: SignalInfo[] }>;
}

export interface RunEvent {
  t: number;
  kind: string;
  source: string;
  message: string;
}

export interface ArrayMeta {
  dtype: "f32" | "f64";
  shape: number[];
  chunk: number;
  units: string;
  min: number | null;
  max: number | null;
  chunks: { offset: number; size: number; frames: number }[];
}

export interface Port {
  name: string;
  kind: PortKind;
}
