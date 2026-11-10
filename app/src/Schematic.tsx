import { Background, ConnectionMode, Controls, Handle, Position, ReactFlow, useNodesState, type Edge, type Node, type NodeProps } from "@xyflow/react";
import { memo, useEffect, useMemo, useRef } from "react";
import { formatValue, portsOf } from "./api";
import type { ComponentSpec, Engine, EngineComponent, Port } from "./types";

interface CompData extends Record<string, unknown> {
  comp: EngineComponent;
  ports: Port[];
  selected: boolean;
  badge: string | null;
  /** Valve stroke 0..1, if this is a valve and a run is loaded. */
  stroke: number | null;
}

type CompNode = Node<CompData, "component">;

const LEFT_PORTS = new Set(["a", "in", "ox_in", "fuel_in", "press_in", "cmd", "igniter", "p1", "s1"]);

function side(p: Port): Position {
  if (p.kind === "thermal") return Position.Bottom;
  if (p.kind === "shaft" && !LEFT_PORTS.has(p.name)) return Position.Top;
  return LEFT_PORTS.has(p.name) ? Position.Left : Position.Right;
}

const ComponentNode = memo(function ComponentNode({ data }: NodeProps<CompNode>) {
  const groups = new Map<Position, Port[]>();
  for (const p of data.ports) {
    const s = side(p);
    groups.set(s, [...(groups.get(s) ?? []), p]);
  }
  return (
    <div className={`cnode t-${data.comp.type}${data.selected ? " selected" : ""}`}>
      <div className="cnode-type">{data.comp.type}</div>
      <div className="cnode-id">{data.comp.id}</div>
      {data.badge && <div className="cnode-badge">{data.badge}</div>}
      {data.stroke !== null && (
        <div className="stroke" title={`stroke ${(100 * data.stroke).toFixed(0)} %`}>
          <div style={{ width: `${100 * Math.min(Math.max(data.stroke, 0), 1)}%` }} />
        </div>
      )}
      {[...groups.entries()].flatMap(([pos, ports]) =>
        ports.map((p, k) => {
          const frac = `${((k + 1) / (ports.length + 1)) * 100}%`;
          const style = pos === Position.Left || pos === Position.Right ? { top: frac } : { left: frac };
          return <Handle key={p.name} id={p.name} type="source" position={pos} style={style} className={`port k-${p.kind}`} isConnectable={false} title={`${p.name} (${p.kind})`} />;
        }),
      )}
    </div>
  );
});

const nodeTypes = { component: ComponentNode };

/** Fallback when engine.json has no layout2d: longest-path layers along the connections. */
function autoLayout(engine: Engine): Record<string, [number, number]> {
  const layer = new Map<string, number>(engine.components.map((c) => [c.id, 0]));
  for (let pass = 0; pass < engine.components.length; pass++) {
    let changed = false;
    for (const conn of engine.connections) {
      const [a, b] = [conn.a.split(".")[0], conn.b.split(".")[0]];
      const want = (layer.get(a) ?? 0) + 1;
      if ((layer.get(b) ?? 0) < want && want < 40) {
        layer.set(b, want);
        changed = true;
      }
    }
    if (!changed) break;
  }
  const rows = new Map<number, number>();
  const out: Record<string, [number, number]> = {};
  for (const c of engine.components) {
    const l = layer.get(c.id) ?? 0;
    const r = rows.get(l) ?? 0;
    rows.set(l, r + 1);
    out[c.id] = [l * 190, r * 120];
  }
  return out;
}

/** Sequential colour ramp (dark blue → cyan → yellow) for a 0..1 value. */
function ramp(x: number): string {
  const t = Math.min(Math.max(x, 0), 1);
  const hue = 230 - 180 * t;
  return `hsl(${hue.toFixed(0)} 85% ${(38 + 22 * t).toFixed(0)}%)`;
}

export interface SchematicProps {
  engine: Engine;
  specs: Map<string, ComponentSpec>;
  selected: string | null;
  onSelect: (id: string | null) => void;
  /** Value of a signal at the current time, if a run is loaded and the signal is in memory. */
  value: (signal: string) => number | undefined;
  /** Largest pressure in the run, for the line colour scale. */
  pMax: number;
  mdotMax: number;
}

export function Schematic({ engine, specs, selected, onSelect, value, pMax, mdotMax }: SchematicProps) {
  const layout = useMemo(() => ({ ...autoLayout(engine), ...(engine.layout2d ?? {}) }), [engine]);

  const wanted: CompNode[] = engine.components.map((c) => {
    const ports = portsOf(specs.get(c.type), c);
    const firstFluid = ports.find((p) => p.kind === "fluid");
    let badge: string | null = null;
    if (c.type === "Sensor") {
      const v = value(c.id);
      if (v !== undefined) badge = formatValue(v, c.params.quantity === "p" ? "Pa" : "");
    } else if (firstFluid) {
      const p = value(`${c.id}.${firstFluid.name}.p`);
      if (p !== undefined) badge = formatValue(p, "Pa");
    }
    const stroke = value(`${c.id}.position`);
    const [x, y] = layout[c.id] ?? [0, 0];
    return { id: c.id, type: "component", position: { x, y }, data: { comp: c, ports, selected: c.id === selected, badge, stroke: stroke ?? null }, draggable: false };
  });

  // React Flow measures nodes and reports the sizes through onNodesChange; a node
  // without a measured size is not drawn. Keep the nodes in state and only swap
  // their data, so measurements survive the per-frame value updates.
  const [nodes, setNodes, onNodesChange] = useNodesState<CompNode>([]);
  const signature = JSON.stringify(wanted.map((n) => [n.id, n.position.x, n.position.y, n.data.selected, n.data.badge, n.data.stroke]));
  const latest = useRef(wanted);
  latest.current = wanted;
  useEffect(() => {
    setNodes((prev) => {
      const old = new Map(prev.map((n) => [n.id, n]));
      return latest.current.map((n) => ({ ...old.get(n.id), ...n }));
    });
  }, [signature, setNodes]);

  const kindOf = (ref: string): string => {
    const [id, port] = ref.split(".");
    const comp = engine.components.find((c) => c.id === id);
    return (comp && portsOf(specs.get(comp.type), comp).find((p) => p.name === port)?.kind) ?? "fluid";
  };

  const edges: Edge[] = engine.connections.map((conn, i) => {
    const [a, pa] = conn.a.split(".");
    const [b, pb] = conn.b.split(".");
    const kind = kindOf(conn.a);
    const p = value(`${conn.a}.p`);
    const mdot = value(`${conn.a}.mdot`);
    const live = kind === "fluid" && p !== undefined;
    const flowing = mdot !== undefined && Math.abs(mdot) > 1e-3 * mdotMax;
    return {
      id: `c${i}`,
      source: a,
      sourceHandle: pa,
      target: b,
      targetHandle: pb,
      type: "smoothstep",
      animated: flowing,
      className: `conn k-${kind}`,
      style: live ? { stroke: ramp(p / pMax), strokeWidth: 2 + 4 * Math.min(Math.abs(mdot ?? 0) / mdotMax, 1) } : undefined,
    };
  });

  // sensor taps are not connections; show them as dashed signal lines
  for (const c of engine.components) {
    if (c.type === "Sensor" && typeof c.params.tap === "string") {
      const [id, port] = c.params.tap.split(".");
      edges.push({ id: `tap-${c.id}`, source: id, sourceHandle: port, target: c.id, targetHandle: "out", type: "straight", className: "conn k-signal tap" });
    }
  }

  return (
    <ReactFlow
      nodes={nodes}
      edges={edges}
      onNodesChange={onNodesChange}
      nodeTypes={nodeTypes}
      connectionMode={ConnectionMode.Loose}
      nodesConnectable={false}
      elementsSelectable={false}
      onNodeClick={(_, n) => onSelect(n.id)}
      onPaneClick={() => onSelect(null)}
      fitView
      minZoom={0.2}
      colorMode="dark"
      proOptions={{ hideAttribution: true }}
    >
      <Background gap={24} size={1} />
      <Controls showInteractive={false} />
    </ReactFlow>
  );
}
