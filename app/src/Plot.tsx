import { useEffect, useRef } from "react";
import uPlot from "uplot";

export interface PlotSeries {
  name: string;
  units: string;
  values: Float64Array;
}

/** Room left under the canvas for uPlot's legend row. */
const LEGEND_PX = 30;

const COLORS = ["#5eb1ff", "#ffb454", "#7ee787", "#ff7b9c", "#c297ff", "#56d4dd", "#e3d96b", "#ff9a6a"];

/** Strip chart of the pinned signals with a cursor line at the playback time. */
export function Plot({ time, series, t, onSeek }: { time: Float64Array; series: PlotSeries[]; t: number; onSeek: (t: number) => void }) {
  const host = useRef<HTMLDivElement>(null);
  const plot = useRef<uPlot | null>(null);
  const now = useRef(t);
  now.current = t;
  const seek = useRef(onSeek);
  seek.current = onSeek;

  useEffect(() => {
    const el = host.current;
    if (!el || series.length === 0) return;
    const units = [...new Set(series.map((s) => s.units))];
    const axisStyle = { stroke: "#9aa7b5", grid: { stroke: "#232b36", width: 1 }, ticks: { stroke: "#2d3743", width: 1 }, font: "11px system-ui" };
    const opts: uPlot.Options = {
      width: el.clientWidth,
      height: Math.max(el.clientHeight - LEGEND_PX, 60),
      legend: { show: true },
      cursor: { drag: { x: false, y: false } },
      scales: { x: { time: false } },
      axes: [
        { ...axisStyle, label: "t (s)", labelSize: 18, size: 34 },
        ...units.slice(0, 2).map((u, k) => ({ ...axisStyle, scale: u || "1", side: k === 0 ? 3 : 1, label: u || "–", labelSize: 18, size: 62, grid: k === 0 ? axisStyle.grid : { show: false } })),
      ],
      series: [{ label: "t" }, ...series.map((s, k) => ({ label: s.name, scale: s.units || "1", stroke: COLORS[k % COLORS.length], width: 1.5 }))],
      hooks: {
        draw: [
          (u) => {
            const x = Math.round(u.valToPos(now.current, "x", true));
            const { ctx, bbox } = u;
            if (x < bbox.left || x > bbox.left + bbox.width) return;
            ctx.save();
            ctx.strokeStyle = "#f0f3f6";
            ctx.lineWidth = devicePixelRatio;
            ctx.beginPath();
            ctx.moveTo(x, bbox.top);
            ctx.lineTo(x, bbox.top + bbox.height);
            ctx.stroke();
            ctx.restore();
          },
        ],
      },
    };
    const u = new uPlot(opts, [time, ...series.map((s) => s.values)] as unknown as uPlot.AlignedData, el);
    plot.current = u;
    const click = (ev: MouseEvent) => {
      const rect = u.over.getBoundingClientRect();
      seek.current(u.posToVal(ev.clientX - rect.left, "x"));
    };
    u.over.addEventListener("click", click);
    const ro = new ResizeObserver(() => u.setSize({ width: el.clientWidth, height: Math.max(el.clientHeight - LEGEND_PX, 60) }));
    ro.observe(el);
    return () => {
      ro.disconnect();
      u.over.removeEventListener("click", click);
      u.destroy();
      plot.current = null;
    };
  }, [time, series]);

  useEffect(() => {
    plot.current?.redraw(false, false);
  }, [t]);

  return (
    <div className="plot" ref={host}>
      {series.length === 0 && <div className="hint">Select a component and pin a signal to plot it.</div>}
    </div>
  );
}
