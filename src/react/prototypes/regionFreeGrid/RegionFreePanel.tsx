/**
 * PROTOTYPE (see ./model.ts): the region-free patch grid's controls and state: its one set of
 * params, the per-view ask, what each region in view is doing, and a log.
 */
import { runInAction } from "mobx";
import { observer } from "mobx-react-lite";
import { useEffect, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { REGION_FREE_ENTRY_ID, type RegionFreeGrid } from "./model";

const box: React.CSSProperties = {
    position: "fixed",
    right: 8,
    bottom: 8,
    width: 380,
    maxHeight: "45vh",
    overflow: "auto",
    zIndex: 1000,
    background: "rgba(20,22,28,0.95)",
    color: "#e2e8f0",
    font: "12px system-ui, sans-serif",
    border: "1px solid #7c3aed",
    borderRadius: 6,
    padding: 8,
};

/** The grid-by-region spatial charts of the view. */
function gridCharts(cm: ChartManager) {
    return Object.values<{ chart: { config: Record<string, any>; renderStackGeneration?: number } }>(cm.charts)
        .map((c) => c.chart)
        .filter((c) => c.config.grid?.by === "region" && !c.config.region_selector && c.config.renderStack);
}

function toggleLayer(cm: ChartManager, on: boolean) {
    runInAction(() => {
        for (const chart of gridCharts(cm)) {
            const entries: { id: string }[] = chart.config.renderStack.entries;
            const at = entries.findIndex((e) => e.id === REGION_FREE_ENTRY_ID);
            if (on && at < 0) {
                // above the images, below the points, as the patch grid layer goes
                entries.splice(1, 0, {
                    kind: "host",
                    id: REGION_FREE_ENTRY_ID,
                    visible: true,
                    source: { hostLayerId: REGION_FREE_ENTRY_ID },
                    props: { displayName: "Patch grid (region-free PROTOTYPE)" },
                } as { id: string });
            } else if (!on && at >= 0) entries.splice(at, 1);
            chart.renderStackGeneration = (chart.renderStackGeneration ?? 0) + 1;
        }
    });
}

export const RegionFreePanel = observer(function RegionFreePanel({ m, cm }: { m: RegionFreeGrid; cm: ChartManager }) {
    // the chart manager's charts aren't observable: look again now and then
    const [, setTick] = useState(0);
    useEffect(() => {
        const t = setInterval(() => setTick((n) => n + 1), 500);
        return () => clearInterval(t);
    }, []);
    const counts = m.counts();
    const grids = gridCharts(cm);
    const drawn = grids.some((c) =>
        (c.config.renderStack.entries as { id: string }[]).some((e) => e.id === REGION_FREE_ENTRY_ID),
    );
    return (
        <div style={box}>
            <b>Region-free patch grid</b>{" "}
            <small>PROTOTYPE · one node, no region; each grid cell in view pulls its own</small>
            <div style={{ margin: "6px 0" }}>
                {grids.length === 0 ? (
                    <i>No grid-by-region chart in this view.</i>
                ) : (
                    <button type="button" onClick={() => toggleLayer(cm, !drawn)}>
                        {drawn ? "Remove the layer" : `Add the layer to ${grids.length} grid chart(s)`}
                    </button>
                )}{" "}
                <small>(don't save the view with it)</small>
            </div>
            <div>
                patch{" "}
                <select
                    value={m.proposed?.size ?? m.params.size}
                    onChange={(e) => m.proposeParams({ ...m.params, size: Number(e.target.value) })}
                >
                    {[100, 150, 214, 300, 500].map((s) => (
                        <option key={s} value={s}>
                            {s} µm
                        </option>
                    ))}
                </select>{" "}
                ask above{" "}
                <input
                    type="number"
                    value={m.askAbove}
                    style={{ width: 40 }}
                    onChange={(e) => runInAction(() => (m.askAbove = Number(e.target.value)))}
                />{" "}
                uncomputed in view
            </div>
            {(m.pendingAsk.length > 0 || m.proposed) && (
                <div style={{ margin: "6px 0", padding: 6, background: "#3b0764", borderRadius: 4 }}>
                    {m.proposed
                        ? `Patch size ${m.proposed.size} µm would recompute every region in view.`
                        : `${m.pendingAsk.length} regions in view aren't computed yet (more than ${m.askAbove} asks first).`}{" "}
                    <button type="button" onClick={() => m.confirmAsk()}>
                        Compute
                    </button>{" "}
                    <button type="button" onClick={() => m.dismissAsk()}>
                        Not now
                    </button>
                </div>
            )}
            <div style={{ margin: "6px 0" }}>
                {m.inView.length} regions in view:{" "}
                {Object.entries(counts)
                    .map(([s, n]) => `${n} ${s}`)
                    .join(", ") || "none"}
                <br />
                <small>graph nodes: 1 template (no region); runs so far: {m.runtime.graph.nodes.length}</small>
            </div>
            <div style={{ maxHeight: 120, overflow: "auto", opacity: 0.8 }}>
                {m.log.map((l) => (
                    <div key={l}>{l}</div>
                ))}
            </div>
        </div>
    );
});
