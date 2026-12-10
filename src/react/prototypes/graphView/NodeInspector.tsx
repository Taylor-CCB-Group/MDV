/**
 * PROTOTYPE (graph view, #784) — throwaway. The inspector for one item of the graph: what it is,
 * its state, what it reads and what reads it, and the controls that belong to it. Shared by the
 * variants, since the question is whether this alone can replace the patch layer's "Statistics
 * per patch" section and its "Show screen" button.
 */
import { Alert, Button } from "@mui/material";
import { observer } from "mobx-react-lite";
import { useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { outputTable } from "@/computed/computedSpec";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { PatchStatsPanel } from "@/computed/ui/PatchStatsPanel";
import { PatchGridParamFields, patchGridOptions, useFrameUnit } from "@/computed/ui/patchGridControls";
import { screenChoice, zonalNodesFor } from "@/computed/ui/patchStats";
import { downstream, type GraphModel, type Item, OP_EXPLAIN, upstream } from "./model";

type Props = {
    cm: ChartManager;
    model: GraphModel;
    item: Item;
    onSelect(id: string): void;
    /** collapse the long explanation and lists, for narrow hosts */
    compact?: boolean;
};

export const StatusBadge = observer(function StatusBadge({ cm, item }: { cm: ChartManager; item: Item }) {
    const computed = cm.computed;
    if (!computed) return null;
    if (item.kind === "node" && item.spec) {
        const run = computed.runtime.run(item.spec.id);
        if (!run) return <span className="gv-status gv-idle">○ Not followed</span>;
        if (run.status === "running") {
            const p = run.progress;
            return (
                <span className="gv-status gv-running">
                    ● Running{p ? ` · ${p.phase ? `${p.phase} ` : ""}${p.done} of ${p.total}` : ""}
                </span>
            );
        }
        if (run.status === "error") return <span className="gv-status gv-error">● Failed</span>;
        if (run.status === "done") return <span className="gv-status gv-done">● Done{run.stale ? " (stale)" : ""}</span>;
        return <span className="gv-status gv-idle">○ Waiting</span>;
    }
    if (item.kind === "table") {
        const b = computed.binding(item.title);
        if (!b) return <span className="gv-status gv-idle">○ Not in this view</span>;
        return (
            <span className={`gv-status gv-${b.status === "ready" ? "done" : b.status === "error" ? "error" : "running"}`}>
                ● {b.status}
            </span>
        );
    }
    return null;
});

function Links({
    model,
    edges,
    dir,
    onSelect,
}: {
    model: GraphModel;
    edges: ReturnType<typeof upstream>;
    dir: "from" | "to";
    onSelect(id: string): void;
}) {
    if (!edges.length) return <div className="gv-muted">None</div>;
    return (
        <ul className="gv-links">
            {edges.map((e) => {
                const other = model.byId.get(dir === "from" ? e.from : e.to);
                if (!other) return null;
                return (
                    <li key={`${e.from}-${e.to}-${e.label}`}>
                        <span className="gv-port">{e.label}</span>
                        {dir === "from" ? " ← " : " → "}
                        <button type="button" className="gv-link" onClick={() => onSelect(other.id)}>
                            {other.title}
                        </button>
                        <span className="gv-muted"> · {other.type}</span>
                        {e.style === "byName" && <span className="gv-muted"> (by name)</span>}
                    </li>
                );
            })}
        </ul>
    );
}

function Params({ params }: { params: Record<string, unknown> }) {
    const entries = Object.entries(params);
    if (!entries.length) return <div className="gv-muted">None</div>;
    return (
        <dl className="gv-params">
            {entries.map(([k, v]) => (
                <div key={k}>
                    <dt>{k}</dt>
                    <dd className="gv-mono">{typeof v === "string" ? v : JSON.stringify(v)}</dd>
                </div>
            ))}
        </dl>
    );
}

const PatchGridControls = observer(function PatchGridControls({ cm, nodeId }: { cm: ChartManager; nodeId: string }) {
    const computed = cm.computed;
    const options = computed ? patchGridOptions(computed, nodeId) : undefined;
    const unit = useFrameUnit(options?.cells, options?.region);
    const [error, setError] = useState<string>();
    if (!computed || !options) return null;
    return (
        <>
            <PatchGridParamFields
                size={options.size}
                minCells={options.minCells ?? 1}
                unit={unit}
                onChange={(patch) => {
                    try {
                        computed.runtime.replaceNode(patchGridNodeSpec({ ...options, ...patch }));
                        setError(undefined);
                    } catch (e) {
                        setError(e instanceof Error ? e.message : String(e));
                    }
                }}
            />
            {error && <Alert severity="error">{error}</Alert>}
        </>
    );
});

/** The existing "Statistics per patch" section, moved here unchanged: it is the question. */
const StatsControls = observer(function StatsControls({ cm, patchNode }: { cm: ChartManager; patchNode: string }) {
    const computed = cm.computed;
    const options = computed ? patchGridOptions(computed, patchNode) : undefined;
    if (!computed || !options) return <div className="gv-muted">Its patch grid is not one this panel reads.</div>;
    return (
        <PatchStatsPanel
            computed={computed}
            patchNode={patchNode}
            cells={options.cells}
            region={options.region}
            onColorBy={() => {
                /* the layer's colour stays on the layer */
            }}
        />
    );
});

/** The screen's table, sorted by |ρ|: a copy of PatchStatsPanel's screenCharts. */
function screenCharts(name: string) {
    return [
        {
            type: "table_chart_react",
            title: name,
            param: ["feature", "sample", "rho", "p", "n_finite", "skip", "abs_rho"],
            sort: { columnId: "abs_rho", ascending: false },
            position: [10, 10],
            size: [520, 420],
        },
    ];
}

function OpenTable({ cm, name, screen }: { cm: ChartManager; name: string; screen?: boolean }) {
    const inView = !!(cm.viewData as any)?.dataSources?.[name];
    return (
        <Button
            size="small"
            variant="outlined"
            onClick={() =>
                void cm.viewManager.addDataSourceToView(
                    name,
                    screen ? screenCharts(name) : [{ type: "table_chart_react", title: name, param: [] }],
                )
            }
        >
            {inView ? "Add another table chart" : "Open as a table in this view"}
        </Button>
    );
}

function Controls({ cm, item }: { cm: ChartManager; item: Item }) {
    const spec = item.spec;
    const computed = cm.computed;
    if (!computed) return null;
    if (item.kind === "table") return <OpenTable cm={cm} name={item.title} />;
    if (!spec) return null;
    if (spec.op === "patchGrid") {
        const hasStats = zonalNodesFor(computed.runtime, spec.id).length > 0;
        return (
            <>
                <PatchGridControls cm={cm} nodeId={spec.id} />
                {!hasStats && (
                    <details className="gv-details">
                        <summary>Add statistics per patch…</summary>
                        <StatsControls cm={cm} patchNode={spec.id} />
                    </details>
                )}
            </>
        );
    }
    if (spec.op === "zonalStats") {
        const regions = spec.inputs.regions;
        if (regions?.kind !== "node") return null;
        return <StatsControls cm={cm} patchNode={regions.node} />;
    }
    if (spec.op === "anchorScreen") {
        const choice = screenChoice(spec);
        const table = outputTable(spec);
        return (
            <>
                {choice && (
                    <div className="gv-muted">
                        Anchor <b className="gv-mono">{choice.anchor}</b> vs {choice.features.length} feature
                        {choice.features.length === 1 ? "" : "s"} · {choice.permutations} shuffles ·{" "}
                        {choice.filtered ? "follows the table filter" : "all rows"}. Change these from Zonal stats.
                    </div>
                )}
                {table && <OpenTable cm={cm} name={table.name} screen />}
            </>
        );
    }
    return null;
}

const NodeInspector = observer(function NodeInspector({ cm, model, item, onSelect, compact }: Props) {
    const spec = item.spec;
    const inEdges = upstream(model, item.id);
    const outEdges = downstream(model, item.id);
    const table = spec && outputTable(spec);
    const run = spec ? cm.computed?.runtime.run(spec.id) : undefined;
    return (
        <div className="gv-inspector">
            <div className="gv-kind">{item.type}</div>
            <h3 className="gv-title">{item.title}</h3>
            {item.subtitle && <div className="gv-muted gv-mono">{item.subtitle}</div>}
            <StatusBadge cm={cm} item={item} />
            {run?.error && <Alert severity="error">{run.error}</Alert>}
            {spec && !compact && OP_EXPLAIN[spec.op] && <p className="gv-explain">{OP_EXPLAIN[spec.op]}</p>}
            {item.kind === "chart" && (
                <p className="gv-explain">A chart, not a node: it reads a table or draws a node, and is saved with the view.</p>
            )}

            <section>
                <h4>{item.kind === "table" ? "Written by" : "Inputs"}</h4>
                <Links model={model} edges={inEdges} dir="from" onSelect={onSelect} />
            </section>
            {spec && (
                <section>
                    <h4>Settings</h4>
                    <Params params={spec.params} />
                </section>
            )}
            {spec && (
                <section>
                    <h4>Output</h4>
                    {table ? (
                        <div>
                            <span className="gv-muted">
                                {spec.output.kind === "element" ? "Shapes, and rows of " : "Rows/columns of "}
                            </span>
                            <b className="gv-mono">{table.name}</b>
                            <div className="gv-cols">
                                {table.columns.map((c) => (
                                    <span key={c.field} className="gv-col gv-mono">
                                        {c.name ?? c.field}
                                    </span>
                                ))}
                            </div>
                        </div>
                    ) : (
                        <span className="gv-muted">{spec.output.kind}</span>
                    )}
                </section>
            )}
            <section>
                <h4>{item.kind === "table" ? "Used by" : "Read by"}</h4>
                <Links model={model} edges={outEdges} dir="to" onSelect={onSelect} />
            </section>
            <section>
                <h4>Controls</h4>
                <Controls cm={cm} item={item} />
            </section>
        </div>
    );
});

export default NodeInspector;
