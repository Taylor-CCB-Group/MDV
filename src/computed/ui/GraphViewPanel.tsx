import { reaction } from "mobx";
import { observer } from "mobx-react-lite";
import { type PointerEvent, useEffect, useLayoutEffect, useRef, useState } from "react";
import type { ProjectComputed } from "../derivedDataSources";
import { type GraphViewItem, type GraphViewModel, graphViewModel } from "../graphView";
import { GraphViewInspector, itemTitle, stateBadge } from "./GraphViewInspector";
import "./graphView.css";

type Column = { title: string; items: (m: GraphViewModel) => GraphViewItem[] };
const COLUMNS: Column[] = [
    { title: "Sources", items: (m) => m.sources },
    { title: "Nodes", items: (m) => m.nodes },
    { title: "Tables", items: (m) => m.tables },
];

type Path = { key: string; d: string; label: string; lx: number; ly: number; lit: boolean; writes: boolean };

/** Every item joined to `key` by edges, upstream and downstream. */
function lineage(model: GraphViewModel, key: string): Set<string> {
    const seen = new Set([key]);
    const walk = (cur: string, up: boolean) => {
        for (const e of model.edges) {
            if ((up ? e.to : e.from) !== cur) continue;
            const next = up ? e.from : e.to;
            if (seen.has(next)) continue;
            seen.add(next);
            walk(next, up);
        }
    };
    walk(key, true);
    walk(key, false);
    return seen;
}

function subtitle(item: GraphViewItem): string {
    if (item.kind === "node") return `${item.spec.op} v${item.spec.opVersion}`;
    if (item.kind === "table") {
        const rows = item.binding?.rows;
        return `key ${item.keyColumn}${rows === undefined ? "" : ` · ${rows.toLocaleString()} rows`}`;
    }
    return item.region ? `${item.source} in ${item.region}` : item.source;
}

/** Whether the project has a graph to show: nodes, or a stored graph that couldn't be loaded. */
function hasGraph(project: ProjectComputed): boolean {
    return project.runtime.graph.nodes.length > 0 || project.runtime.loadError !== undefined;
}

/** {@link hasGraph}, followed, for a component that isn't an observer (a menu built in render). */
export function useHasGraph(project: ProjectComputed | undefined): boolean {
    const [has, setHas] = useState(() => !!project && hasGraph(project));
    useEffect(() => {
        if (!project) return;
        return reaction(() => hasGraph(project), setHas, { fireImmediately: true });
    }, [project]);
    return has;
}

export function GraphIcon() {
    return (
        <svg
            width="14"
            height="14"
            viewBox="0 0 24 24"
            fill="none"
            stroke="currentColor"
            strokeWidth="2"
            aria-hidden="true"
        >
            <rect x="3" y="3" width="6" height="6" rx="1" />
            <rect x="15" y="9" width="6" height="6" rx="1" />
            <rect x="3" y="15" width="6" height="6" rx="1" />
            <path d="M9 6h3a3 3 0 0 1 3 3v1M9 18h3a3 3 0 0 0 3-3v-1" />
        </svg>
    );
}

/** Edges drawn between the cards, measured after layout and whenever the board resizes. */
function useEdgePaths(
    model: GraphViewModel,
    lit: Set<string> | undefined,
    board: React.RefObject<HTMLDivElement | null>,
    cards: Map<string, HTMLElement>,
    deps: unknown[],
) {
    const [paths, setPaths] = useState<Path[]>([]);
    // the model is rebuilt on every render: re-measure only when what is drawn changes
    const drawn = [
        ...COLUMNS.flatMap((c) => c.items(model).map((i) => i.key)),
        ...model.edges.map((e) => `${e.from}>${e.to}>${e.label}`),
        ...(lit ? [...lit] : []),
    ].join("\n");
    const latest = useRef({ model, lit });
    latest.current = { model, lit };
    // biome-ignore lint/correctness/useExhaustiveDependencies: `drawn` and `deps` stand for the model, selection and size
    useLayoutEffect(() => {
        const { model, lit } = latest.current;
        const el = board.current;
        if (!el) return;
        const measure = () => {
            const b = el.getBoundingClientRect();
            const next: Path[] = [];
            // one path per pair of items, labelled with every input it stands for
            const pairs = new Map<string, { from: string; to: string; labels: string[] }>();
            for (const e of model.edges) {
                const k = `${e.from}>${e.to}`;
                const pair = pairs.get(k) ?? { from: e.from, to: e.to, labels: [] };
                pair.labels.push(e.label);
                pairs.set(k, pair);
            }
            for (const { from: fromKey, to: toKey, labels } of pairs.values()) {
                // the inspector lists every input; a long list would cover the drawing
                const e = {
                    from: fromKey,
                    to: toKey,
                    label: labels.length > 2 ? `${labels[0]} +${labels.length - 1}` : labels.join(", "),
                };
                const from = cards.get(e.from)?.getBoundingClientRect();
                const to = cards.get(e.to)?.getBoundingClientRect();
                if (!from || !to) continue;
                const x1 = from.right - b.left + el.scrollLeft;
                const y1 = from.top + from.height / 2 - b.top + el.scrollTop;
                const x2 = to.left - b.left + el.scrollLeft;
                const y2 = to.top + to.height / 2 - b.top + el.scrollTop;
                // node → node, in one column: loop round its right side
                const same = Math.abs(from.left - to.left) < 4;
                const d = same
                    ? `M${x1},${y1} C${x1 + 40},${y1} ${x1 + 40},${y2} ${x1},${y2}`
                    : `M${x1},${y1} C${(x1 + x2) / 2},${y1} ${(x1 + x2) / 2},${y2} ${x2},${y2}`;
                next.push({
                    key: `${e.from}>${e.to}>${e.label}`,
                    d,
                    label: e.label,
                    lx: same ? x1 + 32 : (x1 + x2) / 2,
                    ly: (y1 + y2) / 2 - 4,
                    lit: !lit || (lit.has(e.from) && lit.has(e.to)),
                    writes: e.label === "writes",
                });
            }
            setPaths(next);
        };
        measure();
        if (typeof ResizeObserver === "undefined") return;
        const ro = new ResizeObserver(measure);
        ro.observe(el);
        return () => ro.disconnect();
    }, [drawn, ...deps]);
    return paths;
}

/**
 * The read-only graph view: the project's computed graph as Sources → Nodes → Tables with the
 * edges between them, and an inspector for the selected item, in a resizable panel laid over the
 * bottom of the view (#784, variant A). Its host gives it a positioned box to fill. Seeing a node
 * here never pulls it.
 *
 * While it's closed, a launcher tab sits on the bottom edge, when the project has a graph.
 */
export const GraphViewPanel = observer(function GraphViewPanel({ project }: { project: ProjectComputed }) {
    const state = project.graphView;
    if (!state.open) {
        return (
            <div className="gv-root">
                {hasGraph(project) && (
                    <button
                        type="button"
                        className="gv-tab"
                        onClick={() => state.setOpen(true)}
                        title="Show how this project's tables are computed"
                    >
                        <GraphIcon /> Computed graph
                    </button>
                )}
            </div>
        );
    }
    return (
        <div className="gv-root">
            <OpenPanel project={project} model={graphViewModel(project)} />
        </div>
    );
});

const OpenPanel = observer(function OpenPanel({ project, model }: { project: ProjectComputed; model: GraphViewModel }) {
    const state = project.graphView;
    const panelRef = useRef<HTMLElement>(null);
    const boardRef = useRef<HTMLDivElement>(null);
    const cards = useRef(new Map<string, HTMLElement>()).current;
    const selected = state.selected ? model.byKey.get(state.selected) : undefined;
    const lit = selected ? lineage(model, selected.key) : undefined;
    const paths = useEdgePaths(model, lit, boardRef, cards, [state.height, state.maximised]);

    const startResize = (e: PointerEvent<HTMLDivElement>) => {
        const host = panelRef.current?.parentElement;
        if (!host) return;
        e.preventDefault();
        const handle = e.currentTarget;
        handle.setPointerCapture(e.pointerId);
        const bottom = host.getBoundingClientRect().bottom;
        const max = host.clientHeight - 24;
        const move = (ev: globalThis.PointerEvent) => state.setHeight(Math.min(max, bottom - ev.clientY));
        const up = () => {
            handle.removeEventListener("pointermove", move);
            handle.removeEventListener("pointerup", up);
        };
        handle.addEventListener("pointermove", move);
        handle.addEventListener("pointerup", up);
    };

    return (
        <section
            ref={panelRef}
            className={`gv-panel${state.maximised ? " gv-max" : ""}`}
            style={state.maximised ? undefined : { height: state.height }}
            aria-label="Computed graph"
        >
            {/* biome-ignore lint/a11y/useSemanticElements: a draggable splitter, not a rule */}
            <div
                className="gv-grip"
                role="separator"
                aria-orientation="horizontal"
                aria-label="Resize the graph view"
                onPointerDown={startResize}
                onDoubleClick={() => state.setMaximised(!state.maximised)}
            />
            <header className="gv-head">
                <strong className="gv-head-title">
                    <GraphIcon /> Computed graph
                </strong>
                <span className="gv-muted">Read-only. Select anything to inspect it.</span>
                <span className="gv-spacer" />
                <button
                    type="button"
                    className="gv-x"
                    aria-label={state.maximised ? "Restore the graph view" : "Maximise the graph view"}
                    title={state.maximised ? "Restore" : "Fill the view"}
                    onClick={() => state.setMaximised(!state.maximised)}
                >
                    {state.maximised ? "▾" : "▴"}
                </button>
                <button
                    type="button"
                    className="gv-x"
                    aria-label="Close the graph"
                    onClick={() => state.setOpen(false)}
                >
                    ×
                </button>
            </header>
            {model.loadError && (
                <div className="gv-banner" role="alert">
                    {model.loadError}. The project opened without it, and it isn't saved over.
                </div>
            )}
            <div className="gv-body">
                {/* biome-ignore lint/a11y/noStaticElementInteractions: clicking the background clears the selection; Escape on a card does it from the keyboard */}
                <div
                    className="gv-board"
                    ref={boardRef}
                    onClick={(e) => e.target === e.currentTarget && state.select(undefined)}
                >
                    <svg className="gv-edges" aria-hidden="true">
                        {paths.map((p) => (
                            <g key={p.key} className={`gv-e${p.writes ? " gv-e-writes" : ""}${p.lit ? "" : " gv-dim"}`}>
                                <path d={p.d} />
                                <text x={p.lx} y={p.ly}>
                                    {p.label}
                                </text>
                            </g>
                        ))}
                    </svg>
                    {COLUMNS.map((col) => (
                        <div key={col.title} className="gv-col">
                            <div className="gv-kind">{col.title}</div>
                            {col.items(model).map((item) => {
                                const badge = item.kind === "node" ? stateBadge(item.state) : undefined;
                                return (
                                    <button
                                        type="button"
                                        key={item.key}
                                        ref={(el) => {
                                            if (el) cards.set(item.key, el);
                                            else cards.delete(item.key);
                                        }}
                                        className={`gv-card gv-card-${item.kind}${selected?.key === item.key ? " gv-sel" : ""}${lit && !lit.has(item.key) ? " gv-dim" : ""}`}
                                        aria-pressed={selected?.key === item.key}
                                        onClick={() => state.select({ key: item.key })}
                                        onKeyDown={(e) => e.key === "Escape" && state.select(undefined)}
                                    >
                                        <span className="gv-card-title">{itemTitle(item)}</span>
                                        <span className="gv-muted gv-mono">{subtitle(item)}</span>
                                        {badge && <span className={`gv-status gv-${badge.tone}`}>{badge.text}</span>}
                                    </button>
                                );
                            })}
                        </div>
                    ))}
                </div>
                <aside className="gv-inspector-pane" aria-label="Inspector">
                    <GraphViewInspector model={model} item={selected} onSelect={(item) => state.select(item)} />
                </aside>
            </div>
        </section>
    );
});
