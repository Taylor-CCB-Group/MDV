import "@xyflow/react/dist/base.css";
import {
    type Edge,
    Handle,
    type Node,
    type NodeProps,
    Position,
    ReactFlow,
    ReactFlowProvider,
    useNodesInitialized,
    useNodesState,
    useReactFlow,
} from "@xyflow/react";
import { reaction } from "mobx";
import { observer } from "mobx-react-lite";
import {
    createContext,
    type KeyboardEvent,
    type PointerEvent,
    useContext,
    useEffect,
    useMemo,
    useRef,
    useState,
} from "react";
import type { ProjectComputed } from "../derivedDataSources";
import { chainView, type GraphViewItem, type GraphViewModel, graphViewModel } from "../graphView";
import { type GraphViewItemRef, MIN_GRAPH_VIEW_HEIGHT } from "../graphViewState";
import { CategoryChip, GraphViewInspector, itemTitle, partitionText, stateBadge } from "./GraphViewInspector";
import { edgePairs, layoutGraph, type Point, type Size } from "./graphLayout";
import "./graphView.css";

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
    if (item.kind === "node") {
        const { opVersion, partition } = item.spec;
        const op = item.op?.label ?? item.spec.op;
        return `${op} v${opVersion}${partition ? ` · ${partitionText(partition)}` : ""}`;
    }
    if (item.kind === "table") {
        const rows = item.binding?.rows;
        return `table · key ${item.keyColumn}${rows === undefined ? "" : ` · ${rows.toLocaleString()} rows`}`;
    }
    if (item.region) return `${item.source} in ${item.region}`;
    return item.eachSample ? `${item.source}, each sample's` : item.source;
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

/**
 * The read-only graph view: one chain of the project's computed graph (or all of them), laid
 * out by depth with React Flow and ELK, and an inspector for the selected item, in a resizable
 * panel laid over the bottom of the view (#784, variant A). Its host gives it a positioned box to
 * fill. Seeing a node here never pulls it.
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
            <OpenPanel project={project} />
        </div>
    );
});

const OpenPanel = observer(function OpenPanel({ project }: { project: ProjectComputed }) {
    const state = project.graphView;
    const panelRef = useRef<HTMLElement>(null);
    const all = graphViewModel(project);
    // the chain drawn: the one chosen (while it is still there), else the selected item's, else the first
    const chosen = state.chain && all.chains.some((c) => c.key === state.chain) ? state.chain : undefined;
    const chain =
        state.chain === "all"
            ? undefined
            : (chosen ?? (state.selected ? all.chainOf.get(state.selected) : undefined) ?? all.chains[0]?.key);
    const model = chain ? chainView(all, chain) : all;
    const selected = state.selected ? all.byKey.get(state.selected) : undefined;
    // select within the chain on screen: a shared source keeps it; an item of another chain moves to its own
    const show = (key: string) => state.show({ key }, state.chain === "all" ? "all" : (all.chainOf.get(key) ?? chain));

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
    const resizeByKey = (e: KeyboardEvent<HTMLDivElement>) => {
        const step = e.shiftKey ? 120 : 24;
        const by = e.key === "ArrowUp" ? step : e.key === "ArrowDown" ? -step : 0;
        if (!by) return;
        e.preventDefault();
        const host = panelRef.current?.parentElement;
        const height = panelRef.current?.offsetHeight ?? state.height;
        state.setHeight(Math.min((host?.clientHeight ?? Number.POSITIVE_INFINITY) - 24, height + by));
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
                aria-valuenow={state.maximised ? undefined : Math.round(state.height)}
                aria-valuemin={MIN_GRAPH_VIEW_HEIGHT}
                tabIndex={0}
                onKeyDown={resizeByKey}
                onPointerDown={startResize}
                onDoubleClick={() => state.setMaximised(!state.maximised)}
            />
            <header className="gv-head">
                <strong className="gv-head-title">
                    <GraphIcon /> Computed graph
                </strong>
                {all.chains.length > 0 && (
                    <select
                        className="gv-chain"
                        aria-label="Chain"
                        value={chain ?? "all"}
                        onChange={(e) => state.selectChain(e.target.value)}
                    >
                        {all.chains.map((c) => (
                            <option key={c.key} value={c.key}>
                                {c.title}
                            </option>
                        ))}
                        <option value="all">All chains</option>
                    </select>
                )}
                <span className="gv-muted">Select anything to inspect it; a node's params are edited there.</span>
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
            {all.loadError && (
                <div className="gv-banner" role="alert">
                    {all.loadError}. The project opened without it, and it isn't saved over.
                </div>
            )}
            <div className="gv-body">
                <div className="gv-board" data-testid="graph-view-board">
                    <ReactFlowProvider>
                        <Board
                            model={model}
                            selected={selected?.key}
                            onSelect={show}
                            onPane={() => state.selectChain(chain ?? "all")}
                            fitKey={state.maximised ? "max" : state.height}
                        />
                    </ReactFlowProvider>
                </div>
                <aside className="gv-inspector-pane" aria-label="Inspector">
                    <GraphViewInspector
                        model={all}
                        item={selected}
                        onSelect={(item) => show(refKey(item))}
                        runtime={project.runtime}
                    />
                </aside>
            </div>
        </section>
    );
});

function refKey(item: GraphViewItemRef): string {
    if ("key" in item) return item.key;
    return "node" in item ? `node:${item.node}` : `table:${item.table}`;
}

type BoardContext = { model: GraphViewModel; selected?: string; lit?: Set<string>; onSelect(key: string): void };
const BoardItems = createContext<BoardContext | undefined>(undefined);

/**
 * One card. Its item is read from context, so a card's state can change without React Flow's
 * nodes changing (which would drop their measured sizes).
 */
function ItemCard({ id }: NodeProps) {
    const ctx = useContext(BoardItems);
    const item = ctx?.model.byKey.get(id);
    if (!item) return null;
    const badge = item.kind === "node" ? stateBadge(item.state) : undefined;
    const dim = ctx?.lit && !ctx.lit.has(id);
    // a button, so a card is reached and chosen by keyboard: React Flow's own node focus only selects
    return (
        <div className={`gv-card gv-card-${item.kind}${ctx?.selected === id ? " gv-sel" : ""}${dim ? " gv-dim" : ""}`}>
            <Handle type="target" position={Position.Left} isConnectable={false} className="gv-handle" />
            <button
                type="button"
                className="gv-card-hit"
                aria-pressed={ctx?.selected === id}
                onClick={() => ctx?.onSelect(id)}
            >
                <span className="gv-card-title">{itemTitle(item)}</span>
                <span className="gv-muted">{subtitle(item)}</span>
                {item.kind === "node" && <CategoryChip category={item.category} />}
                {badge && <span className={`gv-status gv-${badge.tone}`}>{badge.text}</span>}
            </button>
            <Handle type="source" position={Position.Right} isConnectable={false} className="gv-handle" />
        </div>
    );
}

const nodeTypes = { item: ItemCard };
const CARD_STYLE = { pointerEvents: "all" } as const;

function Board({
    model,
    selected,
    onSelect,
    onPane,
    fitKey,
}: {
    model: GraphViewModel;
    selected: string | undefined;
    onSelect(key: string): void;
    onPane(): void;
    /** Changes when the panel is resized, to fit the graph to it again. */
    fitKey: string | number;
}) {
    const items = [...model.sources, ...model.nodes, ...model.tables];
    const pairs = edgePairs(model);
    // what is drawn: a new set of items or edges is laid out again
    const drawn = [...items.map((i) => i.key), ...pairs.map((p) => `${p.from}>${p.to}`)].join("\n");
    const lit = selected && model.byKey.has(selected) ? lineage(model, selected) : undefined;
    const litKey = lit ? [...lit].join("\n") : "";
    const title = (key: string) => {
        const item = model.byKey.get(key);
        return item ? itemTitle(item) : key;
    };
    // what the edges say: an input moved to another port of the same node keeps its pair
    const edgeText = pairs.map((p) => `${title(p.from)}>${title(p.to)}:${p.labels.join(",")}`).join("\n");
    const [nodes, setNodes, onNodesChange] = useNodesState<Node>([]);
    const [laidOut, setLaidOut] = useState<string>();
    const [layoutError, setLayoutError] = useState<string>();
    const [attempt, setAttempt] = useState(0);
    const initialised = useNodesInitialized();
    const flow = useReactFlow();
    const latest = useRef({ model, pairs, lit });
    latest.current = { model, pairs, lit };

    // biome-ignore lint/correctness/useExhaustiveDependencies: `drawn` stands for the items and edges
    useEffect(() => {
        const m = latest.current.model;
        const order = [...m.sources, ...m.nodes, ...m.tables].map((i) => i.key);
        // these cards are laid out afresh, even if they were before another set replaced them
        setLaidOut(undefined);
        setNodes((prev) => {
            const old = new Map(prev.map((n) => [n.id, n]));
            return order.map(
                (id) =>
                    old.get(id) ?? {
                        id,
                        type: "item",
                        position: { x: 0, y: 0 },
                        data: {},
                        draggable: false,
                        connectable: false,
                        // React Flow turns a node's pointer events off when it is neither selectable,
                        // draggable nor given onNodeClick; the card's own button takes the click
                        style: CARD_STYLE,
                    },
            );
        });
    }, [drawn, setNodes]);

    // once every card has its size, lay the chain out with those sizes
    // biome-ignore lint/correctness/useExhaustiveDependencies: `attempt` is a retry
    useEffect(() => {
        if (!initialised || laidOut === drawn) return;
        const sizes = new Map<string, Size>();
        for (const n of flow.getNodes()) {
            if (n.measured?.width && n.measured.height) {
                sizes.set(n.id, { width: n.measured.width, height: n.measured.height });
            }
        }
        let cancelled = false;
        setLayoutError(undefined);
        layoutGraph(latest.current.model, sizes).then(
            (positions: Map<string, Point>) => {
                if (cancelled) return;
                setNodes((prev) => prev.map((n) => ({ ...n, position: positions.get(n.id) ?? n.position })));
                setLaidOut(drawn);
                requestAnimationFrame(() => void flow.fitView({ padding: 0.1, maxZoom: 1 }));
            },
            (e: unknown) => {
                // ELK is loaded on demand; the inspector still works, and the layout can be tried again
                if (!cancelled) setLayoutError(e instanceof Error ? e.message : String(e));
            },
        );
        return () => {
            cancelled = true;
        };
    }, [initialised, drawn, laidOut, flow, setNodes, attempt]);

    // biome-ignore lint/correctness/useExhaustiveDependencies: `fitKey` is the panel's size
    useEffect(() => {
        if (!laidOut) return;
        const frame = requestAnimationFrame(() => void flow.fitView({ padding: 0.1, maxZoom: 1 }));
        return () => cancelAnimationFrame(frame);
    }, [fitKey, laidOut, flow]);

    // biome-ignore lint/correctness/useExhaustiveDependencies: `drawn`, `edgeText` and `litKey` stand for the pairs and lit set
    const edges: Edge[] = useMemo(() => {
        const { model, pairs, lit } = latest.current;
        const title = (key: string) => {
            const item = model.byKey.get(key);
            return item ? itemTitle(item) : key;
        };
        return pairs.map((p) => ({
            id: `${p.from}>${p.to}`,
            ariaLabel: `${title(p.from)} to ${title(p.to)}: ${p.labels.join(", ")}`,
            source: p.from,
            target: p.to,
            label: p.labels.length > 2 ? `${p.labels[0]} +${p.labels.length - 1}` : p.labels.join(", "),
            className: [
                p.labels.includes("writes") ? "gv-e-writes" : "",
                lit && !(lit.has(p.from) && lit.has(p.to)) ? "gv-dim" : "",
            ].join(" "),
            selectable: false,
        }));
    }, [drawn, edgeText, litKey]);

    return (
        <BoardItems.Provider value={{ model, selected, lit, onSelect }}>
            {layoutError && (
                <div className="gv-banner gv-layout-error" role="alert">
                    The graph couldn't be laid out: {layoutError}.{" "}
                    <button type="button" onClick={() => setAttempt((n) => n + 1)}>
                        Try again
                    </button>
                </div>
            )}
            <ReactFlow
                nodes={nodes}
                edges={edges}
                onNodesChange={onNodesChange}
                nodeTypes={nodeTypes}
                onPaneClick={onPane}
                nodesFocusable={false}
                nodesDraggable={false}
                nodesConnectable={false}
                elementsSelectable={false}
                minZoom={0.2}
                maxZoom={2}
            />
        </BoardItems.Provider>
    );
}
