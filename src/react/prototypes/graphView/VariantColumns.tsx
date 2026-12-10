/**
 * PROTOTYPE (graph view, #784) — Variant A, "Bottom panel": the dataflow mock-up's columns
 * (Sources → Nodes → Tables → Charts, with drawn edges, the inspector beside them) in a panel laid
 * over the bottom of the view, so the charts stay in sight above it. Its top edge resizes it; it
 * can be maximised to fill the view. The same panel is mounted in the v2 workspace's canvas.
 */
import { observer } from "mobx-react-lite";
import { type PointerEvent, useLayoutEffect, useRef, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { type Column, type GraphModel, lineage } from "./model";
import NodeInspector, { StatusBadge } from "./NodeInspector";

const COLUMNS: Column[] = ["Sources", "Nodes", "Tables", "Charts"];
const MIN_HEIGHT = 160;

type Props = {
    cm: ChartManager;
    model: GraphModel;
    selected?: string;
    onSelect(id: string | undefined): void;
    open: boolean;
    onOpen(open: boolean): void;
};

type Path = { d: string; key: string; style: string; label: string; lx: number; ly: number; lit: boolean };

/** The launcher while the panel is closed: a tab on the bottom edge of the view. */
export function GraphLauncher({ onOpen }: { onOpen(): void }) {
    return (
        <button type="button" className="gv-a-tab" onClick={onOpen} title="Show how this project's tables are computed">
            <GraphIcon /> Computed graph
        </button>
    );
}

export function GraphIcon() {
    return (
        <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="2" aria-hidden="true">
            <rect x="3" y="3" width="6" height="6" rx="1" />
            <rect x="15" y="9" width="6" height="6" rx="1" />
            <rect x="3" y="15" width="6" height="6" rx="1" />
            <path d="M9 6h3a3 3 0 0 1 3 3v1M9 18h3a3 3 0 0 0 3-3v-1" />
        </svg>
    );
}

const VariantColumns = observer(function VariantColumns({ cm, model, selected, onSelect, open, onOpen }: Props) {
    const panelRef = useRef<HTMLDivElement>(null);
    const boardRef = useRef<HTMLDivElement>(null);
    const cardRefs = useRef(new Map<string, HTMLElement>());
    const [paths, setPaths] = useState<Path[]>([]);
    const [height, setHeight] = useState(340);
    const [maximised, setMaximised] = useState(false);
    const lit = selected ? lineage(model, selected) : undefined;
    const item = selected ? model.byId.get(selected) : undefined;

    // biome-ignore lint/correctness/useExhaustiveDependencies: re-measure whenever the model, selection or size changes
    useLayoutEffect(() => {
        const board = boardRef.current;
        if (!board || !open) return;
        const measure = () => {
            const b = board.getBoundingClientRect();
            const next: Path[] = [];
            for (const e of model.edges) {
                const from = cardRefs.current.get(e.from)?.getBoundingClientRect();
                const to = cardRefs.current.get(e.to)?.getBoundingClientRect();
                if (!from || !to) continue;
                const x1 = from.right - b.left + board.scrollLeft;
                const y1 = from.top + from.height / 2 - b.top + board.scrollTop;
                const x2 = to.left - b.left + board.scrollLeft;
                const y2 = to.top + to.height / 2 - b.top + board.scrollTop;
                // same column (node → node): loop round the right side
                const same = Math.abs(from.left - to.left) < 4;
                const d = same
                    ? `M${x1},${y1} C${x1 + 40},${y1} ${x1 + 40},${y2} ${x1},${y2}`
                    : `M${x1},${y1} C${(x1 + x2) / 2},${y1} ${(x1 + x2) / 2},${y2} ${x2},${y2}`;
                next.push({
                    d,
                    key: `${e.from}>${e.to}>${e.label}`,
                    style: e.style,
                    label: e.label,
                    lx: same ? x1 + 32 : (x1 + x2) / 2,
                    ly: (y1 + y2) / 2 - 4,
                    lit: !lit || (lit.has(e.from) && lit.has(e.to)),
                });
            }
            setPaths(next);
        };
        measure();
        const ro = new ResizeObserver(measure);
        ro.observe(board);
        return () => ro.disconnect();
    }, [model, selected, open, height, maximised]);

    if (!open) return <GraphLauncher onOpen={() => onOpen(true)} />;

    const startResize = (e: PointerEvent<HTMLDivElement>) => {
        const host = panelRef.current?.parentElement;
        if (!host) return;
        e.preventDefault();
        setMaximised(false);
        const handle = e.currentTarget;
        handle.setPointerCapture(e.pointerId);
        const bottom = host.getBoundingClientRect().bottom;
        const max = host.clientHeight - 24;
        const move = (ev: globalThis.PointerEvent) =>
            setHeight(Math.max(MIN_HEIGHT, Math.min(max, bottom - ev.clientY)));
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
            className={`gv-a${maximised ? " gv-max" : ""}`}
            style={maximised ? undefined : { height }}
            aria-label="Computed graph"
        >
            <div
                className="gv-a-grip"
                role="separator"
                aria-orientation="horizontal"
                aria-label="Resize the graph panel"
                onPointerDown={startResize}
                onDoubleClick={() => setMaximised((m) => !m)}
            />
            <header className="gv-a-head">
                <strong className="gv-a-title">
                    <GraphIcon /> Computed graph
                </strong>
                <span className="gv-muted">Read-only. Click anything to inspect it.</span>
                <span className="gv-legend">
                    <i className="gv-l-edge" /> input <i className="gv-l-writes" /> writes{" "}
                    <i className="gv-l-byName" /> by name <i className="gv-l-draws" /> draws
                </span>
                <button
                    type="button"
                    className="gv-x"
                    aria-label={maximised ? "Restore the panel" : "Maximise the panel"}
                    title={maximised ? "Restore" : "Fill the view"}
                    onClick={() => setMaximised((m) => !m)}
                >
                    {maximised ? "▾" : "▴"}
                </button>
                <button type="button" className="gv-x" aria-label="Close the graph" onClick={() => onOpen(false)}>
                    ×
                </button>
            </header>
            <div className="gv-a-body">
                <div
                    className="gv-a-board"
                    ref={boardRef}
                    onClick={(e) => e.target === e.currentTarget && onSelect(undefined)}
                    onKeyDown={undefined}
                >
                    <svg className="gv-a-edges" aria-hidden="true">
                        {paths.map((p) => (
                            <g key={p.key} className={`gv-e gv-e-${p.style}${p.lit ? "" : " gv-dim"}`}>
                                <path d={p.d} />
                                <text x={p.lx} y={p.ly}>
                                    {p.label}
                                </text>
                            </g>
                        ))}
                    </svg>
                    {COLUMNS.map((col) => (
                        <div key={col} className="gv-a-col">
                            <div className="gv-kind">{col}</div>
                            {model.items
                                .filter((i) => i.column === col)
                                .map((i) => (
                                    <button
                                        type="button"
                                        key={i.id}
                                        ref={(el) => {
                                            if (el) cardRefs.current.set(i.id, el);
                                            else cardRefs.current.delete(i.id);
                                        }}
                                        className={`gv-card gv-card-${i.kind}${selected === i.id ? " gv-sel" : ""}${lit && !lit.has(i.id) ? " gv-dim" : ""}`}
                                        onClick={() => onSelect(i.id)}
                                    >
                                        <div className="gv-kind">{i.type}</div>
                                        <div className="gv-card-title">{i.title}</div>
                                        <StatusBadge cm={cm} item={i} />
                                    </button>
                                ))}
                        </div>
                    ))}
                    {model.items.length === 0 && <div className="gv-muted">This project has no computed graph.</div>}
                </div>
                <aside className="gv-a-insp">
                    {item ? (
                        <NodeInspector cm={cm} model={model} item={item} onSelect={onSelect} />
                    ) : (
                        <div className="gv-muted">
                            Select a node, table or chart. What is saved is how each table is made, not its rows.
                        </div>
                    )}
                </aside>
            </div>
        </section>
    );
});

export default VariantColumns;
