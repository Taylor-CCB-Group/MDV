/**
 * PROTOTYPE (graph view, #784) — Variant A, "Pane": the graph is a peer of the view. It takes the
 * whole content area (as a workspace pane or view tab would), Sources → Nodes → Tables → Charts in
 * columns with drawn edges, and the inspector docked on the right. As the dataflow mock-up.
 */
import { observer } from "mobx-react-lite";
import { useLayoutEffect, useRef, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { type Column, type GraphModel, lineage } from "./model";
import NodeInspector, { StatusBadge } from "./NodeInspector";

const COLUMNS: Column[] = ["Sources", "Nodes", "Tables", "Charts"];

type Props = {
    cm: ChartManager;
    model: GraphModel;
    selected?: string;
    onSelect(id: string | undefined): void;
    open: boolean;
    onOpen(open: boolean): void;
};

type Path = { d: string; key: string; style: string; label: string; lx: number; ly: number; lit: boolean };

const VariantColumns = observer(function VariantColumns({ cm, model, selected, onSelect, open, onOpen }: Props) {
    const boardRef = useRef<HTMLDivElement>(null);
    const cardRefs = useRef(new Map<string, HTMLElement>());
    const [paths, setPaths] = useState<Path[]>([]);
    const lit = selected ? lineage(model, selected) : undefined;
    const item = selected ? model.byId.get(selected) : undefined;

    // biome-ignore lint/correctness/useExhaustiveDependencies: re-measure whenever the model or selection changes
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
                    ? `M${x1},${y1} C${x1 + 50},${y1} ${x1 + 50},${y2} ${x1},${y2}`
                    : `M${x1},${y1} C${(x1 + x2) / 2},${y1} ${(x1 + x2) / 2},${y2} ${x2},${y2}`;
                next.push({
                    d,
                    key: `${e.from}>${e.to}>${e.label}`,
                    style: e.style,
                    label: e.label,
                    lx: same ? x1 + 40 : (x1 + x2) / 2,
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
    }, [model, selected, open]);

    if (!open) {
        return (
            <button type="button" className="gv-a-tab" onClick={() => onOpen(true)}>
                ◇ Graph
            </button>
        );
    }

    return (
        <div className="gv-a">
            <header className="gv-a-head">
                <div className="gv-a-tabs">
                    <button type="button" className="gv-a-viewtab" onClick={() => onOpen(false)}>
                        Charts
                    </button>
                    <button type="button" className="gv-a-viewtab gv-on">
                        ◇ Computed graph
                    </button>
                </div>
                <span className="gv-muted">
                    Read-only. Sources → nodes → tables → charts. Click anything to inspect it.
                </span>
                <span className="gv-legend">
                    <i className="gv-l-edge" /> input <i className="gv-l-writes" /> writes{" "}
                    <i className="gv-l-byName" /> by name <i className="gv-l-draws" /> draws
                </span>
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
                                        {i.subtitle && <div className="gv-muted gv-mono">{i.subtitle}</div>}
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
        </div>
    );
});

export default VariantColumns;
