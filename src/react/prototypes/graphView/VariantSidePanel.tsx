/**
 * PROTOTYPE (graph view, #784) — Variant B, "Side panel": the graph is a tab of the inspector. A
 * narrow panel on the right over the charts, which stay in sight. No canvas: one list in evaluation
 * order, with a rail showing lineage, and each row opening in place into its inspector.
 */
import { observer } from "mobx-react-lite";
import { useEffect, useRef } from "react";
import type ChartManager from "@/charts/ChartManager";
import { downstream, type GraphModel, lineage, ordered, upstream } from "./model";
import NodeInspector, { StatusBadge } from "./NodeInspector";

type Props = {
    cm: ChartManager;
    model: GraphModel;
    selected?: string;
    onSelect(id: string | undefined): void;
    open: boolean;
    onOpen(open: boolean): void;
};

const VariantSidePanel = observer(function VariantSidePanel({ cm, model, selected, onSelect, open, onOpen }: Props) {
    const lit = selected ? lineage(model, selected) : undefined;
    const rowRefs = useRef(new Map<string, HTMLElement>());
    useEffect(() => {
        if (selected) rowRefs.current.get(selected)?.scrollIntoView({ block: "nearest", behavior: "smooth" });
    }, [selected]);

    if (!open) {
        return (
            <button type="button" className="gv-b-tab" onClick={() => onOpen(true)}>
                Graph
            </button>
        );
    }
    let lastColumn = "";
    return (
        <aside className="gv-b">
            <header className="gv-b-head">
                <div className="gv-b-tabs" role="tablist">
                    <span className="gv-b-faketab">Chart</span>
                    <span className="gv-b-faketab">Charts</span>
                    <span className="gv-b-faketab">Data</span>
                    <span className="gv-b-faketab gv-on">Graph</span>
                </div>
                <button type="button" className="gv-x" aria-label="Close" onClick={() => onOpen(false)}>
                    ×
                </button>
            </header>
            <div className="gv-b-list">
                {ordered(model).map((i) => {
                    const header = i.column !== lastColumn ? i.column : undefined;
                    lastColumn = i.column;
                    const ins = upstream(model, i.id).length;
                    const outs = downstream(model, i.id).length;
                    const isSel = selected === i.id;
                    return (
                        <div key={i.id}>
                            {header && <div className="gv-kind gv-b-group">{header}</div>}
                            <div
                                ref={(el) => {
                                    if (el) rowRefs.current.set(i.id, el);
                                    else rowRefs.current.delete(i.id);
                                }}
                                className={`gv-b-row gv-card-${i.kind}${isSel ? " gv-sel" : ""}${lit && !lit.has(i.id) ? " gv-dim" : ""}${lit?.has(i.id) && !isSel ? " gv-lit" : ""}`}
                            >
                                <button
                                    type="button"
                                    className="gv-b-rowbtn"
                                    aria-expanded={isSel}
                                    onClick={() => onSelect(isSel ? undefined : i.id)}
                                >
                                    <span className="gv-b-rail" aria-hidden="true">
                                        {ins > 0 ? "┬" : "○"}
                                    </span>
                                    <span className="gv-b-main">
                                        <span className="gv-kind">{i.type}</span>
                                        <span className="gv-card-title">{i.title}</span>
                                    </span>
                                    <span className="gv-b-meta">
                                        <StatusBadge cm={cm} item={i} />
                                        <span className="gv-muted">
                                            {ins}↘ {outs}↗
                                        </span>
                                    </span>
                                </button>
                                {isSel && (
                                    <div className="gv-b-expand">
                                        <NodeInspector cm={cm} model={model} item={i} onSelect={onSelect} compact />
                                    </div>
                                )}
                            </div>
                        </div>
                    );
                })}
                {model.items.length === 0 && <div className="gv-muted">This project has no computed graph.</div>}
            </div>
        </aside>
    );
});

export default VariantSidePanel;
