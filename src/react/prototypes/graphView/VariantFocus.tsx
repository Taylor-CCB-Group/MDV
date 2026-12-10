/**
 * PROTOTYPE (graph view, #784) — Variant C, "Focus": no standing graph view at all. "Show in graph"
 * from a layer or table opens a floating card on that one thing: its direct inputs on the left,
 * what reads it on the right, a trail of where you have been, and its inspector underneath.
 * Walking the edges is how you see the rest.
 */
import { observer } from "mobx-react-lite";
import { useEffect, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { downstream, type GraphModel, type Item, upstream } from "./model";
import NodeInspector, { StatusBadge } from "./NodeInspector";

type Props = {
    cm: ChartManager;
    model: GraphModel;
    selected?: string;
    onSelect(id: string | undefined): void;
    open: boolean;
    onOpen(open: boolean): void;
};

function Chip({ cm, item, label, onClick }: { cm: ChartManager; item: Item; label?: string; onClick(): void }) {
    return (
        <button type="button" className={`gv-c-chip gv-card-${item.kind}`} onClick={onClick}>
            {label && <span className="gv-port">{label}</span>}
            <span className="gv-kind">{item.type}</span>
            <span className="gv-card-title">{item.title}</span>
            <StatusBadge cm={cm} item={item} />
        </button>
    );
}

const VariantFocus = observer(function VariantFocus({ cm, model, selected, onSelect, open, onOpen }: Props) {
    const [trail, setTrail] = useState<string[]>([]);
    useEffect(() => {
        if (!selected) return;
        setTrail((t) => {
            const at = t.indexOf(selected);
            return at >= 0 ? t.slice(0, at + 1) : [...t, selected].slice(-6);
        });
    }, [selected]);

    if (!open) {
        return (
            <button type="button" className="gv-c-launch" onClick={() => onOpen(true)}>
                Show in graph…
            </button>
        );
    }
    const item = selected ? model.byId.get(selected) : undefined;
    const close = () => {
        onOpen(false);
        setTrail([]);
    };
    // nothing in focus: the things one would "show in graph" from
    if (!item) {
        const starts = model.items.filter((i) => i.kind === "table" || i.kind === "chart");
        return (
            <div className="gv-c" role="dialog" aria-label="Show in graph">
                <header className="gv-c-head">
                    <b>Show in graph</b>
                    <button type="button" className="gv-x" aria-label="Close" onClick={close}>
                        ×
                    </button>
                </header>
                <p className="gv-muted">
                    In the real thing this opens from a layer's or table's own menu. Pick one to stand in for that.
                </p>
                <div className="gv-c-picks">
                    {starts.map((i) => (
                        <Chip key={i.id} cm={cm} item={i} onClick={() => onSelect(i.id)} />
                    ))}
                </div>
            </div>
        );
    }
    const ins = upstream(model, item.id);
    const outs = downstream(model, item.id);
    return (
        <div className="gv-c" role="dialog" aria-label={`${item.title} in the graph`}>
            <header className="gv-c-head">
                <nav className="gv-c-trail" aria-label="Trail">
                    {trail.map((id, n) => {
                        const t = model.byId.get(id);
                        if (!t) return null;
                        return (
                            <span key={id}>
                                {n > 0 && <span className="gv-muted"> › </span>}
                                <button
                                    type="button"
                                    className={`gv-link${id === selected ? " gv-here" : ""}`}
                                    onClick={() => onSelect(id)}
                                >
                                    {t.title}
                                </button>
                            </span>
                        );
                    })}
                </nav>
                <button type="button" className="gv-x" aria-label="Close" onClick={close}>
                    ×
                </button>
            </header>
            <div className="gv-c-lane">
                <div className="gv-c-side">
                    <div className="gv-kind">Reads</div>
                    {ins.length === 0 && <div className="gv-muted">Nothing: a source</div>}
                    {ins.map((e) => {
                        const o = model.byId.get(e.from);
                        return o && <Chip key={e.from + e.label} cm={cm} item={o} label={e.label} onClick={() => onSelect(o.id)} />;
                    })}
                </div>
                <div className="gv-c-arrow" aria-hidden="true">
                    →
                </div>
                <div className={`gv-c-focus gv-card-${item.kind}`}>
                    <div className="gv-kind">{item.type}</div>
                    <div className="gv-card-title">{item.title}</div>
                    <StatusBadge cm={cm} item={item} />
                </div>
                <div className="gv-c-arrow" aria-hidden="true">
                    →
                </div>
                <div className="gv-c-side">
                    <div className="gv-kind">Read by</div>
                    {outs.length === 0 && <div className="gv-muted">Nothing yet</div>}
                    {outs.map((e) => {
                        const o = model.byId.get(e.to);
                        return o && <Chip key={e.to + e.label} cm={cm} item={o} label={e.label} onClick={() => onSelect(o.id)} />;
                    })}
                </div>
            </div>
            <div className="gv-c-insp">
                <NodeInspector cm={cm} model={model} item={item} onSelect={onSelect} compact />
            </div>
        </div>
    );
});

export default VariantFocus;
