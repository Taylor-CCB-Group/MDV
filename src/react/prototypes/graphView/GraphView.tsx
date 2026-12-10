/**
 * PROTOTYPE (graph view, #784) — throwaway. Three variants of the read-only computed-graph view,
 * switchable via `?graphView=A|B|C` and the floating bar, over the live project:
 *   A "Bottom panel": the dataflow mock-up's columns in a resizable panel over the bottom of the view.
 *   B "Side panel": an inspector tab beside the charts, a list in evaluation order.
 *   C "Focus": no standing view; "Show in graph" opens one thing and its neighbours.
 */
import { observer } from "mobx-react-lite";
import { useEffect, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { useGraphState } from "./useGraphState";
import VariantColumns from "./VariantColumns";
import VariantFocus from "./VariantFocus";
import VariantSidePanel from "./VariantSidePanel";

export const VARIANTS = ["A", "B", "C"] as const;
export type Variant = (typeof VARIANTS)[number];
const NAMES: Record<Variant, string> = { A: "Bottom panel (columns)", B: "Side panel (list)", C: "Focus (show in graph)" };

function setUrlVariant(v: Variant) {
    const url = new URL(window.location.href);
    url.searchParams.set("graphView", v);
    window.history.replaceState(window.history.state, "", url);
}

function Switcher({ variant, onVariant }: { variant: Variant; onVariant(v: Variant): void }) {
    const step = (d: number) => onVariant(VARIANTS[(VARIANTS.indexOf(variant) + d + VARIANTS.length) % VARIANTS.length]);
    useEffect(() => {
        const onKey = (e: KeyboardEvent) => {
            const t = e.target as HTMLElement | null;
            if (t?.closest("input, textarea, select, [contenteditable]")) return;
            if (!e.altKey) return; // Alt+←/→, so the charts keep their arrow keys
            if (e.key === "ArrowLeft") step(-1);
            if (e.key === "ArrowRight") step(1);
        };
        window.addEventListener("keydown", onKey);
        return () => window.removeEventListener("keydown", onKey);
    });
    return (
        <div className="gv-switcher" role="toolbar" aria-label="Prototype variant">
            <button type="button" aria-label="Previous variant" onClick={() => step(-1)}>
                ‹
            </button>
            <span>
                PROTOTYPE · {variant} ({NAMES[variant]})
            </span>
            <button type="button" aria-label="Next variant" onClick={() => step(1)}>
                ›
            </button>
        </div>
    );
}

const GraphView = observer(function GraphView({ cm, initial }: { cm: ChartManager; initial: Variant }) {
    const [variant, setVariant] = useState<Variant>(initial);
    const props = useGraphState(cm, initial === "B");
    const onVariant = (v: Variant) => {
        setVariant(v);
        setUrlVariant(v);
    };
    return (
        <div className={`gv-root gv-root-${variant}${props.open ? " gv-open" : ""}`}>
            {variant === "A" && <VariantColumns {...props} />}
            {variant === "B" && <VariantSidePanel {...props} />}
            {variant === "C" && <VariantFocus {...props} />}
            {!import.meta.env.PROD && <Switcher variant={variant} onVariant={onVariant} />}
        </div>
    );
});

export default GraphView;
