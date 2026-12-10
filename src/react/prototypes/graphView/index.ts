/**
 * PROTOTYPE (graph view, #784) — throwaway, dev builds only. Open a project with
 * `?graphView=A`, `?graphView=B` or `?graphView=C` to try the read-only computed-graph view over
 * the live project. Not for main: the answer is recorded on #784 and this folder is deleted.
 */
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import GraphView, { VARIANTS, type Variant } from "./GraphView";
import "./graphView.css";

export const isGraphViewVariant = (v: string | null): v is Variant => VARIANTS.includes(v as Variant);

export function startGraphView(cm: ChartManager, variant: Variant) {
    (window as any).__mdvGraphViewPrototype = true;
    const mount = () => {
        // a sibling over the content area: the content area itself is cleared on view changes
        const host = document.createElement("div");
        cm.containerDiv.style.position = "relative";
        // fixed to the window: the content area can be taller than it, which would put the panel off screen
        Object.assign(host.style, {
            position: "fixed",
            left: "0",
            right: "0",
            bottom: "0",
            top: `${Math.max(0, cm.contentDiv.getBoundingClientRect().top)}px`,
            pointerEvents: "none",
            zIndex: "20",
        });
        cm.containerDiv.appendChild(host);
        createMdvPortal(createElement(GraphView, { cm, initial: variant }), host, undefined, cm);
    };
    const loaded = (cm as unknown as { _toLoadCharts?: Set<unknown> })._toLoadCharts === undefined;
    if (loaded && Object.keys(cm.charts).length) {
        mount();
        return;
    }
    const id = "graph-view-start";
    cm.addListener(id, (type: string) => {
        if (type !== "view_loaded") return;
        cm.removeListener(id);
        mount();
    });
}
