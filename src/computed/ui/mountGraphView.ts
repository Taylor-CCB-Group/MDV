import { reaction } from "mobx";
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import { GraphViewPanel } from "./GraphViewPanel";

/**
 * Mount the graph view in the legacy UI: over the bottom of the content area, beside it rather
 * than in it (the content area is cleared when the view changes). Fixed to the window, since the
 * content area can be taller than it. The v2 workspace mounts the panel in its own canvas instead.
 */
export function mountGraphView(cm: ChartManager) {
    const project = cm.computed;
    if (!project) return;
    const host = document.createElement("div");
    host.className = "mdv-graph-view-host";
    const place = () => {
        host.style.top = `${Math.max(0, cm.contentDiv.getBoundingClientRect().top)}px`;
    };
    Object.assign(host.style, {
        position: "fixed",
        left: "0",
        right: "0",
        bottom: "0",
        pointerEvents: "none",
        zIndex: "20",
    });
    place();
    window.addEventListener("resize", place);
    cm.containerDiv.appendChild(host);
    // shown from a chart or datasource that is fullscreen, it would open behind it
    reaction(
        () => project.graphView.open && project.graphView.selected,
        (showing) => {
            const full = document.fullscreenElement;
            if (showing !== false && full && !full.contains(host)) void document.exitFullscreen();
        },
    );
    createMdvPortal(createElement(GraphViewPanel, { project }), host, undefined, cm);
}
