/** PROTOTYPE — mount the first workspace slice after the initial legacy view is ready. */
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import { LegacyChartAdapter } from "./LegacyChartAdapter";
import WorkspacePrototype from "./WorkspacePrototype";

export function startWorkspacePrototype(cm: ChartManager) {
    const adapter = new LegacyChartAdapter(cm);
    let mounted = false;
    const mount = () => {
        if (mounted) return;
        mounted = true;
        const host = document.createElement("div");
        host.id = "mdv-workspace-preview";
        cm.containerDiv.style.position = "relative";
        Object.assign(host.style, {
            position: "absolute",
            top: `${cm.contentDiv.offsetTop}px`,
            right: "0",
            bottom: "0",
            left: "0",
            zIndex: "50",
        });
        cm.containerDiv.appendChild(host);
        createMdvPortal(createElement(WorkspacePrototype, { adapter }), host, undefined, cm);
    };

    mount();
}
