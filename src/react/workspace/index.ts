/** PROTOTYPE — mount the first workspace slice after the initial legacy view is ready. */
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import { LegacyAppEnd, LegacyAppStart } from "./legacy/LegacyAppActions";
import { LegacyChartAdapter } from "./legacy/LegacyChartAdapter";
import Workspace from "./Workspace";

export function startWorkspace(cm: ChartManager) {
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
            // over the old menu bar too: its actions are in the workspace's app bar
            top: "0",
            right: "0",
            bottom: "0",
            left: "0",
            zIndex: "50",
        });
        cm.containerDiv.appendChild(host);
        // the old menu bar stays where it is, under the workspace, but out of reach of keyboards and screen readers
        cm.menuBar.inert = true;
        createMdvPortal(
            createElement(Workspace, {
                runtime: adapter,
                appStart: createElement(LegacyAppStart),
                appEnd: createElement(LegacyAppEnd),
            }),
            host,
            undefined,
            cm,
        );
    };

    mount();
}
