/**
 * PROTOTYPE — mount the workspace. Over the old runtime's first view once it is ready; or, when the
 * workspace runtime opens views itself, at once, with its first view loading.
 */
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import { LegacyAppEnd, LegacyAppStart } from "./legacy/LegacyAppActions";
import { LegacyChartAdapter } from "./legacy/LegacyChartAdapter";
import { chartManagerRegistryHost, type ViewSource } from "./legacy/registryRuntimeHost";
import { WorkspaceNotices } from "./notices";
import { RegistryRuntime } from "./runtime/RegistryRuntime";
import type { WorkspaceRuntime } from "./types";
import Workspace from "./Workspace";

/**
 * @param views given when the workspace runtime opens views itself (the "Workspace runtime"
 * developer setting), with `cm` made to open none: how the views are read
 */
export function startWorkspace(cm: ChartManager, views?: ViewSource) {
    let adapter: WorkspaceRuntime;
    let start: (() => Promise<void>) | undefined;
    // shown by the workspace itself: the old runtime's alerts are under it
    const notices = new WorkspaceNotices();
    if (views) {
        const runtime = new RegistryRuntime(chartManagerRegistryHost(cm, views, notices));
        // views chosen in the gallery, and the next one after a view is deleted, open here
        cm.viewManager.viewOpener = (viewId) => void runtime.openView(viewId);
        cm.viewManager.onViewRenamed = (oldName, newName) => runtime.viewRenamed(oldName, newName);
        // the gallery renames views through the runtime, so their workspace copies are renamed too
        cm.viewManager.viewRenamer = (oldName, newName) => runtime.renameView(oldName, newName);
        // ChartManager is told the project is view only (standInView.ts); the gallery's renames and
        // reorders go through the runtime and the server, so it is told the real permission
        cm.viewManager.galleryEditable = views.editable;
        // the gallery shows the thumbnail a view was saved with here, before its pane view's
        cm.viewManager.viewImageLoader = (viewId) => runtime.thumbnailOf(viewId);
        start = () => runtime.start();
        adapter = runtime;
    } else adapter = new LegacyChartAdapter(cm, notices);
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
                notices,
                appStart: createElement(LegacyAppStart),
                appEnd: createElement(LegacyAppEnd),
            }),
            host,
            undefined,
            cm,
        );
    };

    mount();
    // after mounting, so the workspace shows the first view loading
    return start?.();
}
