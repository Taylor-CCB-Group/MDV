import { LayoutGridIcon } from "lucide-react";
import type { WorkspaceRuntime } from "../types";
import type { WorkspaceSnapshot } from "../WorkspaceSession";
import "./shell.css";

/** The view's tabs, a list of them all, the gallery, and Add view. */
export default function ViewTabs({
    runtime,
    snapshot,
}: {
    runtime: Pick<WorkspaceRuntime, "openView" | "addView" | "openGallery">;
    snapshot: Pick<WorkspaceSnapshot, "viewId" | "availableViews" | "status">;
}) {
    return (
        <nav className="workspace-viewtabs" aria-label="Project views">
            <button type="button" className="workspace-status-icon" title="Add view" onClick={() => runtime.addView()}>
                <span aria-hidden="true">＋</span>
                <span className="sr-only">Add view</span>
            </button>
            <details className="workspace-status-menu">
                <summary className="workspace-status-icon" title="All views" aria-label="All views">
                    ☰
                </summary>
                <div className="workspace-popover workspace-view-list" role="menu">
                    {snapshot.availableViews.map((viewId) => (
                        <button
                            type="button"
                            role="menuitemradio"
                            aria-checked={viewId === snapshot.viewId}
                            key={viewId}
                            disabled={snapshot.status === "loading"}
                            onClick={() => runtime.openView(viewId)}
                        >
                            {viewId}
                        </button>
                    ))}
                </div>
            </details>
            <button
                type="button"
                className="workspace-status-icon"
                title="View gallery"
                aria-label="View gallery"
                onClick={() => runtime.openGallery()}
            >
                <LayoutGridIcon size={15} aria-hidden />
            </button>
            <div className="workspace-viewtab-strip" role="tablist">
                {snapshot.availableViews.map((viewId) => (
                    <button
                        type="button"
                        role="tab"
                        key={viewId}
                        aria-selected={viewId === snapshot.viewId}
                        disabled={snapshot.status === "loading"}
                        title={viewId}
                        onClick={() => runtime.openView(viewId)}
                    >
                        {viewId}
                    </button>
                ))}
            </div>
        </nav>
    );
}
