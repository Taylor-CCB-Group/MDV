import { EyeOffIcon } from "lucide-react";
import type { InspectorTab } from "@/react/inspector/Inspector";
import type { DataSourceSummary } from "@/react/inspector/types";
import type { WorkspaceRuntime } from "../types";
import type { WorkspaceSnapshot } from "../WorkspaceSession";
import ViewTabs from "./ViewTabs";
import "./shell.css";

/** How many data sources the status bar shows before the rest are counted. */
const SHOWN_SOURCES = 3;

/** Each data source with its filtered rows; any one opens the inspector's Data tab. */
function DataSources({ dataSources, onOpen }: { dataSources: readonly DataSourceSummary[]; onOpen: () => void }) {
    // one not computed yet has no rows to show; the Data tab lists it
    const withRows = dataSources.filter(({ computed }) => computed);
    const rest = withRows.length - SHOWN_SOURCES;
    return (
        <div className="workspace-data-chips">
            {withRows.slice(0, SHOWN_SOURCES).map(({ name, label, filtered, total }) => (
                <button
                    type="button"
                    key={name}
                    className="workspace-data-chip"
                    title={`${label}: ${filtered.toLocaleString()} of ${total.toLocaleString()} rows pass the filters`}
                    onClick={onOpen}
                >
                    <span className="workspace-data-chip-name">{label}</span>
                    <span className="workspace-data-chip-count">
                        {filtered.toLocaleString()} / {total.toLocaleString()}
                    </span>
                    <span className="workspace-data-bar" aria-hidden="true">
                        <i style={{ width: `${total ? (100 * filtered) / total : 0}%` }} />
                    </span>
                </button>
            ))}
            {rest > 0 && (
                <button type="button" className="workspace-data-chip" title="Show every data source" onClick={onOpen}>
                    +{rest} more
                </button>
            )}
            {/* on a narrow window, in place of the chips */}
            <button
                type="button"
                className="workspace-data-chip workspace-data-summary"
                title="Show the data sources"
                onClick={onOpen}
            >
                {dataSources.length} data source{dataSources.length === 1 ? "" : "s"}
            </button>
        </div>
    );
}

/** The view's tabs, its data sources, and any charts hidden from it. */
export default function StatusBar({
    runtime,
    snapshot,
    stacked,
    onOpenInspector,
}: {
    runtime: Pick<WorkspaceRuntime, "openView" | "addView" | "openGallery">;
    snapshot: WorkspaceSnapshot;
    /** a tiling too narrow to show as tiles, shown one chart above another */
    stacked: boolean;
    onOpenInspector: (tab: InspectorTab) => void;
}) {
    const hidden = snapshot.hiddenCharts.size;
    return (
        <footer className="workspace-statusbar">
            <ViewTabs runtime={runtime} snapshot={snapshot} />
            <div className="workspace-status-info">
                {hidden > 0 && (
                    <button
                        type="button"
                        className="workspace-status-link"
                        title="Show the view's charts, to bring hidden ones back"
                        onClick={() => onOpenInspector("charts")}
                    >
                        <EyeOffIcon aria-hidden="true" />
                        {hidden} hidden
                    </button>
                )}
                <DataSources dataSources={snapshot.dataSources} onOpen={() => onOpenInspector("data")} />
                {stacked && (
                    <span className="workspace-layout-status" role="status">
                        Stacked: widen the window to edit tiles
                    </span>
                )}
            </div>
        </footer>
    );
}
