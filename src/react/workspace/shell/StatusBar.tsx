import type { DataSourceSummary } from "@/react/inspector/types";
import type { WorkspaceRuntime } from "../types";
import type { LayoutMode, WorkspaceSnapshot } from "../WorkspaceSession";
import ViewTabs from "./ViewTabs";
import "./shell.css";

function DataSourcesMenu({ dataSources }: { dataSources: readonly DataSourceSummary[] }) {
    return (
        <details className="workspace-status-menu workspace-data-menu">
            <summary title="Data-source row counts">
                {dataSources.length} data source{dataSources.length === 1 ? "" : "s"}
            </summary>
            <div className="workspace-popover workspace-data-list">
                {dataSources.map((dataSource) => {
                    const percent = dataSource.total ? (100 * dataSource.filtered) / dataSource.total : 0;
                    return (
                        <div className="workspace-data-row" key={dataSource.name}>
                            <div>
                                <strong>{dataSource.label}</strong>
                                <span>
                                    {dataSource.filtered.toLocaleString()} / {dataSource.total.toLocaleString()}
                                </span>
                            </div>
                            <span className="workspace-data-bar">
                                <i style={{ width: `${percent}%` }} />
                            </span>
                        </div>
                    );
                })}
            </div>
        </details>
    );
}

const MODES: { mode: LayoutMode; label: string; title: string }[] = [
    { mode: "grid", label: "Grid", title: "Lay the view out on a 12-column grid" },
    { mode: "tiling", label: "Tiling", title: "Tile the view's charts to fill the canvas" },
];

/** The view's tabs, its layout mode, data sources and how many charts there are. */
export default function StatusBar({
    runtime,
    snapshot,
    columns,
    stacked,
    onModeChange,
}: {
    runtime: Pick<WorkspaceRuntime, "openView" | "addView" | "openGallery">;
    snapshot: WorkspaceSnapshot;
    columns: number;
    /** a tiling too narrow to show as tiles, shown one chart above another */
    stacked: boolean;
    onModeChange: (mode: LayoutMode) => void;
}) {
    const loading = snapshot.status !== "ready";
    return (
        <footer className="workspace-statusbar">
            <ViewTabs runtime={runtime} snapshot={snapshot} />
            <div className="workspace-status-info">
                <fieldset className="workspace-mode-switch" aria-label="Layout">
                    {MODES.map(({ mode, label, title }) => (
                        <button
                            key={mode}
                            type="button"
                            aria-pressed={snapshot.mode === mode}
                            title={title}
                            disabled={loading}
                            onClick={() => onModeChange(mode)}
                        >
                            {label}
                        </button>
                    ))}
                </fieldset>
                <span className="workspace-layout-status" role="status">
                    {snapshot.mode === "grid"
                        ? `${columns}-column grid`
                        : stacked
                          ? "Stacked: widen the window to edit tiles"
                          : "Tiled"}
                </span>
                <DataSourcesMenu dataSources={snapshot.dataSources} />
                <span className="workspace-count">
                    {snapshot.charts.length} charts
                    {snapshot.hiddenCharts.size > 0 && ` · ${snapshot.hiddenCharts.size} hidden`}
                </span>
            </div>
        </footer>
    );
}
