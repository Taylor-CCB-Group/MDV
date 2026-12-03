import RegionFocusControl from "@/react/components/RegionFocusControl";
import type { DataSourceSummary } from "@/react/inspector/types";
import type { WorkspaceRuntime } from "../types";
import type { WorkspaceSnapshot } from "../WorkspaceSession";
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

/** The view's tabs, its region focus, the grid's columns, data sources and how many charts there are. */
export default function StatusBar({
    runtime,
    snapshot,
    columns,
}: {
    runtime: Pick<WorkspaceRuntime, "openView" | "addView" | "regionFocusSources">;
    snapshot: WorkspaceSnapshot;
    columns: number;
}) {
    return (
        <footer className="workspace-statusbar">
            <ViewTabs runtime={runtime} snapshot={snapshot} />
            {/* until the filter bar lands: the view's region focus (docs/design/region-focus.md) */}
            {runtime.regionFocusSources().map((source) => (
                <RegionFocusControl key={source.dataSource} source={source} />
            ))}
            <span className="workspace-layout-status">{columns}-column grid</span>
            <DataSourcesMenu dataSources={snapshot.dataSources} />
            <span className="workspace-count">
                {snapshot.charts.length} charts
                {snapshot.hiddenCharts.size > 0 && ` · ${snapshot.hiddenCharts.size} hidden`}
            </span>
        </footer>
    );
}
