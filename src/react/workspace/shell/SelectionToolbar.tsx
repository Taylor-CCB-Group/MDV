/** PROTOTYPE — actions on the selected chart. Per-type quick fields wait. */
import { CopyIcon, FilterXIcon, PanelRightIcon, SlidersHorizontalIcon, Trash2Icon } from "lucide-react";
import { useState } from "react";
import { chartIcon } from "@/react/chartCard/chartIcon";
import type { CardRuntime, ChartSummary } from "@/react/chartCard/types";
import type { WorkspaceRuntime } from "../types";
import AddChartButton from "./AddChartButton";
import "./shell.css";

type Props = {
    chart?: ChartSummary;
    runtime: Pick<CardRuntime, "duplicateChart" | "deleteChart" | "clearFilter"> &
        Pick<WorkspaceRuntime, "chartSources" | "openAddChart" | "resetFilters">;
    loading: boolean;
    /** whether any rows are filtered out, and so there are filters to reset */
    filtered: boolean;
    inspectorOpen: boolean;
    onOpenSettings: () => void;
    onToggleInspector: () => void;
};

export default function SelectionToolbar({
    chart,
    runtime,
    loading,
    filtered,
    inspectorOpen,
    onOpenSettings,
    onToggleInspector,
}: Props) {
    const [duplicating, setDuplicating] = useState(false);
    const Icon = chart && chartIcon(chart.type);
    return (
        <div className="workspace-toolbar" role="toolbar" aria-label="Toolbar">
            <AddChartButton runtime={runtime} disabled={loading} />
            <span className="workspace-toolbar-sep" />
            {chart && Icon ? (
                <>
                    {/* which chart: on a narrow window, its own card says so */}
                    <span className="workspace-toolbar-chart">
                        <Icon className="workspace-card-type" aria-hidden="true" />
                        <strong title={chart.title}>{chart.title}</strong>
                        <span className="workspace-card-ds" title={`Data source: ${chart.dataSource}`}>
                            {chart.dataSource}
                        </span>
                        <span className="workspace-toolbar-sep" />
                    </span>
                    <button
                        type="button"
                        aria-label="Settings for the selected chart"
                        title="Settings"
                        onClick={onOpenSettings}
                    >
                        <SlidersHorizontalIcon aria-hidden="true" />
                        <span>Settings</span>
                    </button>
                    <button
                        type="button"
                        aria-label="Duplicate the selected chart"
                        title="Duplicate"
                        disabled={duplicating}
                        onClick={async () => {
                            setDuplicating(true);
                            await runtime.duplicateChart(chart.id);
                            setDuplicating(false);
                        }}
                    >
                        <CopyIcon aria-hidden="true" />
                        <span>Duplicate</span>
                    </button>
                    <button
                        type="button"
                        className={chart.filtering ? undefined : "is-unavailable"}
                        aria-label="Reset the selected chart's filter"
                        title={chart.filtering ? "Reset this chart's filter" : "This chart is not filtering"}
                        disabled={!chart.filtering}
                        onClick={() => runtime.clearFilter(chart.id)}
                    >
                        <FilterXIcon aria-hidden="true" />
                        <span>Reset filter</span>
                    </button>
                    <button
                        type="button"
                        className="is-danger"
                        aria-label="Delete the selected chart"
                        title="Delete"
                        onClick={() => runtime.deleteChart(chart.id)}
                    >
                        <Trash2Icon aria-hidden="true" />
                        <span>Delete</span>
                    </button>
                </>
            ) : (
                <span className="workspace-toolbar-hint">Select a chart to change it here</span>
            )}
            <span className="workspace-spacer" />
            <button
                type="button"
                className={loading || filtered ? undefined : "is-unavailable"}
                title={filtered ? "Reset the filters on every data source" : "No filters to reset"}
                disabled={loading || !filtered}
                onClick={() => runtime.resetFilters()}
            >
                <FilterXIcon aria-hidden="true" />
                <span>Reset all filters</span>
            </button>
            <span className="workspace-toolbar-sep" />
            <button
                type="button"
                className="workspace-inspector-toggle"
                aria-label="Inspector"
                aria-pressed={inspectorOpen}
                title={inspectorOpen ? "Close inspector" : "Open inspector"}
                onClick={onToggleInspector}
            >
                <PanelRightIcon aria-hidden="true" />
            </button>
        </div>
    );
}
