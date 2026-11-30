/** PROTOTYPE — actions on the selected chart. Per-type quick fields wait. */
import { CopyIcon, SlidersHorizontalIcon, Trash2Icon } from "lucide-react";
import { useState } from "react";
import type { LegacyChartAdapter, LegacyChartSummary } from "./LegacyChartAdapter";
import { chartIcon, pointOf } from "./WorkspaceCardHeader";

export default function WorkspaceToolbar({
    chart,
    adapter,
}: {
    chart?: LegacyChartSummary;
    adapter: LegacyChartAdapter;
}) {
    const [duplicating, setDuplicating] = useState(false);
    const Icon = chart && chartIcon(chart.type);
    return (
        <div className="workspace-toolbar" role="toolbar" aria-label="Selected chart">
            {chart && Icon ? (
                <>
                    <Icon className="workspace-card-type" aria-hidden="true" />
                    <strong title={chart.title}>{chart.title}</strong>
                    <span className="workspace-card-ds" title={`Data source: ${chart.dataSource}`}>
                        {chart.dataSource}
                    </span>
                    <span className="workspace-toolbar-sep" />
                    <button
                        type="button"
                        aria-label="Settings for the selected chart"
                        title="Settings"
                        onClick={(e) => adapter.openSettings(chart.id, pointOf(e))}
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
                            await adapter.duplicateChart(chart.id);
                            setDuplicating(false);
                        }}
                    >
                        <CopyIcon aria-hidden="true" />
                        <span>Duplicate</span>
                    </button>
                    <button
                        type="button"
                        className="is-danger"
                        aria-label="Delete the selected chart"
                        title="Delete"
                        onClick={() => adapter.deleteChart(chart.id)}
                    >
                        <Trash2Icon aria-hidden="true" />
                        <span>Delete</span>
                    </button>
                </>
            ) : (
                <span className="workspace-toolbar-hint">Select a chart to change it here</span>
            )}
        </div>
    );
}
