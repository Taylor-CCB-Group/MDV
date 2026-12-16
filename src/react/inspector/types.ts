import type { ReactNode } from "react";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import type { ChartSummary } from "@/react/chartCard/types";
import type { Layout12, Rect } from "@/react/layout/engine";

export type DataSourceSummary = {
    name: string;
    /** what it is shown as, where that differs from `name` */
    label: string;
    columnCount: number;
    /**
     * False for a derived datasource the computed graph defines that has not been computed: it has
     * no rows yet (`filtered` and `total` are 0) until `computeDataSource` computes it.
     */
    computed: boolean;
    /** Not computed, and computed per sample by the views that show them, never all at once here. */
    perSample?: boolean;
    /** Computed, but some of the nodes writing it failed, so their columns are empty. */
    error?: string;
    filtered: number;
    total: number;
};

export type ColumnSummary = { field: string; name: string; datatype: string };

/** Something a chart would otherwise show in a dialog of its own, shown below its settings. */
export type ChartPanelView = { id: string; label: string; content: ReactNode };

export interface InspectorRuntime {
    /** A chart's settings, to show in a panel. */
    settingsPanel(chartId: string): ReactNode;
    /** The chart's other panels, such as its layers, to show below its settings. */
    chartPanels(chartId: string): ChartPanelView[];
    columns(dataSource: string): ColumnSummary[];
    /** Removes the filters on one data source, or on them all. */
    resetFilters(dataSource?: string): void;
    /** Computes a derived data source that has not been computed yet. Rejects if it fails. */
    computeDataSource(dataSource: string): Promise<void>;
    /** The project's computed graph, for "Show in graph" on its derived tables. */
    readonly computed?: ProjectComputed;
}

/** What the inspector shows: the view's charts, where they are, and its data sources. */
export type InspectorState = {
    status: "loading" | "ready" | "failed";
    charts: readonly ChartSummary[];
    dataSources: readonly DataSourceSummary[];
    layout: Layout12;
    selectedChartIds: readonly string[];
    lockedChartIds: ReadonlySet<string>;
    hiddenCharts: ReadonlyMap<string, Rect>;
    /** the shown charts in order where they are not on the grid, such as when tiled */
    order?: readonly string[];
};
