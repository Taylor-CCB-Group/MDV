import type { ReactNode } from "react";
import type { ChartSummary } from "@/react/chartCard/types";
import type { Layout12, Rect } from "@/react/layout/engine";

export type DataSourceSummary = {
    name: string;
    /** what it is shown as, where that differs from `name` */
    label: string;
    columnCount: number;
    filtered: number;
    total: number;
};

export type ColumnSummary = { field: string; name: string; datatype: string };

export interface InspectorRuntime {
    /** A chart's settings, to show in a panel. */
    settingsPanel(chartId: string): ReactNode;
    columns(dataSource: string): ColumnSummary[];
    /** Removes the filters on one data source, or on them all. */
    resetFilters(dataSource?: string): void;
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
