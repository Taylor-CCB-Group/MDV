import type { ProjectComputed } from "@/computed/derivedDataSources";

/** What a chart's card shows, and what it needs from the runtime its chart belongs to. */

export type Point = { x: number; y: number };

export type ChartSummary = {
    id: string;
    title: string;
    type: string;
    dataSource: string;
    /** the author's description of the chart, if there is one */
    description: string;
    /** whether the chart is filtering its data source */
    filtering: boolean;
};

/**
 * A card whose chart is not shown: being built as its view opens, or again on its data source's
 * new store; or that could not be, the first time or again.
 */
export type CardBuild = "building" | "build-failed" | "rebuilding" | "failed";

/** Something a chart offers that the card has no control of its own for. */
export type ChartAction = { id: string; label: string; disabled: boolean; run(at: Point): void };

/** A chart shown in a card; `release` gives it back. */
export type HostedChart = {
    notifySizeSettled(): void;
    release(): void;
};

export interface CardRuntime {
    /** What the chart's own title bar and menu offer, apart from what the card does itself. */
    chartActions(chartId: string): ChartAction[];
    clearFilter(chartId: string): void;
    /** Copies a chart. False if it could not be created. */
    duplicateChart(chartId: string): Promise<boolean>;
    deleteChart(chartId: string): void;
    /** Shows the chart in `slot`. */
    hostChart(chartId: string, slot: HTMLElement): HostedChart;
    /** Reports changes to a chart's title and filtering state; returns how to stop. */
    watchChart(chartId: string): () => void;
    /** The project's computed graph, for "Show in graph" on charts of its derived tables. */
    readonly computed?: ProjectComputed;
}
