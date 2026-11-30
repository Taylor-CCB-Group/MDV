/** PROTOTYPE — in-memory workspace state. No persistence by design. */
import type { Layout12 } from "@/react/prototypes/layoutLab/engine";
import type { LegacyChartSummary, LegacyDataSourceSummary, LegacyViewSnapshot } from "./LegacyChartAdapter";

export type WorkspaceSnapshot = {
    generation: number;
    status: "loading" | "ready";
    viewId: string;
    availableViews: readonly string[];
    dataSources: readonly LegacyDataSourceSummary[];
    charts: readonly LegacyChartSummary[];
    layout: Layout12;
    selectedChartIds: readonly string[];
    dirty: boolean;
};

export class WorkspaceSession {
    private listeners = new Set<() => void>();
    private state: WorkspaceSnapshot;

    constructor(snapshot: LegacyViewSnapshot) {
        this.state = {
            generation: 0,
            status: "ready",
            ...snapshot,
            selectedChartIds: [],
            dirty: false,
        };
    }

    getSnapshot = (): WorkspaceSnapshot => this.state;

    subscribe = (listener: () => void): (() => void) => {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    };

    beginViewChange() {
        this.state = { ...this.state, generation: this.state.generation + 1, status: "loading" };
        this.emit();
    }

    replaceView(snapshot: LegacyViewSnapshot) {
        this.state = {
            generation: this.state.generation + 1,
            status: "ready",
            ...snapshot,
            selectedChartIds: [],
            dirty: false,
        };
        this.emit();
    }

    updateDataSources(dataSources: readonly LegacyDataSourceSummary[]) {
        this.state = { ...this.state, dataSources };
        this.emit();
    }

    selectChart(chartId: string) {
        this.state = { ...this.state, selectedChartIds: [chartId] };
        this.emit();
    }

    setLayout(layout: Layout12) {
        this.state = { ...this.state, layout, dirty: true };
        this.emit();
    }

    copyableState() {
        const { viewId, charts, layout } = this.state;
        return { version: 2, viewId, charts, layout };
    }

    private emit() {
        for (const listener of this.listeners) listener();
    }
}
