/** PROTOTYPE — in-memory workspace state. No persistence by design. */
import {
    COLS,
    compact,
    findSpot,
    type Layout12,
    type Rect,
    toItems,
    toLayout,
} from "@/react/prototypes/layoutLab/engine";
import type {
    LegacyChartAdapter,
    LegacyChartSummary,
    LegacyDataSourceSummary,
    LegacyViewSnapshot,
} from "./LegacyChartAdapter";

const DEFAULT_SIZE = { w: 4, h: 7 };

export type WorkspaceSnapshot = {
    generation: number;
    status: "loading" | "ready";
    viewId: string;
    availableViews: readonly string[];
    dataSources: readonly LegacyDataSourceSummary[];
    charts: readonly LegacyChartSummary[];
    layout: Layout12;
    selectedChartIds: readonly string[];
    /** charts that keep their place; others flow around them */
    lockedChartIds: ReadonlySet<string>;
    maximisedChartId?: string;
    dirty: boolean;
};

function firstChartId(snapshot: Pick<LegacyViewSnapshot, "charts" | "layout">): string | undefined {
    return [...snapshot.charts].sort((a, b) => {
        const aPlace = snapshot.layout[a.id];
        const bPlace = snapshot.layout[b.id];
        return (aPlace?.y ?? 0) - (bPlace?.y ?? 0) || (aPlace?.x ?? 0) - (bPlace?.x ?? 0);
    })[0]?.id;
}

function initialSelection(snapshot: Pick<LegacyViewSnapshot, "charts" | "layout">): string[] {
    const chartId = firstChartId(snapshot);
    return chartId ? [chartId] : [];
}

export class WorkspaceSession {
    private listeners = new Set<() => void>();
    private state: WorkspaceSnapshot;
    /** where removed charts were, so one that is replaced under the same id (a legacy conversion) goes back */
    private vacated = new Map<string, Rect>();

    constructor(snapshot: LegacyViewSnapshot) {
        this.state = {
            generation: 0,
            status: "ready",
            ...snapshot,
            selectedChartIds: initialSelection(snapshot),
            lockedChartIds: new Set(),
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
            selectedChartIds: initialSelection(snapshot),
            lockedChartIds: new Set(),
            dirty: false,
        };
        this.vacated.clear();
        this.emit();
    }

    /** Places a new chart in the first free spot, the size of the chart it copies if it is a copy. */
    addChart(chart: LegacyChartSummary, copyOf?: string) {
        // charts arriving while a view loads are in the snapshot that ends the load
        if (this.state.status !== "ready" || this.state.layout[chart.id]) return;
        const { layout, lockedChartIds } = this.state;
        const size = (copyOf && layout[copyOf]) || DEFAULT_SIZE;
        const old = this.vacated.get(chart.id);
        const items = compact(toItems(layout), COLS, lockedChartIds);
        const place = old ?? { ...findSpot(items, size.w, size.h, COLS), w: size.w, h: size.h };
        const pushed = compact([...items, { i: chart.id, ...place }], COLS, new Set([...lockedChartIds, chart.id]));
        this.state = {
            ...this.state,
            charts: [...this.state.charts, chart],
            layout: toLayout(compact(pushed, COLS, lockedChartIds)),
            selectedChartIds: [chart.id],
            maximisedChartId: undefined,
            dirty: true,
        };
        this.vacated.delete(chart.id);
        this.emit();
    }

    updateChart(chart: LegacyChartSummary) {
        if (!this.state.charts.some(({ id }) => id === chart.id)) return;
        this.state = { ...this.state, charts: this.state.charts.map((old) => (old.id === chart.id ? chart : old)) };
        this.emit();
    }

    removeChart(chartId: string) {
        const { [chartId]: place, ...rest } = this.state.layout;
        if (this.state.status !== "ready" || !place) return;
        this.vacated.set(chartId, place);
        const charts = this.state.charts.filter(({ id }) => id !== chartId);
        const lockedChartIds = new Set([...this.state.lockedChartIds].filter((id) => id !== chartId));
        const layout = toLayout(compact(toItems(rest), COLS, lockedChartIds));
        const selected = this.state.selectedChartIds.filter((id) => id !== chartId);
        this.state = {
            ...this.state,
            charts,
            layout,
            lockedChartIds,
            selectedChartIds: selected.length ? selected : initialSelection({ charts, layout }),
            maximisedChartId: this.state.maximisedChartId === chartId ? undefined : this.state.maximisedChartId,
            dirty: true,
        };
        this.emit();
    }

    toggleLock(chartId: string) {
        const lockedChartIds = new Set(this.state.lockedChartIds);
        if (!lockedChartIds.delete(chartId)) lockedChartIds.add(chartId);
        // unlocking lets the chart rise into any gap the lock was holding open
        const layout = toLayout(compact(toItems(this.state.layout), COLS, lockedChartIds));
        this.state = { ...this.state, lockedChartIds, layout, dirty: true };
        this.emit();
    }

    /** Shows one chart over the whole canvas, or (undefined, or the chart already shown) goes back to the grid. */
    toggleMaximised(chartId?: string) {
        const maximisedChartId = this.state.maximisedChartId === chartId ? undefined : chartId;
        this.state = {
            ...this.state,
            maximisedChartId,
            selectedChartIds: maximisedChartId ? [maximisedChartId] : this.state.selectedChartIds,
        };
        this.emit();
    }

    updateDataSources(dataSources: readonly LegacyDataSourceSummary[]) {
        this.state = { ...this.state, dataSources };
        this.emit();
    }

    selectChart(chartId: string) {
        if (this.state.selectedChartIds[0] === chartId && this.state.selectedChartIds.length === 1) return;
        this.state = { ...this.state, selectedChartIds: [chartId] };
        this.emit();
    }

    setLayout(layout: Layout12) {
        this.state = { ...this.state, layout, dirty: true };
        this.emit();
    }

    /** The view in the candidate saved shape (ADR 0026), plus which charts are locked. Highlights are left out. */
    copyableState(exported: ReturnType<LegacyChartAdapter["exportView"]>) {
        const { viewId, layout, lockedChartIds } = this.state;
        return { version: 2, viewId, ...exported, layout, locked: [...lockedChartIds] };
    }

    private emit() {
        for (const listener of this.listeners) listener();
    }
}
