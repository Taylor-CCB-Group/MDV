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
    /** charts taken off the grid but still in the view, and the place each goes back to */
    hiddenCharts: ReadonlyMap<string, Rect>;
    maximisedChartId?: string;
    dirty: boolean;
};

/** The charts on the grid, from top left to bottom right. */
export function inReadingOrder(charts: readonly LegacyChartSummary[], layout: Layout12): LegacyChartSummary[] {
    return charts
        .filter(({ id }) => layout[id])
        .sort((a, b) => layout[a.id].y - layout[b.id].y || layout[a.id].x - layout[b.id].x);
}

function initialSelection({ charts, layout }: Pick<LegacyViewSnapshot, "charts" | "layout">): string[] {
    const chartId = inReadingOrder(charts, layout)[0]?.id;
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
            hiddenCharts: new Map(),
            maximisedChartId: undefined,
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
            hiddenCharts: new Map(),
            maximisedChartId: undefined,
            dirty: false,
        };
        this.vacated.clear();
        this.emit();
    }

    /** Places a new chart in the first free spot, the size of the chart it copies if it is a copy. */
    addChart(chart: LegacyChartSummary, copyOf?: string) {
        // charts arriving while a view loads are in the snapshot that ends the load
        if (this.state.status !== "ready" || this.state.charts.some(({ id }) => id === chart.id)) return;
        const { layout, lockedChartIds } = this.state;
        const size = (copyOf && layout[copyOf]) || DEFAULT_SIZE;
        const old = this.vacated.get(chart.id);
        const items = compact(toItems(layout), COLS, lockedChartIds);
        const place = old ?? { ...findSpot(items, size.w, size.h, COLS), w: size.w, h: size.h };
        this.state = {
            ...this.state,
            charts: [...this.state.charts, chart],
            layout: this.layoutWith(chart.id, place),
            selectedChartIds: [chart.id],
            maximisedChartId: undefined,
            dirty: true,
        };
        this.vacated.delete(chart.id);
        this.emit();
    }

    /** Takes a chart off the grid, or puts it back where it was. A hidden chart still filters. */
    toggleHidden(chartId: string) {
        const { layout, charts, lockedChartIds } = this.state;
        const hiddenCharts = new Map(this.state.hiddenCharts);
        const hiddenPlace = hiddenCharts.get(chartId);
        if (hiddenPlace) {
            hiddenCharts.delete(chartId);
            this.state = {
                ...this.state,
                hiddenCharts,
                layout: this.layoutWith(chartId, hiddenPlace),
                selectedChartIds: [chartId],
                maximisedChartId: undefined,
                dirty: true,
            };
        } else {
            const { [chartId]: place, ...rest } = layout;
            if (!place) return;
            hiddenCharts.set(chartId, place);
            // it may no longer fit its place when it comes back, so it cannot stay locked to it
            const locks = new Set([...lockedChartIds].filter((id) => id !== chartId));
            this.state = {
                ...this.state,
                hiddenCharts,
                lockedChartIds: locks,
                ...this.without(chartId, charts, rest, locks),
            };
        }
        this.emit();
    }

    updateChart(chart: LegacyChartSummary) {
        if (!this.state.charts.some(({ id }) => id === chart.id)) return;
        this.state = { ...this.state, charts: this.state.charts.map((old) => (old.id === chart.id ? chart : old)) };
        this.emit();
    }

    removeChart(chartId: string) {
        const { [chartId]: gridPlace, ...rest } = this.state.layout;
        const place = gridPlace ?? this.state.hiddenCharts.get(chartId);
        if (this.state.status !== "ready" || !place) return;
        this.vacated.set(chartId, place);
        const hiddenCharts = new Map(this.state.hiddenCharts);
        hiddenCharts.delete(chartId);
        const charts = this.state.charts.filter(({ id }) => id !== chartId);
        const lockedChartIds = new Set([...this.state.lockedChartIds].filter((id) => id !== chartId));
        this.state = {
            ...this.state,
            charts,
            lockedChartIds,
            hiddenCharts,
            ...this.without(chartId, charts, rest, lockedChartIds),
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

    /** The view in the candidate saved shape (ADR 0026), plus which charts are locked or hidden. Highlights are left out. */
    copyableState(exported: ReturnType<LegacyChartAdapter["exportView"]>) {
        const { viewId, layout, lockedChartIds, hiddenCharts } = this.state;
        return {
            version: 2,
            viewId,
            ...exported,
            layout,
            locked: [...lockedChartIds],
            hidden: Object.fromEntries(hiddenCharts),
        };
    }

    /** The layout with one more chart, which pushes others out of its way unless they are locked. */
    private layoutWith(chartId: string, place: Rect): Layout12 {
        const { layout, lockedChartIds } = this.state;
        const items = compact(toItems(layout), COLS, lockedChartIds);
        const pushed = compact([...items, { i: chartId, ...place }], COLS, new Set([...lockedChartIds, chartId]));
        return toLayout(compact(pushed, COLS, lockedChartIds));
    }

    /** What changes when a chart leaves the grid: `rest` closes up, and the selection moves on. */
    private without(
        chartId: string,
        charts: readonly LegacyChartSummary[],
        rest: Layout12,
        lockedChartIds: ReadonlySet<string>,
    ) {
        const layout = toLayout(compact(toItems(rest), COLS, lockedChartIds));
        const selected = this.state.selectedChartIds.filter((id) => id !== chartId);
        return {
            layout,
            selectedChartIds: selected.length ? selected : initialSelection({ charts, layout }),
            maximisedChartId: this.state.maximisedChartId === chartId ? undefined : this.state.maximisedChartId,
            dirty: true,
        };
    }

    private emit() {
        for (const listener of this.listeners) listener();
    }
}
