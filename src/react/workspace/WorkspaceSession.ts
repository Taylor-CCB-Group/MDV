/** PROTOTYPE — the workspace's state for the view shown. The runtime saves it (`savedLayout`). */
import type { WorkspaceLayout } from "@/charts/schemas/WorkspaceViewSchema";
import type { CardBuild, ChartSummary } from "@/react/chartCard/types";
import type { DataSourceSummary } from "@/react/inspector/types";
import {
    COLS,
    compact,
    findSpot,
    inReadingOrder,
    type Layout12,
    type Rect,
    sameLayout,
    toItems,
    toLayout,
} from "@/react/layout/engine";
import { isTileSplit, type Pane, type Tile, type Tiling, tileIds, withoutTile, withTile } from "@/react/layout/tiling";
import type { ExportedView, ViewSnapshot } from "./types";

const DEFAULT_SIZE = { w: 4, h: 7 };

/** How a view's charts are laid out: on the 12-column grid, or tiled to fill the canvas. */
export type LayoutMode = "grid" | "tiling";

export type WorkspaceSnapshot = {
    generation: number;
    /** `failed`: a view did not load. `viewId` is that view, and the view it replaced is gone. */
    status: "loading" | "ready" | "failed";
    viewId: string;
    availableViews: readonly string[];
    dataSources: readonly DataSourceSummary[];
    charts: readonly ChartSummary[];
    layout: Layout12;
    /** the view's charts where its old panes had them, from which its first tiling is made */
    panes: readonly Pane[];
    mode: LayoutMode;
    /**
     * The view's tiling, kept while the grid is shown so that switching back loses nothing.
     * Undefined until the view is first tiled, which is done from its old panes.
     */
    tiling?: Tiling;
    selectedChartIds: readonly string[];
    /** charts that keep their place; others flow around them */
    lockedChartIds: ReadonlySet<string>;
    /** charts taken off the grid but still in the view, and the place each goes back to */
    hiddenCharts: ReadonlyMap<string, Rect>;
    /** charts not shown yet, as they are being built, or that could not be */
    rebuilding: ReadonlyMap<string, CardBuild>;
    dirty: boolean;
};

/** How a view opens: as it was saved, or, converted from panes, on the grid with nothing hidden or locked. */
function opened({ arrangement }: Pick<ViewSnapshot, "arrangement">) {
    return {
        mode: arrangement?.mode ?? "grid",
        tiling: arrangement?.tiling,
        lockedChartIds: new Set(arrangement?.locked ?? []),
        hiddenCharts: new Map(Object.entries(arrangement?.hidden ?? {})),
    };
}

/**
 * The chart selected as a view opens: the first in reading order, but not one in a tab behind
 * another, as selecting a chart brings its tab to the front, which would change the saved tiling.
 */
function initialSelection({ charts, layout }: Pick<ViewSnapshot, "charts" | "layout">, tiling?: Tiling): string[] {
    const behind = tiling ? tabsBehind(tiling.root) : new Set<string>();
    const chartId = inReadingOrder(charts, layout).find(({ id }) => !behind.has(id))?.id;
    return chartId ? [chartId] : [];
}

/** Charts in a stack of tabs other than the one in front. */
function tabsBehind(tile: Tile): Set<string> {
    if (typeof tile === "string") return new Set();
    if (isTileSplit(tile)) return new Set(tile.children.flatMap((child) => [...tabsBehind(child)]));
    return new Set(tile.tabs.filter((id) => id !== tile.active));
}

export class WorkspaceSession {
    private listeners = new Set<() => void>();
    private state: WorkspaceSnapshot;
    /** where removed charts were, so one that is replaced under the same id (a legacy conversion) goes back */
    private vacated = new Map<string, Rect>();
    /** the tiling before a chart was removed, for the same reason */
    private vacatedTilings = new Map<string, Tiling>();
    /** counts the edits to what is saved, so a save knows whether the view changed while it was on its way */
    private edits = 0;
    private lastEmitted: WorkspaceSnapshot;
    /** the edit each layout `savedLayout` gave was read at */
    private readonly readAt = new WeakMap<WorkspaceLayout, number>();

    constructor(snapshot: ViewSnapshot) {
        this.state = {
            generation: 0,
            ...snapshot,
            status: snapshot.loading ? "loading" : snapshot.viewFailed ? "failed" : "ready",
            ...opened(snapshot),
            selectedChartIds: initialSelection(snapshot, snapshot.arrangement?.tiling),
            rebuilding: unbuilt(snapshot),
            dirty: false,
        };
        this.lastEmitted = this.state;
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

    /** The view being loaded did not load. Its predecessor's charts are already gone, so none are shown. */
    failViewChange(viewId: string) {
        if (this.state.status !== "loading") return;
        this.state = {
            ...this.state,
            generation: this.state.generation + 1,
            status: "failed",
            viewId,
            charts: [],
            layout: {},
            panes: [],
            tiling: undefined,
            selectedChartIds: [],
            lockedChartIds: new Set(),
            hiddenCharts: new Map(),
            rebuilding: new Map(),
            dirty: false,
        };
        this.clearVacated();
        this.emit();
    }

    replaceView(snapshot: ViewSnapshot) {
        this.state = {
            generation: this.state.generation + 1,
            status: "ready",
            ...snapshot,
            ...opened(snapshot),
            selectedChartIds: initialSelection(snapshot, snapshot.arrangement?.tiling),
            rebuilding: unbuilt(snapshot),
            dirty: false,
        };
        this.clearVacated();
        this.emit();
    }

    /** A chart of the view was built, and its card shows it; or, without `chart`, it could not be. */
    chartBuilt(chartId: string, chart?: ChartSummary) {
        const state = this.state.rebuilding.get(chartId);
        if (this.state.status !== "ready" || (state !== "building" && state !== "build-failed")) return;
        const rebuilding = new Map(this.state.rebuilding);
        if (chart) rebuilding.delete(chartId);
        else rebuilding.set(chartId, "build-failed");
        const charts = chart ? this.state.charts.map((old) => (old.id === chartId ? chart : old)) : this.state.charts;
        this.state = { ...this.state, charts, rebuilding };
        this.emit();
    }

    /**
     * Cards still shown building whose charts the runtime has built, or failed to, since: the
     * workspace may have started after a chart was built, and missed its "chart-built". Nothing
     * else changes, so the grid is not laid out again.
     */
    reconcileBuilds({ building = [], failed = [], charts }: Pick<ViewSnapshot, "building" | "failed" | "charts">) {
        if (this.state.status !== "ready") return;
        const stillBuilding = new Set(building);
        const couldNot = new Set(failed);
        const rebuilding = new Map(this.state.rebuilding);
        let shown = this.state.charts;
        let changed = false;
        for (const [chartId, state] of this.state.rebuilding) {
            if (state !== "building" || stillBuilding.has(chartId)) continue;
            if (couldNot.has(chartId)) {
                rebuilding.set(chartId, "build-failed");
                changed = true;
                continue;
            }
            const chart = charts.find(({ id }) => id === chartId);
            if (!chart) continue;
            rebuilding.delete(chartId);
            shown = shown.map((old) => (old.id === chartId ? chart : old));
            changed = true;
        }
        if (!changed) return;
        this.state = { ...this.state, charts: shown, rebuilding };
        this.emit();
    }

    /**
     * The project's views, and the shown view's name, after a rename, reorder or delete. Nothing
     * else changes: no view has loaded. While one loads or after it failed, its name stays.
     */
    updateViews(viewId: string, availableViews: readonly string[]) {
        const renamed = this.state.status === "ready" ? viewId : this.state.viewId;
        this.state = { ...this.state, viewId: renamed, availableViews };
        this.emit();
    }

    /** Places a new chart in the first free spot, the size of the chart it copies if it is a copy. */
    addChart(chart: ChartSummary, copyOf?: string) {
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
            tiling: this.tilingWith(chart.id, copyOf ?? this.state.selectedChartIds[0]),
            selectedChartIds: [chart.id],
            dirty: true,
        };
        this.vacated.delete(chart.id);
        this.vacatedTilings.delete(chart.id);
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
                // its tile is gone, so it comes back along the right edge
                tiling: withTile(this.state.tiling, chartId),
                selectedChartIds: [chartId],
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
                tiling: this.tilingWithout(chartId),
                ...this.without(chartId, charts, rest, locks),
            };
        }
        this.emit();
    }

    updateChart(chart: ChartSummary) {
        if (!this.state.charts.some(({ id }) => id === chart.id)) return;
        this.state = { ...this.state, charts: this.state.charts.map((old) => (old.id === chart.id ? chart : old)) };
        this.emit();
    }

    removeChart(chartId: string) {
        const { [chartId]: gridPlace, ...rest } = this.state.layout;
        const place = gridPlace ?? this.state.hiddenCharts.get(chartId);
        if (this.state.status !== "ready" || !place) return;
        this.vacated.set(chartId, place);
        // only a chart with a tile can have its tile back; a hidden one has none
        const { tiling } = this.state;
        if (tiling && tileIds(tiling.root).includes(chartId)) this.vacatedTilings.set(chartId, tiling);
        const hiddenCharts = new Map(this.state.hiddenCharts);
        hiddenCharts.delete(chartId);
        const rebuilding = new Map(this.state.rebuilding);
        rebuilding.delete(chartId);
        const charts = this.state.charts.filter(({ id }) => id !== chartId);
        const lockedChartIds = new Set([...this.state.lockedChartIds].filter((id) => id !== chartId));
        this.state = {
            ...this.state,
            charts,
            lockedChartIds,
            hiddenCharts,
            rebuilding,
            tiling: this.tilingWithout(chartId),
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

    /** A data source's store was replaced: its charts show that they are being rebuilt. */
    beginRebuild(dataSource: string) {
        if (this.state.status !== "ready") return;
        const rebuilding = new Map(this.state.rebuilding);
        for (const { id } of this.state.charts) {
            // one still being built as the view opens is built on the new store; one that could not
            // be built has no chart to rebuild
            const state = rebuilding.get(id);
            if (this.chartOn(id, dataSource) && state !== "building" && state !== "build-failed") {
                rebuilding.set(id, "rebuilding");
            }
        }
        this.state = { ...this.state, rebuilding };
        this.emit();
    }

    /** A data source's charts were rebuilt: those in `chartIds` are back; any other on it failed. */
    endRebuild(dataSource: string, chartIds: readonly string[]) {
        if (this.state.status !== "ready") return;
        const back = new Set(chartIds);
        const rebuilding = new Map(this.state.rebuilding);
        for (const { id } of this.state.charts) {
            const state = rebuilding.get(id);
            if (!this.chartOn(id, dataSource) || state === "building") continue;
            if (back.has(id)) rebuilding.delete(id);
            // one that could not be built the first time says so again
            else rebuilding.set(id, state === "build-failed" ? "build-failed" : "failed");
        }
        this.state = { ...this.state, rebuilding };
        this.emit();
    }

    private chartOn(chartId: string, dataSource: string): boolean {
        return this.state.charts.some(({ id, dataSource: name }) => id === chartId && name === dataSource);
    }

    updateDataSources(dataSources: readonly DataSourceSummary[]) {
        this.state = { ...this.state, dataSources };
        this.emit();
    }

    selectChart(chartId: string) {
        if (this.state.selectedChartIds[0] === chartId && this.state.selectedChartIds.length === 1) return;
        this.state = { ...this.state, selectedChartIds: [chartId] };
        this.emit();
    }

    /** The grid as it now is; one the same as before (the grid reports its layout as it renders) is not a change. */
    setLayout(layout: Layout12) {
        const dirty = this.state.dirty || !sameLayout(layout, this.state.layout);
        this.state = { ...this.state, layout, dirty };
        this.emit();
    }

    setMode(mode: LayoutMode) {
        if (this.state.mode === mode) return;
        this.state = { ...this.state, mode, dirty: true };
        this.emit();
    }

    /**
     * The tiling as it now is; `undefined` makes the view be tiled afresh from its old panes. One the
     * same as before (the tiles report their tiling as they lay out) is not a change.
     */
    setTiling(tiling: Tiling | undefined) {
        if (this.state.tiling === tiling) return;
        const dirty = this.state.dirty || JSON.stringify(tiling) !== JSON.stringify(this.state.tiling);
        this.state = { ...this.state, tiling, dirty };
        this.emit();
    }

    /** The view's layout as it is saved (ADR 0028), noted as read at the current edit. */
    savedLayout(): WorkspaceLayout {
        const { layout, mode, tiling, lockedChartIds, hiddenCharts } = this.state;
        const saved = {
            mode,
            grid: { ...layout },
            tiling: tiling ?? null,
            hidden: Object.fromEntries(hiddenCharts),
            locked: [...lockedChartIds],
        };
        this.readAt.set(saved, this.edits);
        return saved;
    }

    /**
     * The view was saved with `layout`, as `savedLayout` gave it. It is unsaved again only if it has
     * not been changed since it was read: an edit made while the save was on its way was not saved.
     */
    markSaved(layout: WorkspaceLayout) {
        if (!this.state.dirty || this.readAt.get(layout) !== this.edits) return;
        this.state = { ...this.state, dirty: false };
        this.emit();
    }

    /** The view in the candidate saved shape (ADR 0026), plus which charts are locked or hidden. Highlights are left out. */
    copyableState(exported: ExportedView) {
        const { viewId, layout, mode, tiling, lockedChartIds, hiddenCharts } = this.state;
        return {
            version: 2,
            viewId,
            ...exported,
            mode,
            layout,
            tiling: tiling?.root,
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

    /** The tiling with a new chart beside `beside`, or as it was if the chart is back under the same id. */
    private tilingWith(chartId: string, beside?: string): Tiling | undefined {
        const { tiling } = this.state;
        const before = this.vacatedTilings.get(chartId);
        // only if nothing else has changed since it went
        const after = before && withoutTile(before, chartId);
        if (before && after && tiling && JSON.stringify(after) === JSON.stringify(tiling)) return before;
        return withTile(tiling, chartId, beside);
    }

    /** The tiling without a chart. With no charts left the view is tiled afresh when it next has some. */
    private tilingWithout(chartId: string): Tiling | undefined {
        const { tiling } = this.state;
        return tiling && withoutTile(tiling, chartId);
    }

    private clearVacated() {
        this.vacated.clear();
        this.vacatedTilings.clear();
    }

    /** What changes when a chart leaves the grid: `rest` closes up, and the selection moves on. */
    private without(
        chartId: string,
        charts: readonly ChartSummary[],
        rest: Layout12,
        lockedChartIds: ReadonlySet<string>,
    ) {
        const layout = toLayout(compact(toItems(rest), COLS, lockedChartIds));
        const selected = this.state.selectedChartIds.filter((id) => id !== chartId);
        return {
            layout,
            selectedChartIds: selected.length ? selected : initialSelection({ charts, layout }),
            dirty: true,
        };
    }

    private emit() {
        // an edit is any change to what is saved; a change of selection or of the charts' summaries is none
        const before = this.lastEmitted;
        const now = this.state;
        // by value: the grid and the tiles report what they show as they render
        if (
            before.mode !== now.mode ||
            before.lockedChartIds !== now.lockedChartIds ||
            before.hiddenCharts !== now.hiddenCharts ||
            (before.layout !== now.layout && !sameLayout(before.layout, now.layout)) ||
            (before.tiling !== now.tiling && JSON.stringify(before.tiling) !== JSON.stringify(now.tiling))
        ) {
            this.edits++;
        }
        this.lastEmitted = now;
        for (const listener of this.listeners) listener();
    }
}

/** The cards of a view as it opens whose charts are still being built, or could not be. */
function unbuilt({ building = [], failed = [] }: Pick<ViewSnapshot, "building" | "failed">): Map<string, CardBuild> {
    return new Map<string, CardBuild>([
        ...building.map((id): [string, CardBuild] => [id, "building"]),
        ...failed.map((id): [string, CardBuild] => [id, "build-failed"]),
    ]);
}
