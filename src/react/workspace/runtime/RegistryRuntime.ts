/**
 * PROTOTYPE — the workspace runtime that opens views itself and builds their charts, through
 * `ChartRegistry`, straight into the workspace's cards. Behind the "Workspace runtime" developer
 * setting; see "Replacing `ChartManager`, concern by concern" in docs/design/workspace/RUNTIME-PLAN.md.
 *
 * Opening a view is this runtime's: it reads the saved view (`parsePaneView`), computes the derived
 * tables it uses, restores its highlights and builds its charts. The old runtime opens no view and
 * builds no panes. What this runtime still asks of it (column loading, resetting links, the view
 * list the rest of the app reads, dialogs) comes through `RegistryRuntimeHost`, so this folder never
 * names it.
 */
import { comparer, observe, reaction, runInAction } from "mobx";
import { createElement, type ReactNode } from "react";
import type { ChartPanel } from "@/charts/BaseChart";
import type { AnyChart, ChartHost } from "@/charts/chartHost";
import type { DataSourceEntry, ProjectData } from "@/charts/projectData";
import type { WorkspaceLayout } from "@/charts/schemas/WorkspaceViewSchema";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import { forkChartCopyLayers } from "@/computed/forkNodes";
import type DataStore from "@/datastore/DataStore";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import { type UnavailableDataSource, unavailableMessage } from "@/datastore/dataSourceSchemaVersion";
import type { ChartAction, ChartSummary, HostedChart } from "@/react/chartCard/types";
import SettingsDialogComponent from "@/react/components/SettingsDialogComponent";
import type { ChartPanelView, DataSourceSummary } from "@/react/inspector/types";
import type { Rect } from "@/react/layout/engine";
import { type Tiling, tileIds, withTile } from "@/react/layout/tiling";
import { getRandomString } from "@/utilities/Utilities";
import { convertPaneView, type PlacedChart, panesOf } from "../legacy/convertPaneView";
import type { ExportedView, RuntimeEvent, ViewSnapshot, WorkspaceRuntime } from "../types";
import { chartColumnLinkSource, setUpChartColumnLink } from "./chartColumnLinks";
import { ChartRegistry } from "./chartRegistry";
import { chartActions, chartSummary, watchChartUi } from "./chartUi";
import { ColumnProgress } from "./columnProgress";
import {
    emptyPaneView,
    type PaneView,
    parsePaneView,
    type SavedChartConfig,
    savedChartConfigSchema,
    savedPlacement,
    savedSize,
    savedTitle,
} from "./paneView";
import type { WorkspaceViewStore } from "./viewStore";
import {
    type ChartToSave,
    EMPTY_LAYOUT,
    gridAsPanes,
    readWorkspaceView,
    savedLayoutFor,
    toWorkspaceView,
} from "./workspaceView";

type Notice = "info" | "warning" | "danger";

/** A view's charts that have yet to apply their saved filters: see `RegistryRuntimeHost.trackViewFilters`. */
export type ViewFilterTracker = {
    /** A chart of the view has applied its saved filters, or failed to build. */
    settle(dataSource: string, config: object): void;
};

/** What `RegistryRuntime` still asks the old runtime for. */
export interface RegistryRuntimeHost {
    readonly data: ProjectData;
    readonly computed: ProjectComputed;
    /** Datasources and column loading for the registry's charts, until those concerns move. */
    readonly base: Pick<ChartHost, "dataSources" | "columns">;
    readonly editable: boolean;
    /** Datasources the project has that this MDV cannot read (written by a newer one). */
    readonly unavailable: readonly UnavailableDataSource[];
    /** The project's views. The list and the view shown are kept where the rest of the app reads them. */
    readonly views: {
        /** The view to open first: the one asked for, else the project's first. Undefined if it has none. */
        readonly initial: string | undefined;
        /** Whether the project opens with the view gallery shown. */
        readonly galleryOnOpen: boolean;
        /** The view shown, or undefined before the first: no view is open yet. */
        current(): string | undefined;
        all(): readonly string[];
        /** Records the view shown, for the rest of the app (the gallery, the address bar). */
        setCurrent(viewId: string): void;
        setAll(viewIds: readonly string[]): void;
        /** The view as the server saved it in `views.json`, unchecked. */
        load(viewId: string): Promise<unknown>;
        /** Workspace copies of views, in `views_v2.json`, which the workspace opens in place of their pane views. */
        readonly store: WorkspaceViewStore;
        /** Calls `listener` when the views or the current one's name change; returns how to stop. */
        watch(listener: (viewId: string | undefined, all: readonly string[]) => void): () => void;
    };
    /**
     * Before a view's charts are built: links that expose another datasource's rows (rows as
     * columns) drop the rows they had for the previous view, until the new one's highlights are known.
     */
    resetLinkedRows(): void;
    /**
     * Before a view's charts are built: links to a datasource (rows as columns) are not resolved until
     * the view's charts on it have applied the filters saved with them, as when the old runtime opens
     * a view (`viewFilterReadiness.ts`). `charts` are the configs of the charts to be built, by
     * datasource; each is settled, by identity, once built or failed. Stops the previous view's.
     */
    trackViewFilters(charts: Record<string, readonly object[]>): ViewFilterTracker;
    /** Converts a loading chart's config, as the old runtime does when a view opens. */
    prepareChart(dataSource: string, config: SavedChartConfig): void;
    notify(message: string, type: Notice): void;
    getTheme(): "dark" | "light";
    setTheme(theme: "dark" | "light"): void;
    /** Calls `listener` after the theme follows the system's to a new one. */
    watchTheme(listener: () => void): void;
    openGallery(): void;
    openAddChart(dataStore: DataStore, add: (dataSource: string, config: Record<string, unknown>) => void): void;
    /** Asks for a name not in `taken`, then calls `save` with it. */
    openSaveAs(taken: readonly string[], save: (viewId: string) => Promise<void>): void;
    /** Asks whether to delete `viewId`, the view shown, then calls `remove`. */
    confirmDelete(viewId: string, remove: () => Promise<void>): void;
    openAddView(
        dataSources: readonly { name: string; label: string }[],
        /** the datasources of the view shown, which a new view starts with */
        current: readonly string[],
        create: (viewId: string, checked: Record<string, boolean>, clone: boolean) => Promise<void>,
    ): void;
}

const UPLOAD_OFF = "Upload isn't available in the workspace runtime yet (Settings › Workspace runtime)";
const NO_HIGHLIGHTS = "Highlighted rows are not saved yet";
/** Said as a view without a workspace copy opens, to a user who can save it. */
/** Said when a copy of a view that could not be opened is asked for: there is nothing of it to copy. */
export const FAILED_COPY = "The view could not be opened, so it cannot be copied";

export const CONVERTED_NOTICE = "Opened from the old layout. Save to keep it in the new format.";
const STYLE_FILL = { position: "absolute", left: "0", top: "0", width: "100%", height: "100%" } as const;
let nextListenerId = 0;

/** The workspace's name for the view shown when none is: before the first, or in a project with none. */
const NO_VIEW = "";

/** A chart of the view still being built, or that could not be: its datasource, and its config as saved. */
type Unbuilt = { readonly dataSource: string; readonly config: SavedChartConfig };
/** A view as read (none if it could not be), the layout it was saved with if it has a workspace copy, and what to tell the user. */
type Loaded = {
    view: PaneView | undefined;
    saved: WorkspaceLayout | undefined;
    /** the thumbnail its workspace copy was saved with */
    image?: string;
    notes: [string, Notice][];
};

/** How long a thumbnail is waited for before a save goes ahead without a new one. */
export const IMAGE_TIMEOUT_MS = 5000;

/** A thumbnail being taken for a save, and the view whose saved one is kept if none is taken. */
type Thumbnail = { readonly taken: Promise<string | undefined>; readonly orOf: string };

export class RegistryRuntime implements WorkspaceRuntime {
    private readonly registry: ChartRegistry;
    private readonly columnProgress: ColumnProgress;
    private readonly listeners = new Set<(event: RuntimeEvent) => void>();
    /** Where charts are while no card shows them: in the page, so they can measure themselves, but out of sight. */
    private readonly stash: HTMLDivElement;
    private readonly toolHosts = new Map<string, HTMLElement>();
    private readonly listenerId = `workspace-registry-${nextListenerId++}`;
    /** stores this runtime hears filter changes from; a replaced one is let go of */
    private readonly heard = new WeakSet<DataStore>();
    /** derived datasources computed for charts added here, which the view itself does not hold */
    private readonly holds = new Map<string, () => void>();
    private readonly watched = new WeakSet<DataSourceEntry>();
    private viewId: string | undefined;
    private view: PaneView = emptyPaneView([]);
    /** the view being opened now; one that finishes after another has started is dropped */
    private opening: object | undefined;
    /** the view whose charts are being built, which a view opened after it replaces */
    private building: object | undefined;
    /** the view's charts still being built, shown building in their cards meanwhile */
    private readonly pending = new Map<string, Unbuilt>();
    /** whether a first view has loaded or failed (or there was none): until then, the runtime is loading */
    private started = false;
    /** the layout the view shown was saved with; undefined for a view converted from panes, or none */
    private saved: WorkspaceLayout | undefined;
    /** the views the user has been told were converted from the old layout, once each while the page is open */
    private readonly toldConverted = new Set<string>();
    /**
     * the thumbnail each view's workspace copy has, by name, as the saves made here leave it: a save
     * that cannot take a new one keeps it. Read in the save's turn, so it is what the saves asked
     * for before left, not what they found
     */
    private readonly savedImages = new Map<string, string>();
    /**
     * how often each view's entry in `savedImages` has been changed by a save, rename or delete
     * here: a copy of the view read meanwhile may be older
     */
    private readonly imageChanges = new Map<string, number>();
    /** where a thumbnail of the workspace is taken from when the view is saved */
    private imageSource: (() => Promise<string | undefined>) | undefined;
    /** where the workspace's layout is read from when the view is saved */
    private layoutSource: (() => WorkspaceLayout) | undefined;
    /** counts the views cleared: a chart added, copied, retried or rebuilt for an earlier one is dropped */
    private generation = 0;
    /** whether the view's chart-to-chart links are set up: once its charts are built, as the old runtime does */
    private linksSetUp = false;
    /** whether the view last opened could not be read: opening it again then tries again */
    private viewFailed = false;
    /** each derived datasource's rebuild, which a later one waits for */
    private readonly rebuilds = new Map<string, Promise<void>>();
    /**
     * Charts being built again (a datasource's rebuild, or a retry), with the configs they had:
     * they are in neither the registry nor `pending` meanwhile, and a save then still keeps them.
     */
    private readonly rebuilding = new Map<string, Unbuilt>();
    /** the saves, renames and deletes asked for, which reach the server one at a time, in turn */
    private changes: Promise<unknown> = Promise.resolve();
    /** each rename made, in order: a save asked for before one lands under the view's new name */
    private readonly renames: { readonly from: string; readonly to: string }[] = [];
    /** views being deleted, until another is shown: a save asked for meanwhile would bring one back */
    private readonly deleting = new Set<string>();

    constructor(private readonly host: RegistryRuntimeHost) {
        this.columnProgress = new ColumnProgress(
            host.base.columns,
            (name) => host.data.get(name)?.dataStore.columnsWithData,
            (progress) => this.emit({ type: "columns-progress", progress }),
        );
        this.registry = new ChartRegistry(host.computed, {
            dataSources: host.base.dataSources,
            columns: this.columnProgress.columns,
        });
        this.viewId = host.views.current();
        this.stash = document.createElement("div");
        this.stash.className = "workspace-chart-stash";
        this.stash.setAttribute("aria-hidden", "true");
        Object.assign(this.stash.style, {
            position: "fixed",
            left: "-10000px",
            top: "0",
            width: "800px",
            height: "600px",
            visibility: "hidden",
            pointerEvents: "none",
        });
        document.body.appendChild(this.stash);

        reaction(
            () => host.data.dataSources,
            (dataSources, previous) => {
                for (const ds of dataSources) this.watchDataSource(ds);
                if (previous) this.emit({ type: "data-changed" });
            },
            { fireImmediately: true },
        );
        reaction(
            () => host.data.uncomputed.map(({ name, columnCount, perSample }) => [name, columnCount, perSample]),
            () => this.emit({ type: "data-changed" }),
            { equals: comparer.structural },
        );
        // the system's theme, which the old runtime follows
        host.watchTheme(() => this.themeChanged());
        host.views.watch((viewId, availableViews) =>
            this.emit({ type: "views-changed", viewId: viewId ?? NO_VIEW, availableViews }),
        );
        // a chart built again (retried, or rebuilt on a new store) is the source of its links again
        observe(this.registry.charts, (change) => {
            if (change.type === "add" && this.linksSetUp) this.setUpLinks(change.name);
        });
    }

    /**
     * Opens the project's first view. Resolves once it has loaded or failed; the workspace can be
     * shown before then, as the view loading.
     */
    async start(): Promise<void> {
        const { initial, galleryOnOpen } = this.host.views;
        if (initial === undefined) {
            // a project without views shows its datasources, with no charts, and offers to make one
            this.view = emptyPaneView(this.host.data.dataSources.map(({ name }) => name));
            this.started = true;
            this.emit({ type: "view-ready" });
            if (this.host.editable && this.host.data.dataSources.length) this.addView();
            return;
        }
        await this.openView(initial);
        if (galleryOnOpen) this.host.openGallery();
    }

    /** Whether a view is being read, or the first not yet: its charts have no cards yet. */
    get loading(): boolean {
        return !this.started || this.opening !== undefined;
    }

    /**
     * Opens a view in place of the one shown. It is ready, and its cards shown, once it is read: each
     * chart is then built in its card's place, and a "chart-built" event says when it is, as the old
     * runtime adds each chart once it is built. If another view is opened meanwhile, this one is
     * dropped. Resolves once its charts are all built or failed, or it failed or was dropped.
     */
    async openView(viewId: string): Promise<void> {
        if (!this.opening && !this.viewFailed && viewId === this.viewId && viewId === this.host.views.current()) {
            return;
        }
        const opening = {};
        this.opening = opening;
        this.viewFailed = false;
        this.emit({ type: "view-loading" });
        this.clear();
        this.viewId = viewId;
        this.saved = undefined;
        this.host.views.setCurrent(viewId);
        let builds: Promise<void> | undefined;
        try {
            // saves asked for before this view opened may still be on their way: it is read once
            // they have written. No change waits on an opening, so this cannot wait on itself
            await this.changes;
            // counted once they have: a change made here while the view is read may be newer than it
            const changes = this.imageChanges.get(viewId);
            const { view, saved, image, notes } = await this.load(viewId);
            // a view opened since replaces this one: what this one read, and would say, is dropped
            if (this.opening === opening) {
                this.saved = saved;
                // as the view is saved now (another tab may have saved it since), unless a change
                // made here while it was read is newer than what was read
                if (this.imageChanges.get(viewId) === changes) {
                    if (image) this.savedImages.set(viewId, image);
                    else this.savedImages.delete(viewId);
                }
                for (const [message, tone] of notes) {
                    // said once for each view: opening it again says nothing new
                    if (message === CONVERTED_NOTICE) {
                        if (this.toldConverted.has(viewId)) continue;
                        this.toldConverted.add(viewId);
                    }
                    this.host.notify(message, tone);
                }
            }
            if (view && this.opening === opening) {
                await this.prepare(view);
                // starts building each chart, and has the view's cards to show before any is built
                if (this.opening === opening) builds = this.build(view, opening);
            }
        } catch (error) {
            console.error(`Could not open view '${viewId}'`, error);
        }
        if (this.opening !== opening) return;
        this.opening = undefined;
        this.started = true;
        this.viewFailed = !builds;
        this.emit(builds ? { type: "view-ready" } : { type: "view-failed", viewId });
        await builds?.catch((error) => console.error(`Could not build the charts of view '${viewId}'`, error));
    }

    /**
     * Told of each rename, so the view shown keeps being known by its new name, here and where the
     * rest of the app reads it (the address bar, which a reload opens).
     */
    viewRenamed(oldName: string, newName: string) {
        if (this.viewId !== oldName) return;
        this.viewId = newName;
        this.host.views.setCurrent(newName);
    }

    /** Renames a view wherever it is saved: its workspace copy and its pane view. */
    renameView(oldName: string, newName: string): Promise<void> {
        // after any save asked for before it: a save landing after the rename would bring the old name back
        return this.inTurn(async () => {
            await this.host.views.store.rename(oldName, newName);
            this.renames.push({ from: oldName, to: newName });
            const image = this.savedImages.get(oldName);
            this.savedImages.delete(oldName);
            if (image) this.savedImages.set(newName, image);
            this.imageChanged(oldName);
            this.imageChanged(newName);
        });
    }

    private imageChanged(name: string) {
        this.imageChanges.set(name, (this.imageChanges.get(name) ?? 0) + 1);
    }

    /** The name a view known as `viewId` has now, after the renames made since `since` (an index into `renames`). */
    private nameNow(viewId: string, since: number): string {
        let name = viewId;
        for (const { from, to } of this.renames.slice(since)) if (from === name) name = to;
        return name;
    }

    /**
     * Runs a change to the saved views once those asked for before it have finished, failed or
     * not: two saves of a view could otherwise reach the server in either order, and an older
     * view overwrite a newer one.
     */
    private inTurn<T>(change: () => Promise<T>): Promise<T> {
        const turn = this.changes.then(change);
        this.changes = turn.catch(() => undefined);
        return turn;
    }

    /**
     * The view, checked, with what to tell the user: its workspace copy if it has one, with the
     * layout it was saved with, else its pane view, converted, which saving here gives a workspace
     * copy; no view if it could not be read. Nothing is kept or said here: the opening that asked
     * does that, only if no view has been opened since.
     */
    private async load(viewId: string): Promise<Loaded> {
        let stored: unknown;
        try {
            stored = await this.host.views.store.load(viewId);
        } catch (error) {
            const message = error instanceof Error ? error.message : `View '${viewId}' could not be read`;
            return { view: undefined, saved: undefined, notes: [[message, "danger"]] };
        }
        if (stored !== null && stored !== undefined) {
            const opened = readWorkspaceView(stored);
            if ("error" in opened) return { view: undefined, saved: undefined, notes: [[opened.error, "danger"]] };
            return { view: opened.view, saved: opened.layout, image: opened.image, notes: [] };
        }
        const parsed = parsePaneView(await this.host.views.load(viewId));
        if (!parsed) {
            console.error(`View '${viewId}' is not a view this runtime can read`);
            return { view: undefined, saved: undefined, notes: [] };
        }
        const notes: [string, Notice][] = [];
        if (parsed.rejectedCharts) {
            const n = parsed.rejectedCharts;
            notes.push([
                n === 1
                    ? "A chart in this view has no type, and was left out"
                    : `${n} charts in this view have no type, and were left out`,
                "warning",
            ]);
        }
        if (this.host.editable) notes.push([CONVERTED_NOTICE, "info"]);
        return { view: parsed.view, saved: undefined, notes };
    }

    /**
     * Computes the derived tables the view uses, which are then datasources like the others. A
     * datasource the project doesn't have (one a newer MDV wrote, or missing) is left out with its
     * charts, and the view says so; `view` keeps them, so they are not lost when it is saved.
     */
    private async prepare(view: PaneView) {
        await this.host.computed.prepareView(Object.keys(view.dataSources));
        for (const name of this.withheld(view)) {
            const unavailable = this.host.unavailable.find((u) => u.name === name);
            this.host.notify(
                unavailable
                    ? unavailableMessage(unavailable)
                    : `This view uses "${name}", which this project doesn't have`,
                "warning",
            );
        }
    }

    /** The view's datasources, with or without charts, that the project has no store for. */
    private withheld(view: PaneView): string[] {
        const names = new Set([...Object.keys(view.dataSources), ...Object.keys(view.initialCharts)]);
        return [...names].filter((name) => !this.host.data.get(name));
    }

    /**
     * Builds every chart of `view` the project has the datasource for. Each is pending, with its
     * card, from the start, until it is built or fails. Stops early if another view starts opening.
     */
    private async build(view: PaneView, opening: object) {
        this.view = view;
        this.building = opening;
        this.registry.links.splice(0, this.registry.links.length, ...view.links);
        const withheld = new Set(this.withheld(view));
        // before the links are reset: they then wait for the filters saved with this view's charts
        const viewFilters = this.host.trackViewFilters(
            Object.fromEntries(Object.entries(view.initialCharts).filter(([name]) => !withheld.has(name))),
        );
        this.host.resetLinkedRows();
        // before any chart is built: active links resolve to the highlighted rows, so a chart built
        // first would load columns for the rows its link exposes without them, then change
        this.restoreHighlights();
        const builds: Promise<void>[] = [];
        for (const [dataSource, configs] of Object.entries(view.initialCharts)) {
            if (withheld.has(dataSource)) continue;
            for (const saved of configs) {
                // the view keeps the config as saved; building a chart changes the one it is given
                const config = clone(saved);
                this.host.prepareChart(dataSource, config);
                // its card is shown before it is built, so it needs its id now
                config.id ||= getRandomString();
                const id = config.id;
                this.pending.set(id, { dataSource, config: clone(config) });
                const build = this.registry.add(dataSource, config, this.newElement(savedSize(config)));
                builds.push(
                    build
                        .then(
                            (chart) => this.built(id, opening, chart !== undefined),
                            // another chart of the view has its id: that one is the card's
                            (error) => console.error(`Chart '${id}' was not built`, error),
                        )
                        // a built chart has applied its saved filters (`buildChart` waits for them)
                        .finally(() => viewFilters.settle(dataSource, saved)),
                );
            }
        }
        await Promise.all(builds);
        if (this.building !== opening) return;
        // some charts only show a highlight when they are told of it
        this.restoreHighlights();
        this.linksSetUp = true;
        this.setUpLinks();
        const failed = this.registry.failed.size;
        if (failed) {
            this.host.notify(
                failed === 1
                    ? "A chart in this view could not be built"
                    : `${failed} charts in this view could not be built`,
                "warning",
            );
        }
    }

    /** A chart of the view opening was built, or not; announced unless another view has replaced it. */
    private built(chartId: string, opening: object, ok: boolean) {
        if (this.building !== opening || !this.pending.delete(chartId)) return;
        this.emit({ type: "chart-built", chartId, chart: ok ? this.summary(chartId) : undefined });
    }

    /** Sets each datasource's highlighted rows to those saved with the view; none if it saved none. */
    private restoreHighlights() {
        for (const [name, pane] of Object.entries(this.view.dataSources)) {
            const dataStore = this.host.data.get(name)?.dataStore;
            dataStore?.dataHighlighted([...(pane.highlight ?? [])], null);
        }
    }

    /**
     * Sets up the view's chart-to-chart links (`chartColumnLinks.ts`): all of them, or those of one
     * source chart, built again. A link whose source chart is missing is left, as the old runtime does.
     */
    private setUpLinks(sourceChart?: string) {
        const host = { chart: (chartId: string) => this.chart(chartId), ensure: this.host.base.columns.ensure };
        this.registry.links.forEach((link, index) => {
            const source = chartColumnLinkSource(link);
            if (source === undefined || (sourceChart !== undefined && source !== sourceChart)) return;
            setUpChartColumnLink(link, `${this.listenerId}-link-${index}`, host);
        });
    }

    /** Removes every chart, stops every build, and lets go of what was held for them. */
    private clear() {
        this.generation++;
        this.linksSetUp = false;
        this.registry.clear();
        this.pending.clear();
        this.rebuilding.clear();
        this.building = undefined;
        this.toolHosts.clear();
        for (const release of this.holds.values()) release();
        this.holds.clear();
    }

    /**
     * An element for a chart to be built in, in the stash until a card shows it. A chart takes its
     * element's size as its own, and the view's layout is read from the charts' sizes, so the element
     * has the size the chart was saved with, as its pane gave it.
     */
    private newElement(size?: readonly [number, number]): HTMLDivElement {
        const element = document.createElement("div");
        Object.assign(element.style, STYLE_FILL);
        if (size) {
            element.style.width = `${size[0]}px`;
            element.style.height = `${size[1]}px`;
        }
        this.stash.appendChild(element);
        return element;
    }

    snapshot(): ViewSnapshot {
        const built: PlacedChart[] = [...this.registry.charts.values()].map(({ chart, dataSource }) => ({
            id: chart.config.id,
            dsName: dataSource,
            chart,
        }));
        // charts not built yet, or that could not be, are placed as the view saved them
        const unbuilt = this.unbuilt();
        const placed: PlacedChart[] = unbuilt.map(({ id, dataSource, config }) => ({
            id,
            dsName: dataSource,
            chart: { config: savedPlacement(config) },
        }));
        const charts = [...built, ...placed];
        const withheld = new Set(this.withheld(this.view));
        const shown = Object.entries(this.view.dataSources).filter(([name]) => !withheld.has(name));
        const panes = { viewData: { dataSources: Object.fromEntries(shown) } };
        const saved =
            this.saved &&
            savedLayoutFor(
                this.saved,
                charts.map(({ id }) => id),
            );
        return {
            loading: this.loading,
            viewId: this.viewId ?? NO_VIEW,
            availableViews: [...this.host.views.all()],
            dataSources: this.dataSourceSummaries(),
            charts: [
                ...built.flatMap(({ id }) => this.summary(id) ?? []),
                ...unbuilt.map(({ id, dataSource, config }) => unbuiltSummary(id, dataSource, config)),
            ],
            layout: saved ? saved.grid : convertPaneView(panes, charts),
            panes: saved ? gridAsPanes(saved.grid) : panesOf(panes, charts),
            arrangement: saved?.arrangement,
            building: [...this.pending.keys()],
            failed: unbuilt.filter(({ id }) => !this.pending.has(id)).map(({ id }) => id),
            viewFailed: this.viewFailed,
        };
    }

    /** The view's charts still being built, then those that could not be, with the configs they were saved with. */
    private unbuilt(): (Unbuilt & { id: string })[] {
        const pending = [...this.pending].map(([id, chart]) => ({ id, ...chart }));
        const failed = [...this.registry.failed].flatMap(([id, { dataSource, config }]) => {
            const parsed = savedChartConfigSchema.safeParse(config);
            return parsed.success ? [{ id, dataSource, config: parsed.data }] : [];
        });
        return [...pending, ...failed];
    }

    private chart(chartId: string): AnyChart | undefined {
        return this.registry.get(chartId)?.chart;
    }

    private summary(chartId: string): ChartSummary | undefined {
        const entry = this.registry.get(chartId);
        return entry && chartSummary(entry.chart, entry.dataSource);
    }

    /**
     * A derived datasource's store can be replaced, when a recompute changes its rows. Its charts
     * here are then built again on the new store, under the same ids, and their cards show them
     * rebuilding meanwhile.
     */
    private watchDataSource(ds: DataSourceEntry) {
        if (this.watched.has(ds)) return;
        this.watched.add(ds);
        this.hear(ds.dataStore);
        if (ds.origin.kind !== "derived") return;
        reaction(
            () => ds.dataStore,
            (dataStore, previous) => {
                previous.removeListener(this.listenerId);
                this.hear(dataStore);
                void this.rebuildOn(ds.name);
            },
        );
    }

    /** Hears the store's filter changes, which change the datasources' counts. */
    private hear(dataStore: DataStore) {
        if (this.heard.has(dataStore)) return;
        this.heard.add(dataStore);
        dataStore.addListener(this.listenerId, (type: string) => {
            if (type === "filtered") this.emit({ type: "data-changed" });
        });
    }

    /**
     * Builds the datasource's charts again on its new store, after any rebuild of it before this one.
     * Charts still being built are waited for first: they may have read the old store.
     */
    private rebuildOn(dataSource: string): Promise<void> {
        const previous = this.rebuilds.get(dataSource) ?? Promise.resolve();
        const rebuild = previous.then(() => this.rebuildNow(dataSource));
        this.rebuilds.set(dataSource, rebuild);
        void rebuild.finally(() => {
            if (this.rebuilds.get(dataSource) === rebuild) this.rebuilds.delete(dataSource);
        });
        return rebuild;
    }

    private async rebuildNow(dataSource: string) {
        await this.registry.settled(dataSource);
        const generation = this.generation;
        const charts = [...this.registry.charts.values()].filter((entry) => entry.dataSource === dataSource);
        if (!charts.length) return;
        this.emit({ type: "data-source-rebuilding", dataSource });
        const configs: SavedChartConfig[] = charts.map(({ chart }) => this.configToRebuild(chart));
        for (const config of configs)
            if (config.id) this.rebuilding.set(config.id, { dataSource, config: clone(config) });
        try {
            for (const { chart } of charts) this.registry.remove(chart.config.id);
            await Promise.all(
                configs.map((config) => this.registry.add(dataSource, config, this.newElement(savedSize(config)))),
            );
        } finally {
            // the rebuild ends whatever happened: a chart not built again shows that it failed
            if (generation === this.generation) {
                for (const config of configs) if (config.id) this.rebuilding.delete(config.id);
                this.reportRebuilt(dataSource);
                // each chart is a new one: what was shown of the one it replaced (its settings) is not it
                for (const { id } of configs) {
                    const summary = id ? this.summary(id) : undefined;
                    if (summary) this.emit({ type: "chart-changed", chart: summary });
                }
                this.emit({ type: "data-changed" });
            }
        }
    }

    /**
     * The settings a chart is built again with. A chart that cannot give them (a Viv chart whose
     * viewer has not loaded yet) is built again with those it was built with.
     */
    private configToRebuild(chart: AnyChart): SavedChartConfig {
        try {
            return clone(chart.getConfig());
        } catch (error) {
            console.warn(
                `Chart '${chart.config.id}' could not give its settings, so it is built with its first ones`,
                error,
            );
            return clone(chart.config);
        }
    }

    private reportRebuilt(dataSource: string) {
        const chartIds = [...this.registry.charts.entries()]
            .filter(([, entry]) => entry.dataSource === dataSource)
            .map(([id]) => id);
        this.emit({ type: "data-source-rebuilt", dataSource, chartIds });
    }

    async retryChart(chartId: string) {
        const failed = this.registry.failed.get(chartId);
        if (!failed) return;
        const generation = this.generation;
        const config = savedChartConfigSchema.safeParse(clone(failed.config));
        if (config.success) this.rebuilding.set(chartId, { dataSource: failed.dataSource, config: clone(config.data) });
        this.registry.remove(chartId);
        if (config.success)
            await this.registry.add(failed.dataSource, config.data, this.newElement(savedSize(config.data)));
        // another view has opened since
        if (generation !== this.generation) return;
        this.rebuilding.delete(chartId);
        const summary = this.summary(chartId);
        if (summary) {
            // the card it was failed in reports nothing of it until something changes
            this.emit({ type: "chart-changed", chart: summary });
        } else this.host.notify("The chart could not be built", "danger");
        this.reportRebuilt(failed.dataSource);
    }

    watchChart(chartId: string): () => void {
        const chart = this.chart(chartId);
        if (!chart) return () => {};
        return watchChartUi(chart, () => {
            const summary = this.summary(chartId);
            if (summary) this.emit({ type: "chart-changed", chart: summary });
        });
    }

    clearFilter(chartId: string) {
        this.chart(chartId)?.resetButton.click();
    }

    settingsPanel(chartId: string): ReactNode {
        const chart = this.chart(chartId);
        return chart ? createElement(SettingsDialogComponent, { chart, docked: true }) : null;
    }

    chartPanels(chartId: string): ChartPanelView[] {
        const panels: ChartPanel[] = this.chart(chartId)?.panels() ?? [];
        return panels.map(({ id, label, render }) => ({ id, label, content: render() }));
    }

    columns(dataSource: string): { field: string; name: string; datatype: string }[] {
        const columns = this.host.data.get(dataSource)?.dataStore.columns ?? [];
        return columns.map(({ field, name, datatype }) => ({ field, name, datatype }));
    }

    chartActions(chartId: string): ChartAction[] {
        const chart = this.chart(chartId);
        // converting a chart replaces it in the old runtime's view, which holds none of these
        return chart ? chartActions(chart, { conversion: false }) : [];
    }

    async duplicateChart(chartId: string): Promise<boolean> {
        const generation = this.generation;
        const copy = await this.registry.copy(chartId, this.newElement());
        if (generation !== this.generation) return false;
        if (!copy) {
            this.host.notify("The chart could not be duplicated", "danger");
            return false;
        }
        this.announce(copy.config.id, chartId);
        return true;
    }

    private announce(chartId: string, copyOf?: string) {
        const chart = this.summary(chartId);
        if (chart) this.emit({ type: "chart-added", chart, copyOf });
    }

    /** Charts are never popped out here, so any can be hidden or shown full screen. */
    canHide(): boolean {
        return true;
    }

    canFullscreen(): boolean {
        return true;
    }

    deleteChart(chartId: string) {
        this.registry.remove(chartId);
        this.pending.delete(chartId);
        // a chart deleted while it was being built again is not saved, as if it had been built
        this.rebuilding.delete(chartId);
        this.toolHosts.delete(chartId);
        this.emit({ type: "chart-removed", chartId });
    }

    exportView(): ExportedView {
        const names = new Set(Object.keys(this.view.dataSources));
        const configs = [
            ...[...this.registry.charts.entries()].map(([id, { chart, dataSource }]) => ({
                id,
                dataSource,
                saved: chart.getConfig(),
            })),
            // a chart still being built is exported as the view saved it
            ...[...this.pending].map(([id, { dataSource, config }]) => ({ id, dataSource, saved: config })),
        ];
        const charts = configs.map(({ id, dataSource, saved }) => {
            names.add(dataSource);
            const { position, size, gsposition, gssize, location, ...config } = clone(saved);
            return { id, dataSource, config };
        });
        return {
            dataSources: Object.fromEntries([...names].map((name) => [name, {}])),
            charts,
            links: clone(this.registry.links),
        };
    }

    subscribe(listener: (event: RuntimeEvent) => void): () => void {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    }

    dataSourceSummaries(): DataSourceSummary[] {
        const computed = this.host.data.dataSources.map(({ name, dataStore }) => ({
            name,
            label: getDataSourceDisplayName(dataStore),
            columnCount: dataStore.columns.length,
            computed: true,
            filtered: dataStore.filterSize,
            total: dataStore.size,
        }));
        const uncomputed = this.host.data.uncomputed.map(({ name, columnCount, perSample }) => ({
            name,
            perSample,
            label: name,
            columnCount,
            computed: false,
            filtered: 0,
            total: 0,
        }));
        return [...computed, ...uncomputed];
    }

    get editable(): boolean {
        return this.host.editable;
    }

    /**
     * Every datasource of the project, including derived tables not computed yet, which are
     * computed when a chart is added. Not those computed one sample at a time.
     */
    chartSources(): { name: string; label: string }[] {
        const computed = this.host.data.dataSources.map(({ name, dataStore }) => ({
            name,
            label: getDataSourceDisplayName(dataStore),
        }));
        const uncomputed = this.host.data.uncomputed
            .filter(({ perSample }) => !perSample)
            .map(({ name }) => ({ name, label: name }));
        return [...computed, ...uncomputed];
    }

    openAddChart(dataSource: string) {
        void this.dataStoreFor(dataSource).then((dataStore) => {
            if (!dataStore) {
                this.host.notify(`"${dataSource}" could not be computed`, "danger");
                return;
            }
            this.host.openAddChart(dataStore, (name, config) => void this.addChart(name, config));
        });
    }

    /** The datasource's store, computing it first if it is a derived table not computed yet. */
    private async dataStoreFor(dataSource: string): Promise<DataStore | undefined> {
        const entry = this.host.data.get(dataSource);
        if (entry) return entry.dataStore;
        if (!this.host.computed.isDerived(dataSource)) return undefined;
        if (!this.holds.has(dataSource)) {
            const { binding, release } = this.host.computed.acquire(dataSource);
            this.holds.set(dataSource, release);
            await binding.ready.catch((error) => console.error(`Could not compute "${dataSource}"`, error));
        }
        return this.host.data.get(dataSource)?.dataStore;
    }

    private async addChart(dataSource: string, config: Record<string, unknown>) {
        const type = config.type;
        if (typeof type !== "string") return;
        const generation = this.generation;
        const chart = await this.registry.add(dataSource, { ...config, type }, this.newElement());
        // added for a view since replaced, which cleared it
        if (generation !== this.generation) return;
        if (!chart) {
            this.host.notify("The chart could not be added", "danger");
            const id = config.id;
            if (typeof id === "string") this.registry.remove(id);
            return;
        }
        this.announce(chart.config.id);
    }

    async openUpload() {
        this.host.notify(UPLOAD_OFF, "warning");
    }

    resetFilters(dataSource?: string) {
        for (const { name, dataStore } of this.host.data.dataSources) {
            if (dataSource === undefined || dataSource === name) dataStore.removeAllFilters();
        }
    }

    toolHost(chartId: string): HTMLElement {
        let toolHost = this.toolHosts.get(chartId);
        if (!toolHost) {
            toolHost = document.createElement("div");
            toolHost.className = "workspace-tools";
            this.toolHosts.set(chartId, toolHost);
        }
        return toolHost;
    }

    openGallery() {
        this.host.openGallery();
    }

    /** A new view is saved as it is made, empty or a copy of the view shown, then opened. */
    addView() {
        const sources = this.chartSources();
        // the dialog hides its checkboxes when it offers one datasource: that one is then the view's
        const current = sources.length === 1 ? [sources[0].name] : Object.keys(this.view.dataSources);
        this.host.openAddView(sources, current, (viewId, checked, clone) => this.createView(viewId, checked, clone));
    }

    /**
     * A new view has no datasources of its own until it has charts (a workspace view saves none),
     * so the datasources checked for an empty one are not kept.
     */
    private async createView(name: string, _checked: Record<string, boolean>, copy: boolean) {
        if (copy && this.viewFailed) {
            this.host.notify(FAILED_COPY, "danger");
            return;
        }
        const viewId = this.newViewName(name);
        if (!viewId) return;
        const charts = copy ? this.collect({ fork: true }) : [];
        if (!charts) return;
        const layout = copy ? this.layout() : EMPTY_LAYOUT;
        // an empty view has nothing to show yet
        const saved = await this.write(viewId, charts, layout, copy ? this.copyThumbnail() : undefined);
        if (!saved) return;
        this.addToViews(viewId);
        await this.openView(viewId);
    }

    /**
     * The name a new view is saved under: trimmed, as the dialogs check it, so " X " is not saved
     * beside "X". Undefined, and the user told why, if there is none left or it is taken.
     */
    private newViewName(name: string): string | undefined {
        const viewId = name.trim();
        if (!viewId) {
            this.host.notify("A view needs a name", "danger");
            return undefined;
        }
        if (this.host.views.all().includes(viewId)) {
            this.host.notify(`There is already a view called "${viewId}"`, "danger");
            return undefined;
        }
        return viewId;
    }

    private addToViews(viewId: string) {
        const all = this.host.views.all();
        if (!all.includes(viewId)) this.host.views.setAll([...all, viewId]);
    }

    /** The workspace's layout of the view, or the one it was saved with if the workspace gives none. */
    private layout(): WorkspaceLayout {
        return this.layoutSource?.() ?? this.saved ?? EMPTY_LAYOUT;
    }

    setLayoutSource(source: () => WorkspaceLayout): () => void {
        this.layoutSource = source;
        return () => {
            if (this.layoutSource === source) this.layoutSource = undefined;
        };
    }

    /** The thumbnail of a copy of the view shown, which looks as that view does: its own if none can be taken. */
    private copyThumbnail(): Thumbnail | undefined {
        const shown = this.viewId;
        return shown ? { taken: this.thumbnail(shown), orOf: shown } : undefined;
    }

    /** The thumbnail a view's workspace copy was saved with, if it has one, for the gallery. */
    async thumbnailOf(viewId: string): Promise<string | undefined> {
        const stored = await this.host.views.store.load(viewId);
        if (stored === null || stored === undefined) return undefined;
        const opened = readWorkspaceView(stored);
        return "error" in opened ? undefined : opened.image;
    }

    setImageSource(source: () => Promise<string | undefined>): () => void {
        this.imageSource = source;
        return () => {
            if (this.imageSource === source) this.imageSource = undefined;
        };
    }

    /**
     * A thumbnail of the view shown, `viewId`, as the workspace shows it now; undefined if the
     * workspace gives none, it fails or takes too long, or another view has opened meanwhile (it
     * would be of that one).
     */
    private async thumbnail(viewId: string): Promise<string | undefined> {
        const source = this.imageSource;
        if (!source) return undefined;
        let timer: ReturnType<typeof setTimeout> | undefined;
        try {
            const image = await Promise.race([
                source(),
                new Promise<undefined>((done) => {
                    timer = setTimeout(() => done(undefined), IMAGE_TIMEOUT_MS);
                }),
            ]);
            return this.viewId === viewId && !this.opening ? image || undefined : undefined;
        } catch (error) {
            console.warn(`Could not take a thumbnail of view '${viewId}'`, error);
            return undefined;
        } finally {
            clearTimeout(timer);
        }
    }

    /**
     * Every chart of the view, as it would be saved: those built, then those still being built or
     * that could not be, as the view saved them, then those being built again, as they were, then
     * those on datasources the project lacks, which the view keeps. With `fork`, each chart's
     * computed layers are copies, as a copied chart's are.
     */
    private chartsToSave({ fork = false } = {}): ChartToSave[] {
        const dsIndex = Object.fromEntries(this.host.data.dataSources.map(({ name }) => [name, true]));
        const own = (config: SavedChartConfig): SavedChartConfig =>
            fork ? forkChartCopyLayers({ computed: this.host.computed, dsIndex }, config) : config;
        const built = [...this.registry.charts.entries()].map(([id, { chart, dataSource }]) => {
            const config = savedChartConfigSchema.parse(clone(chart.getConfig()));
            return { id, dataSource, config };
        });
        const withheld = new Set(this.withheld(this.view));
        const kept = Object.entries(this.view.initialCharts)
            .filter(([name]) => withheld.has(name))
            .flatMap(([dataSource, configs]) =>
                configs.map((config) => ({ id: config.id ?? getRandomString(), dataSource, config: clone(config) })),
            );
        const rebuilding = [...this.rebuilding].map(([id, chart]) => ({ id, ...chart }));
        const seen = new Set<string>();
        // a chart rebuilt a moment ago may be both built and still noted as rebuilding: built wins
        const unique = [...built, ...this.unbuilt(), ...rebuilding, ...kept].filter(({ id }) => {
            if (seen.has(id)) return false;
            seen.add(id);
            return true;
        });
        return unique.map(({ id, dataSource, config }) => {
            // the workspace's layout holds each chart's place
            const { position, size, gsposition, gssize, location, ...rest } = own(config);
            return { id, dataSource, config: { ...rest, id } };
        });
    }

    /**
     * The charts to save, or undefined, and the user told why, if one could not give its config:
     * the save is refused rather than made without it.
     */
    private collect(options: { fork?: boolean } = {}): ChartToSave[] | undefined {
        try {
            return this.chartsToSave(options);
        } catch (error) {
            console.error("Could not read the view's charts to save them", error);
            const reason = error instanceof Error ? error.message : String(error);
            this.host.notify(`The view could not be saved: a chart could not give its settings (${reason})`, "danger");
            return undefined;
        }
    }

    /**
     * Saves a view's workspace copy, and gives the layout saved; if it could not be, the user is
     * told why. `image` is its thumbnail, waited for only once the save's turn comes, so a save
     * keeps its place among the changes asked for after it while the thumbnail is taken.
     */
    private async write(
        viewId: string,
        charts: ChartToSave[],
        layout: WorkspaceLayout,
        image?: Thumbnail,
    ): Promise<WorkspaceLayout | undefined> {
        let result: ReturnType<typeof toWorkspaceView>;
        try {
            // a delete asked for before this save: it would bring the view back
            if (this.deleting.has(viewId)) throw new Error("the view is being deleted");
            // converting can throw too (a link that cannot be copied): the user is told, as for the rest
            result = toWorkspaceView(charts, clone(this.registry.links), this.withAway(layout, charts));
        } catch (error) {
            console.error(`Could not save view '${viewId}'`, error);
            const reason = error instanceof Error ? error.message : String(error);
            this.host.notify(`The view could not be saved: ${reason}`, "danger");
            return undefined;
        }
        if ("error" in result) {
            this.host.notify(`The view could not be saved: ${result.error}`, "danger");
            return undefined;
        }
        const view = result.view;
        try {
            // with the computed graph: the old runtime saves it with each view, and Save as forks layers into it
            const graph = this.host.computed.savedGraph();
            const since = this.renames.length;
            // in turn: an older save cannot then land after a newer one. Under the name the view
            // has by then, if a rename asked for first renamed it
            await this.inTurn(async () => {
                const name = this.nameNow(viewId, since);
                // the one kept is read now, once the saves asked for before have left theirs
                const taken = await image?.taken;
                const viewImage = image && (taken ?? this.savedImages.get(this.nameNow(image.orOf, since)));
                const saving = viewImage ? { ...view, viewImage } : view;
                await this.host.views.store.save(name, saving, graph);
                if (viewImage) this.savedImages.set(name, viewImage);
                else this.savedImages.delete(name);
                this.imageChanged(name);
            });
        } catch (error) {
            const reason = error instanceof Error ? error.message : String(error);
            this.host.notify(`The view could not be saved: ${reason}`, "danger");
            return undefined;
        }
        if (result.droppedLinks) {
            const n = result.droppedLinks;
            this.host.notify(`${n} link${n === 1 ? "" : "s"} without a type could not be saved`, "warning");
        }
        return view.layout;
    }

    /**
     * The workspace's layout, with the charts on datasources the project lacks arranged as the view
     * was saved: they have no card, so the workspace gives them no place, and they would otherwise
     * come back visible and untiled. Each keeps its grid place, or its hidden one, its lock, and its
     * tile (beside the others, if the tiling has changed since).
     */
    private withAway(layout: WorkspaceLayout, charts: readonly ChartToSave[]): WorkspaceLayout {
        const before = this.saved;
        // only those saved: a new view made empty has none of them
        const saving = new Set(charts.map(({ id }) => id));
        const away = this.awayChartIds().filter((id) => saving.has(id) && !layout.grid[id] && !layout.hidden[id]);
        if (!before)
            return away.length
                ? { ...layout, grid: { ...this.awayFromPanes(layout.grid, away), ...layout.grid } }
                : layout;
        const placed = (from: Readonly<Record<string, Rect>>) =>
            Object.fromEntries(away.flatMap((id) => (from[id] ? [[id, from[id]] as const] : [])));
        const hidden = placed(before.hidden);
        let tiling: Tiling | undefined = layout.tiling ?? undefined;
        const tiled = before.tiling ? tileIds(before.tiling.root) : [];
        for (const id of away) if (!hidden[id] && tiled.includes(id)) tiling = withTile(tiling, id);
        return {
            ...layout,
            grid: { ...placed(before.grid), ...layout.grid },
            hidden: { ...hidden, ...layout.hidden },
            locked: [...layout.locked, ...away.filter((id) => before.locked.includes(id) && !hidden[id])],
            tiling: tiling ?? null,
        };
    }

    /**
     * A view converted from panes has no saved layout to keep the places of the charts on
     * datasources the project lacks: they are given the places their panes give them, converted as
     * the rest of the view was, below the charts shown, so they come back where they were placed
     * among themselves, over none of the others.
     */
    private awayFromPanes(grid: Readonly<Record<string, Rect>>, away: readonly string[]): Record<string, Rect> {
        const withheld = new Set(this.withheld(this.view));
        const charts: PlacedChart[] = Object.entries(this.view.initialCharts)
            .filter(([name]) => withheld.has(name))
            .flatMap(([dsName, configs]) =>
                configs.flatMap((config) =>
                    config.id ? [{ id: config.id, dsName, chart: { config: savedPlacement(config) } }] : [],
                ),
            );
        const panes = Object.fromEntries(Object.entries(this.view.dataSources).filter(([name]) => withheld.has(name)));
        const converted = convertPaneView({ viewData: { dataSources: panes } }, charts);
        const below = Math.max(0, ...Object.values(grid).map(({ y, h }) => y + h));
        return Object.fromEntries(
            Object.entries(converted).flatMap(([id, rect]) =>
                away.includes(id) ? [[id, { ...rect, y: rect.y + below }]] : [],
            ),
        );
    }

    /** The view's charts on datasources the project lacks, which it keeps but has no card for. */
    private awayChartIds(): string[] {
        const withheld = new Set(this.withheld(this.view));
        return Object.entries(this.view.initialCharts)
            .filter(([name]) => withheld.has(name))
            .flatMap(([, configs]) => configs.flatMap(({ id }) => (id ? [id] : [])));
    }

    get hasViews(): boolean {
        return this.host.views.all().length > 0;
    }

    /** Saves the view shown as its workspace copy, with the workspace's layout. */
    async saveView() {
        const viewId = this.viewId;
        if (!this.host.editable || this.loading || this.viewFailed || !viewId) return;
        const layout = this.layout();
        const charts = this.collect();
        if (!charts) return;
        const since = this.renames.length;
        // a new thumbnail, or else the one it was saved with
        const saved = await this.write(viewId, charts, layout, { taken: this.thumbnail(viewId), orOf: viewId });
        // another view has opened since: this one was saved, but the workspace shows another
        if (!saved || this.nameNow(viewId, since) !== this.viewId) return;
        this.saved = saved;
        // the layout read for this save: the workspace keeps later edits unsaved
        this.emit({ type: "view-saved", layout });
        this.host.notify(`View saved. ${NO_HIGHLIGHTS}`, "info");
    }

    /**
     * Saves the view shown under a new name, with its computed layers copied, as a cloned view's
     * are, and opens it. The view it was is left as last saved.
     */
    saveViewAs() {
        if (!this.host.editable || this.loading) return;
        this.host.openSaveAs(this.host.views.all(), async (name) => {
            if (this.viewFailed) {
                this.host.notify(FAILED_COPY, "danger");
                return;
            }
            const viewId = this.newViewName(name);
            if (!viewId) return;
            const charts = this.collect({ fork: true });
            if (!charts) return;
            const layout = this.layout();
            if (!(await this.write(viewId, charts, layout, this.copyThumbnail()))) return;
            this.addToViews(viewId);
            await this.openView(viewId);
            this.host.notify(`View saved as "${viewId}". ${NO_HIGHLIGHTS}`, "info");
        });
    }

    /** Deletes the view shown, its workspace copy and pane view alike, and opens the next. */
    deleteView() {
        const viewId = this.viewId;
        if (!this.host.editable || this.loading || !viewId) return;
        this.host.confirmDelete(viewId, async () => {
            try {
                // a save asked for from now on is refused; one asked for before lands first
                this.deleting.add(viewId);
                await this.inTurn(async () => {
                    await this.host.views.store.remove(viewId);
                    this.savedImages.delete(viewId);
                    this.imageChanged(viewId);
                });
            } catch (error) {
                this.deleting.delete(viewId);
                const reason = error instanceof Error ? error.message : String(error);
                this.host.notify(`The view could not be deleted: ${reason}`, "danger");
                return;
            }
            const rest = this.host.views.all().filter((name) => name !== viewId);
            this.host.views.setAll(rest);
            // another view opened while the delete was on its way stays shown, with its edits
            if (this.viewId !== viewId) {
                this.deleting.delete(viewId);
                return;
            }
            if (rest.length) {
                // opening the next one stops showing the view deleted (`openView` changes the view
                // shown before it waits on anything), so nothing can save it again: its name is free
                const opening = this.openView(rest[0]);
                this.deleting.delete(viewId);
                return opening;
            }
            // no views are left: the project's datasources are shown, with none of the deleted view's charts
            this.clear();
            this.viewId = undefined;
            this.deleting.delete(viewId);
            this.saved = undefined;
            this.viewFailed = false;
            this.view = emptyPaneView(this.host.data.dataSources.map(({ name }) => name));
            this.emit({ type: "view-ready" });
            this.addView();
        });
    }

    getTheme(): "dark" | "light" {
        return this.host.getTheme();
    }

    toggleTheme(): "dark" | "light" {
        const next = this.getTheme() === "dark" ? "light" : "dark";
        this.host.setTheme(next);
        this.themeChanged();
        return next;
    }

    /** The old runtime tells only its own charts of a new theme; those drawn to a canvas redraw in its colours. */
    private themeChanged() {
        for (const { chart } of this.registry.charts.values()) {
            if ("themeChanged" in chart && typeof chart.themeChanged === "function") chart.themeChanged();
        }
    }

    get computed(): ProjectComputed {
        return this.host.computed;
    }

    private emit(event: RuntimeEvent) {
        for (const listener of this.listeners) listener(event);
    }

    hostChart(chartId: string, slot: HTMLElement): HostedChart {
        const chart = this.chart(chartId);
        if (!chart) throw new Error(`Cannot host missing chart '${chartId}'.`);
        const div = chart.getDiv();
        Object.assign(div.style, STYLE_FILL);
        slot.appendChild(div);
        const toolHost = this.toolHost(chartId);
        runInAction(() => {
            chart.observable.toolHost = toolHost;
        });
        // the chart's panels open in the inspector, not in dialogs of their own
        chart.panelHost = { open: (panel: string) => this.emit({ type: "panel-requested", chartId, panel }) };
        // the card sizes the chart, which must not go back to a pane's size on leaving full screen
        chart.onFullscreenExit = () => {};

        let released = false;
        return {
            notifySizeSettled: () => {
                if (released) return;
                try {
                    chart.setSize();
                } catch (error) {
                    // An old chart redraws as it is resized, and some throw when that is before they
                    // have worked out their data, which a card that sizes its chart as soon as it shows
                    // it can be. By then `BaseChart.setSize` has taken the new size, and the chart draws
                    // at it once its data is in. The old runtime only resizes charts the user resizes.
                    console.warn(`Chart '${chartId}' could not redraw at its new size`, error);
                }
            },
            release: () => {
                if (released) return;
                released = true;
                runInAction(() => {
                    chart.observable.toolHost = undefined;
                });
                chart.panelHost = undefined;
                // a chart still in the view waits in the stash for its card to show it again
                if (this.chart(chartId) === chart) this.stash.appendChild(div);
            },
        };
    }
}

/** What a card shows of a chart not built yet, or that could not be, from its saved config. */
function unbuiltSummary(id: string, dataSource: string, config: SavedChartConfig): ChartSummary {
    const legend = config.legend;
    return {
        id,
        title: savedTitle(config) || config.type,
        type: config.type,
        dataSource,
        description: typeof legend === "string" ? legend : "",
        filtering: false,
    };
}

/** A deep copy of a config, as a view would save it. */
function clone<T>(value: T): T {
    return JSON.parse(JSON.stringify(value));
}
