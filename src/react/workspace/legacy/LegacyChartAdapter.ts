/**
 * PROTOTYPE — compatibility boundary between the workspace and today's ChartManager runtime.
 * Keep legacy objects private so the workspace can outlive this adapter.
 */
import { comparer, reaction, runInAction } from "mobx";
import { createElement, type ReactNode } from "react";
import type BaseChart from "@/charts/BaseChart";
import type { BaseConfig, ChartPanel } from "@/charts/BaseChart";
import type ChartManager from "@/charts/ChartManager";
import AddChartDialogReact from "@/charts/dialogs/AddChartDialogReact";
import ViewDialogWrapper from "@/charts/dialogs/ViewDialogWrapper";
import { chartManagerProjectData, type DataSourceEntry, type ProjectData } from "@/charts/projectData";
import { copyChartConfig, type PaneGeometry } from "@/charts/viewChartConfigs";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import { forkChartCopyLayers } from "@/computed/forkNodes";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import type { ChartAction, ChartSummary, HostedChart, Point } from "@/react/chartCard/types";
import SettingsDialogComponent from "@/react/components/SettingsDialogComponent";
import type { ChartPanelView, DataSourceSummary } from "@/react/inspector/types";
import { removeDraggable, removeResizable } from "@/utilities/Elements";
import { getRandomString } from "@/utilities/Utilities";
import type { ExportedView, RuntimeEvent, ViewSnapshot, WorkspaceRuntime } from "../types";
import { convertPaneView, type LegacyChart, panesOf } from "./convertPaneView";
import { ViewSwitch } from "./viewSwitch";

/** What `ContextMenu` accepts. */
type LegacyMenuItem = {
    text: string;
    ghosted?: boolean;
    subitems?: LegacyMenuItem[];
    func?: (e: MouseEvent) => void;
};

const STYLE_KEYS = ["position", "left", "top", "width", "height"] as const;
/** Title bar icons whose job the workspace does itself, or (position lock) that belong to a pane. */
const WORKSPACE_OWNED_ICONS = new Set([
    "remove filter",
    "more",
    "settings",
    "duplicate chart",
    "full screen",
    "exit full screen",
    "remove chart",
    "lock position",
]);
let nextListenerId = 0;

/** Where a chart sits in its pane: what a legacy save would have measured before the card moved it. */
function notePaneGeometry(chart: BaseChart<BaseConfig>, div: HTMLElement): PaneGeometry {
    const size = chart.config.size;
    return { position: [div.offsetLeft, div.offsetTop], size: size ? [size[0], size[1]] : undefined };
}

/** A title bar icon's label is only held by its tooltip; see `BaseChart.addMenuIcon`. */
function iconLabel(icon: Element): string {
    if (!("_tippy" in icon)) return "";
    const tip = icon._tippy;
    if (!tip || typeof tip !== "object" || !("props" in tip)) return "";
    const { props } = tip;
    if (!props || typeof props !== "object" || !("content" in props)) return "";
    return typeof props.content === "string" ? props.content : "";
}

const clickAt = ({ x, y }: Point) => new MouseEvent("click", { bubbles: true, clientX: x, clientY: y });
const capitalise = (text: string) => text.charAt(0).toUpperCase() + text.slice(1);

export class LegacyChartAdapter implements WorkspaceRuntime {
    private listeners = new Set<(event: RuntimeEvent) => void>();

    /** new chart id to the chart it is a copy of, while the copy loads */
    private copies = new Map<string, string>();
    private toolHosts = new Map<string, HTMLElement>();
    private views: ViewSwitch;
    /** data sources whose store is watched for being replaced */
    private watched = new WeakSet<DataSourceEntry>();
    /** the project's datasources: read here, never from `cm.dataSources` */
    private readonly data: ProjectData;

    constructor(private readonly cm: ChartManager) {
        this.data = chartManagerProjectData(cm);
        // a datasource registered later (a derived table) is watched, and shown, as it arrives
        reaction(
            () => this.data.dataSources,
            (dataSources, previous) => {
                for (const ds of dataSources) this.watchDataSource(ds);
                if (previous) this.emit({ type: "data-changed" });
            },
            { fireImmediately: true },
        );
        // a derived datasource defined in the computed graph is listed before anything computes it,
        // and one whose writers failed says so
        reaction(
            () => [
                ...this.data.uncomputed.map(({ name, perSample }) => `${name}${perSample ? " per sample" : ""}`),
                ...this.data.dataSources.flatMap(({ name, error }) => (error ? [`${name}: ${error}`] : [])),
            ],
            () => this.emit({ type: "data-changed" }),
            { equals: comparer.structural },
        );
        this.views = new ViewSwitch(
            {
                current: () => cm.viewManager.current_view,
                change: (viewId) => cm.viewManager.checkAndChangeView(viewId),
            },
            (event) => this.emit(event),
        );
        // views chosen in the gallery, and the next one after a view is deleted, open through the switch
        cm.viewManager.viewOpener = (viewId) => this.views.open(viewId);
        cm.viewManager.onViewRenamed = (oldName, newName) => this.views.renamed(oldName, newName);
        // a rename, a reorder or a delete changes the list of views whether or not a view then loads
        reaction(
            () => [cm.viewManager.current_view, cm.viewManager.all_views] as const,
            ([viewId, views]) => this.emit({ type: "views-changed", viewId, availableViews: [...views] }),
        );
        const id = `workspace-adapter-${nextListenerId++}`;
        this.cm.addListener(id, (type: string, _cm: ChartManager, value: BaseChart<any>) => {
            // the switch says when a view it opened is ready
            if (type === "view_loaded") this.views.viewLoaded();
            else if (type === "filtered") this.emit({ type: "data-changed" });
            else if (type === "chart_removed") this.emit({ type: "chart-removed", chartId: value.config.id });
            else if (type === "chart_added") {
                const chart = this.summary(value.config.id);
                if (chart) this.emit({ type: "chart-added", chart, copyOf: this.copies.get(chart.id) });
            }
        });
    }

    snapshot(): ViewSnapshot {
        const internalCharts: LegacyChart[] = Object.entries(this.cm.charts).map(([id, state]) => ({
            id,
            title: state.chart.config.title || state.chart.config.type,
            dsName: state.dataSource.name,
            chart: state.chart,
        }));
        return {
            viewId: this.cm.viewManager.current_view,
            availableViews: [...this.cm.viewManager.all_views],
            dataSources: this.dataSourceSummaries(),
            charts: internalCharts.flatMap(({ id }) => this.summary(id) ?? []),
            layout: convertPaneView(this.cm, internalCharts),
            panes: panesOf(this.cm, internalCharts),
        };
    }

    /**
     * A data source whose store can be replaced (a derived one) has its charts rebuilt on the new store
     * without being reported as removed or added. Its cards show that they are rebuilding, and then the
     * rebuilt charts, or that a chart failed. See `replaceDataStore`.
     */
    private watchDataSource(ds: DataSourceEntry) {
        if (this.watched.has(ds) || ds.origin.kind !== "derived") return;
        this.watched.add(ds);
        reaction(
            () => ds.dataStore,
            () => {
                const rebuilding = ds.rebuilding;
                if (!rebuilding) return;
                this.emit({ type: "data-source-rebuilding", dataSource: ds.name });
                // a later replacement reports for itself
                void rebuilding.then(() => {
                    if (ds.rebuilding) return;
                    this.reportRebuilt(ds.name);
                    this.emit({ type: "data-changed" });
                });
            },
        );
    }

    private reportRebuilt(dataSource: string) {
        const chartIds = Object.entries(this.cm.charts)
            .filter(([, state]) => state.dataSource.name === dataSource)
            .map(([id]) => id);
        this.emit({ type: "data-source-rebuilt", dataSource, chartIds });
    }

    async retryChart(chartId: string) {
        const failed = this.cm.failedCharts.take(chartId);
        if (!failed) return;
        failed.element?.remove();
        await this.cm.addChart(failed.dataSource, copyChartConfig(failed.config));
        if (!this.cm.charts[chartId]) {
            this.cm.createInfoAlert("The chart could not be built", { type: "danger", duration: 4000 });
        }
        this.reportRebuilt(failed.dataSource);
    }

    private summary(chartId: string): ChartSummary | undefined {
        const state = this.cm.charts[chartId];
        if (!state) return undefined;
        const { chart } = state;
        return {
            id: chartId,
            title: chart.config.title || chart.config.type,
            type: chart.config.type,
            dataSource: state.dataSource.name,
            description: chart.config.legend || "",
            // every chart shows its reset button while, and only while, it is filtering
            filtering: chart.resetButton.style.display !== "none",
        };
    }

    /** Reports changes to a chart's title and filtering state. */
    watchChart(chartId: string): () => void {
        const chart = this.cm.charts[chartId]?.chart;
        if (!chart) return () => {};
        const report = () => {
            const summary = this.summary(chartId);
            if (summary) this.emit({ type: "chart-changed", chart: summary });
        };
        const observer = new MutationObserver(report);
        observer.observe(chart.title, { childList: true, characterData: true, subtree: true });
        observer.observe(chart.resetButton, { attributes: true, attributeFilter: ["style"] });
        return () => observer.disconnect();
    }

    clearFilter(chartId: string) {
        this.cm.charts[chartId]?.chart.resetButton.click();
    }

    /** A chart's settings, to show in a panel. They belong to this window even if the chart is popped out. */
    settingsPanel(chartId: string): ReactNode {
        const chart = this.cm.charts[chartId]?.chart;
        return chart ? createElement(SettingsDialogComponent, { chart, docked: true }) : null;
    }

    chartPanels(chartId: string): ChartPanelView[] {
        const panels: ChartPanel[] = this.cm.charts[chartId]?.chart.panels() ?? [];
        return panels.map(({ id, label, render }) => ({ id, label, content: render() }));
    }

    columns(dataSource: string): { field: string; name: string; datatype: string }[] {
        const columns = this.data.get(dataSource)?.dataStore.columns ?? [];
        return columns.map(({ field, name, datatype }) => ({ field, name, datatype }));
    }

    /** What the chart's own title bar and menu offer, apart from what the workspace does itself. */
    chartActions(chartId: string): ChartAction[] {
        const chart = this.cm.charts[chartId]?.chart;
        if (!chart) return [];
        const actions: ChartAction[] = [];
        for (const icon of chart.menuSpace.children) {
            const label = iconLabel(icon);
            if (!label || WORKSPACE_OWNED_ICONS.has(label.toLowerCase()) || icon === chart.legendIcon) continue;
            actions.push({
                id: `icon:${label}`,
                label: capitalise(label),
                disabled: false,
                run: (at) => icon.dispatchEvent(clickAt(at)),
            });
        }
        const addItems = (items: LegacyMenuItem[], prefix: string) => {
            for (const item of items) {
                const label = prefix ? `${prefix}: ${item.text}` : capitalise(item.text);
                if (item.subitems) addItems(item.subitems, label);
                else {
                    actions.push({
                        id: `menu:${label}`,
                        label,
                        disabled: !!item.ghosted,
                        run: (at) => item.func?.(clickAt(at)),
                    });
                }
            }
        };
        addItems(chart.contextMenu.setItemFunction(undefined), "");
        return actions;
    }

    /** Copies a chart; the copy is announced by a "chart-added" event. False if it could not be created. */
    async duplicateChart(chartId: string): Promise<boolean> {
        const state = this.cm.charts[chartId];
        if (!state) return false;
        const config = JSON.parse(JSON.stringify(state.chart.getConfig()));
        config.id = getRandomString();
        config.title = `${config.title || config.type} copy`;
        this.copies.set(config.id, chartId);
        try {
            // the copy's computed layers are its own, edited without changing the original's
            await this.cm.addChart(state.dataSource.name, forkChartCopyLayers(this.cm, config), true);
        } catch (error) {
            console.error(`Could not duplicate chart '${chartId}'`, error);
        } finally {
            this.copies.delete(config.id);
        }
        // `addChart` reports some failures only in the pane, which the workspace covers
        const created = !!this.cm.charts[config.id]?.chart;
        if (!created) this.cm.createInfoAlert("The chart could not be duplicated", { type: "danger", duration: 4000 });
        return created;
    }

    /** Hiding a chart puts it back in its pane, which would empty the window of one that is popped out. */
    canHide(chartId: string): boolean {
        return this.isInCard(chartId, "Close the chart’s window before hiding it");
    }

    canFullscreen(chartId: string): boolean {
        return this.isInCard(chartId, "Close the chart’s window before showing it full screen");
    }

    /** Whether a chart is not popped out; tells the user `otherwise` if it is. */
    private isInCard(chartId: string, otherwise: string): boolean {
        const inCard = this.cm.charts[chartId]?.chart.getDiv().ownerDocument === document;
        if (!inCard) this.cm.createInfoAlert(otherwise, { type: "warning", duration: 4000 });
        return inCard;
    }

    deleteChart(chartId: string) {
        const chart = this.cm.charts[chartId]?.chart;
        if (chart) return this.cm.removeChart(chart);
        // a chart that failed to rebuild is only a kept config, which removing it forgets
        this.cm.removeFailedChart(chartId);
        this.emit({ type: "chart-removed", chartId });
    }

    /** The parts of the saved-view candidate (ADR 0026) that the legacy runtime owns. */
    exportView(): ExportedView {
        const panes: Record<string, unknown> = this.cm.viewData?.dataSources ?? {};
        const names = new Set(Object.keys(panes));
        const charts = Object.entries(this.cm.charts).map(([id, { chart, dataSource }]) => {
            names.add(dataSource.name);
            let config: unknown;
            try {
                config = chart.getConfig();
            } catch (error) {
                // a chart that has not finished loading can fail to describe itself
                console.warn("Exporting the config a chart was created with, as it could not be read", error);
                config = chart.config;
            }
            // layout holds the chart's place, so a config holds no position
            const { position, size, gsposition, gssize, location, ...rest } = JSON.parse(JSON.stringify(config));
            return { id, dataSource: dataSource.name, config: rest };
        });
        return {
            dataSources: Object.fromEntries([...names].map((name) => [name, {}])),
            charts,
            links: JSON.parse(JSON.stringify(this.cm.viewData?.links ?? [])),
        };
    }

    subscribe(listener: (event: RuntimeEvent) => void): () => void {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    }

    dataSourceSummaries(): DataSourceSummary[] {
        const computed = this.data.dataSources.map(({ name, dataStore, error }) => ({
            name,
            error,
            label: getDataSourceDisplayName(dataStore),
            columnCount: dataStore.columns.length,
            computed: true,
            filtered: dataStore.filterSize,
            total: dataStore.size,
        }));
        const uncomputed = this.data.uncomputed.map(({ name, columnCount, perSample }) => ({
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

    computeDataSource(dataSource: string): Promise<void> {
        return this.data.compute(dataSource);
    }

    get editable(): boolean {
        return this.cm.config.permission === "edit";
    }

    /** The data sources a chart can be added from: those in the view, as a new chart starts out in a legacy pane. */
    chartSources(): { name: string; label: string }[] {
        return this.data.dataSources
            .filter(({ name }) => this.cm.dsIndex[name]?.contentDiv)
            .map(({ name, dataStore }) => ({ name, label: getDataSourceDisplayName(dataStore) }));
    }

    /** Opens the Add chart dialog; the chart is announced by a "chart-added" event. */
    openAddChart(dataSource: string) {
        const dataStore = this.data.get(dataSource)?.dataStore;
        if (dataStore) new AddChartDialogReact(dataStore);
    }

    async openUpload() {
        const { default: FileUploadDialogReact } = await import("@/charts/dialogs/FileUploadDialogWrapper");
        new FileUploadDialogReact();
    }

    /** Removes the filters on one data source, or on them all. */
    resetFilters(dataSource?: string) {
        for (const { name, dataStore } of this.data.dataSources) {
            if (dataSource === undefined || dataSource === name) dataStore.removeAllFilters();
        }
    }

    openView(viewId: string) {
        this.views.open(viewId);
    }

    /** The element a hosted chart puts its selection tools in; empty if it has none. */
    toolHost(chartId: string): HTMLElement {
        let host = this.toolHosts.get(chartId);
        if (!host) {
            host = document.createElement("div");
            host.className = "workspace-tools";
            this.toolHosts.set(chartId, host);
        }
        return host;
    }

    openGallery() {
        // the gallery belongs to the old menu bar, under the workspace, which opens it when asked
        this.cm.viewManager.setShowGallery(true);
    }

    addView() {
        this.cm.viewManager.checkAndAddView();
    }

    get computed(): ProjectComputed | undefined {
        return this.cm.computed;
    }

    get hasViews(): boolean {
        return !!this.cm.config.all_views;
    }

    /** Saves the view in the old pane layout, with each chart where its pane had it. */
    async saveView() {
        await this.cm.viewManager.saveView();
    }

    saveViewAs() {
        new ViewDialogWrapper("save_as");
    }

    deleteView() {
        new ViewDialogWrapper("delete");
    }

    getTheme(): "dark" | "light" {
        return this.cm.theme === "dark" ? "dark" : "light";
    }

    toggleTheme(): "dark" | "light" {
        const next = this.getTheme() === "dark" ? "light" : "dark";
        this.cm.setTheme(next);
        return next;
    }

    private emit(event: RuntimeEvent) {
        for (const listener of this.listeners) listener(event);
    }

    hostChart(chartId: string, slot: HTMLElement): HostedChart {
        const state = this.cm.charts[chartId];
        if (!state) throw new Error(`Cannot host missing chart '${chartId}'.`);
        const chart = state.chart;
        const div = chart.getDiv();
        const home = div.parentElement;
        const next = div.nextSibling;
        const saved = STYLE_KEYS.map((key) => div.style[key]);
        // a legacy save measures the chart's div: note its place in the pane before the card moves it
        chart.paneGeometry ??= notePaneGeometry(chart, div);

        removeDraggable(div);
        removeResizable(div);
        div.style.position = "absolute";
        div.style.left = "0";
        div.style.top = "0";
        div.style.width = "100%";
        div.style.height = "100%";
        slot.appendChild(div);
        const toolHost = this.toolHost(chartId);
        runInAction(() => {
            chart.observable.toolHost = toolHost;
        });
        // the chart's panels open in the inspector, not in dialogs of their own
        chart.panelHost = { open: (panel: string) => this.emit({ type: "panel-requested", chartId, panel }) };
        // every chart hears of the page leaving full screen. Its card sizes it, so it must not go back
        // to its pane's old size and layout, even while hidden: this outlives the hosting
        chart.onFullscreenExit = () => {};

        let released = false;
        return {
            notifySizeSettled: () => {
                if (!released) chart.setSize();
            },
            release: () => {
                if (released) return;
                released = true;
                runInAction(() => {
                    chart.observable.toolHost = undefined;
                });
                chart.panelHost = undefined;
                const pane = chart.paneGeometry;
                chart.paneGeometry = undefined;
                // the card resized the chart, which recorded the card's size as its own
                if (pane?.size) chart.config.size = [...pane.size];
                // a deleted chart, or one whose view has closed, has no pane to go back to
                if (this.cm.charts[chartId]?.chart !== chart) return;
                STYLE_KEYS.forEach((key, index) => {
                    div.style[key] = saved[index];
                });
                if (home?.isConnected) {
                    home.insertBefore(div, next && next.parentNode === home ? next : null);
                }
            },
        };
    }
}
