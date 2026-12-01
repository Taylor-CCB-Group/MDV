/**
 * PROTOTYPE — compatibility boundary between the workspace and today's ChartManager runtime.
 * Keep legacy objects private so the workspace can outlive this adapter.
 */
import { runInAction } from "mobx";
import { createElement, type ReactNode } from "react";
import type BaseChart from "@/charts/BaseChart";
import type ChartManager from "@/charts/ChartManager";
import AddChartDialogReact from "@/charts/dialogs/AddChartDialogReact";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import SettingsDialogComponent from "@/react/components/SettingsDialogComponent";
import type { Layout12 } from "@/react/prototypes/layoutLab/engine";
import { convertPaneView, type LabChart } from "@/react/prototypes/layoutLab/labShared";
import { removeDraggable, removeResizable } from "@/utilities/Elements";
import { getRandomString } from "@/utilities/Utilities";

export type LegacyChartSummary = {
    id: string;
    title: string;
    type: string;
    dataSource: string;
    /** the author's description of the chart, if there is one */
    description: string;
    /** whether the chart is filtering its data source */
    filtering: boolean;
};

/** Something a chart offers that the workspace has no control of its own for. */
export type LegacyChartAction = { id: string; label: string; disabled: boolean; run(at: Point): void };

/** What `ContextMenu` accepts. */
type LegacyMenuItem = {
    text: string;
    ghosted?: boolean;
    subitems?: LegacyMenuItem[];
    func?: (e: MouseEvent) => void;
};

export type Point = { x: number; y: number };

export type LegacyDataSourceSummary = {
    name: string;
    /** what it is shown as, where that differs from `name` */
    label: string;
    columnCount: number;
    filtered: number;
    total: number;
};

export type LegacyViewSnapshot = {
    viewId: string;
    availableViews: readonly string[];
    dataSources: readonly LegacyDataSourceSummary[];
    charts: readonly LegacyChartSummary[];
    layout: Layout12;
};

export type LegacyRuntimeEvent =
    | { type: "view-loading" | "view-ready" | "data-changed" }
    | { type: "chart-added"; chart: LegacyChartSummary; copyOf?: string }
    | { type: "chart-changed"; chart: LegacyChartSummary }
    | { type: "chart-removed"; chartId: string };

export type HostedLegacyChart = {
    notifySizeSettled(): void;
    release(): void;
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

export class LegacyChartAdapter {
    private listeners = new Set<(event: LegacyRuntimeEvent) => void>();

    /** new chart id to the chart it is a copy of, while the copy loads */
    private copies = new Map<string, string>();
    private toolHosts = new Map<string, HTMLElement>();

    constructor(private readonly cm: ChartManager) {
        const id = `workspace-adapter-${nextListenerId++}`;
        this.cm.addListener(id, (type: string, _cm: ChartManager, value: BaseChart<any>) => {
            if (type === "view_loaded") this.emit({ type: "view-ready" });
            else if (type === "filtered") this.emit({ type: "data-changed" });
            else if (type === "chart_removed") this.emit({ type: "chart-removed", chartId: value.config.id });
            else if (type === "chart_added") {
                const chart = this.summary(value.config.id);
                if (chart) this.emit({ type: "chart-added", chart, copyOf: this.copies.get(chart.id) });
            }
        });
    }

    snapshot(): LegacyViewSnapshot {
        const internalCharts: LabChart[] = Object.entries(this.cm.charts).map(([id, state]) => ({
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
        };
    }

    private summary(chartId: string): LegacyChartSummary | undefined {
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

    /** Shows the chart full screen, as its own title bar button does; Esc leaves. */
    fullscreen(chartId: string) {
        this.cm.charts[chartId]?.chart.fullscreenIcon?.click();
    }

    /** A chart's settings, to show in a panel. They belong to this window even if the chart is popped out. */
    settingsPanel(chartId: string): ReactNode {
        const chart = this.cm.charts[chartId]?.chart;
        return chart ? createElement(SettingsDialogComponent, { chart, docked: true }) : null;
    }

    columns(dataSource: string): { field: string; name: string; datatype: string }[] {
        const columns = this.cm.dsIndex[dataSource]?.dataStore.columns ?? [];
        return columns.map(({ field, name, datatype }) => ({ field, name, datatype }));
    }

    /** What the chart's own title bar and menu offer, apart from what the workspace does itself. */
    chartActions(chartId: string): LegacyChartAction[] {
        const chart = this.cm.charts[chartId]?.chart;
        if (!chart) return [];
        const actions: LegacyChartAction[] = [];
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
            await this.cm.addChart(state.dataSource.name, config, true);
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
        const popped = this.cm.charts[chartId]?.chart.getDiv().ownerDocument !== document;
        if (popped) {
            this.cm.createInfoAlert("Close the chart’s window before hiding it", { type: "warning", duration: 4000 });
        }
        return !popped;
    }

    deleteChart(chartId: string) {
        const chart = this.cm.charts[chartId]?.chart;
        if (chart) this.cm.removeChart(chart);
    }

    /** The parts of the saved-view candidate (ADR 0026) that the legacy runtime owns. */
    exportView() {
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

    subscribe(listener: (event: LegacyRuntimeEvent) => void): () => void {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    }

    dataSourceSummaries(): LegacyDataSourceSummary[] {
        return this.cm.dataSources.map(({ name, dataStore }) => ({
            name,
            label: getDataSourceDisplayName(dataStore),
            columnCount: dataStore.columns.length,
            filtered: dataStore.filterSize,
            total: dataStore.size,
        }));
    }

    get editable(): boolean {
        return this.cm.config.permission === "edit";
    }

    /** The data sources a chart can be added from: those in the view, as a new chart starts out in a legacy pane. */
    chartSources(): { name: string; label: string }[] {
        return this.cm.dataSources
            .filter(({ contentDiv }) => contentDiv)
            .map(({ name, dataStore }) => ({ name, label: getDataSourceDisplayName(dataStore) }));
    }

    /** Opens the Add chart dialog; the chart is announced by a "chart-added" event. */
    openAddChart(dataSource: string) {
        const dataStore = this.cm.dsIndex[dataSource]?.dataStore;
        if (dataStore) new AddChartDialogReact(dataStore);
    }

    async openUpload() {
        const { default: FileUploadDialogReact } = await import("@/charts/dialogs/FileUploadDialogWrapper");
        new FileUploadDialogReact();
    }

    /** Removes the filters on one data source, or on them all. */
    resetFilters(dataSource?: string) {
        for (const { name, dataStore } of this.cm.dataSources) {
            if (dataSource === undefined || dataSource === name) dataStore.removeAllFilters();
        }
    }

    openView(viewId: string) {
        if (viewId === this.cm.viewManager.current_view) return;
        this.emit({ type: "view-loading" });
        this.cm.changeView(viewId);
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

    addView() {
        this.cm.viewManager.checkAndAddView();
    }

    getTheme(): "dark" | "light" {
        return this.cm.theme === "dark" ? "dark" : "light";
    }

    toggleTheme(): "dark" | "light" {
        const next = this.getTheme() === "dark" ? "light" : "dark";
        this.cm.setTheme(next);
        return next;
    }

    private emit(event: LegacyRuntimeEvent) {
        for (const listener of this.listeners) listener(event);
    }

    hostChart(chartId: string, slot: HTMLElement): HostedLegacyChart {
        const state = this.cm.charts[chartId];
        if (!state) throw new Error(`Cannot host missing chart '${chartId}'.`);
        const chart = state.chart;
        const div = chart.getDiv();
        const home = div.parentElement;
        const next = div.nextSibling;
        const saved = STYLE_KEYS.map((key) => div.style[key]);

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
        // leaving full screen: fill the card again, rather than the pane's old size and layout
        chart.onFullscreenExit = () => {
            // every chart hears of it, including one that is in its own window
            if (div.parentElement !== slot) return;
            div.style.width = "100%";
            div.style.height = "100%";
            requestAnimationFrame(() => chart.setSize());
        };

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
                chart.onFullscreenExit = undefined;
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
