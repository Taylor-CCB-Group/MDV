/**
 * PROTOTYPE — compatibility boundary between the workspace and today's ChartManager runtime.
 * Keep legacy objects private so the workspace can outlive this adapter.
 */
import type ChartManager from "@/charts/ChartManager";
import type { Layout12 } from "@/react/prototypes/layoutLab/engine";
import { convertPaneView, type LabChart } from "@/react/prototypes/layoutLab/labShared";
import { removeDraggable, removeResizable } from "@/utilities/Elements";

export type LegacySelectionTool = "Pan" | "Rectangle" | "Polygon" | "Freehand" | "Modify";

export type LegacyChartSummary = {
    id: string;
    title: string;
    type: string;
    dataSource: string;
    selectionTools: readonly LegacySelectionTool[];
};

export type LegacyDataSourceSummary = {
    name: string;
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

export type LegacyRuntimeEvent = "view-loading" | "view-ready" | "chart-added" | "chart-removed" | "data-changed";

export type HostedLegacyChart = {
    notifySizeSettled(): void;
    release(): void;
};

const STYLE_KEYS = ["position", "left", "top", "width", "height"] as const;
const SELECTION_TOOLS: readonly LegacySelectionTool[] = ["Pan", "Rectangle", "Polygon", "Freehand", "Modify"];
let nextListenerId = 0;

export class LegacyChartAdapter {
    private listeners = new Set<(event: LegacyRuntimeEvent) => void>();

    constructor(private readonly cm: ChartManager) {
        const id = `workspace-adapter-${nextListenerId++}`;
        this.cm.addListener(id, (type: string) => {
            if (type === "view_loaded") this.emit("view-ready");
            else if (type === "chart_added") this.emit("chart-added");
            else if (type === "chart_removed") this.emit("chart-removed");
            else if (type === "filtered") this.emit("data-changed");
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
            charts: internalCharts.map(({ id, title, dsName, chart }) => ({
                id,
                title,
                type: chart.config.type,
                dataSource: dsName,
                selectionTools: this.selectionTools(id),
            })),
            layout: convertPaneView(this.cm, internalCharts),
        };
    }

    subscribe(listener: (event: LegacyRuntimeEvent) => void): () => void {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    }

    dataSourceSummaries(): LegacyDataSourceSummary[] {
        return this.cm.dataSources.map(({ name, dataStore }) => ({
            name,
            filtered: dataStore.filterSize,
            total: dataStore.size,
        }));
    }

    openView(viewId: string) {
        if (viewId === this.cm.viewManager.current_view) return;
        this.emit("view-loading");
        this.cm.changeView(viewId);
    }

    selectionTools(chartId: string): LegacySelectionTool[] {
        const div = this.cm.charts[chartId]?.chart?.getDiv();
        if (!div) return [];
        return SELECTION_TOOLS.filter((tool) => div.querySelector(`button[aria-label="${tool}"]`));
    }

    activateSelectionTool(chartId: string, tool: LegacySelectionTool): boolean {
        const div = this.cm.charts[chartId]?.chart?.getDiv();
        const button = div?.querySelector(`button[aria-label="${tool}"]`);
        if (!(button instanceof HTMLButtonElement)) return false;
        button.click();
        return true;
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

        let released = false;
        return {
            notifySizeSettled: () => {
                if (!released) chart.setSize();
            },
            release: () => {
                if (released) return;
                released = true;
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
