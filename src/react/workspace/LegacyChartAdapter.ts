/**
 * PROTOTYPE — compatibility boundary between the workspace and today's ChartManager runtime.
 * Keep legacy objects private so the workspace can outlive this adapter.
 */
import type ChartManager from "@/charts/ChartManager";
import type { Layout12 } from "@/react/prototypes/layoutLab/engine";
import { convertPaneView, type LabChart } from "@/react/prototypes/layoutLab/labShared";
import { removeDraggable, removeResizable } from "@/utilities/Elements";

export type LegacyChartSummary = {
    id: string;
    title: string;
    type: string;
    dataSource: string;
};

export type LegacyViewSnapshot = {
    viewId: string;
    charts: readonly LegacyChartSummary[];
    layout: Layout12;
};

export type LegacyRuntimeEvent = "view-ready" | "chart-added" | "chart-removed";

export type HostedLegacyChart = {
    notifySizeSettled(): void;
    release(): void;
};

const STYLE_KEYS = ["position", "left", "top", "width", "height"] as const;
let nextListenerId = 0;

export class LegacyChartAdapter {
    constructor(private readonly cm: ChartManager) {}

    snapshot(): LegacyViewSnapshot {
        const internalCharts: LabChart[] = Object.entries(this.cm.charts).map(([id, state]) => ({
            id,
            title: state.chart.config.title || state.chart.config.type,
            dsName: state.dataSource.name,
            chart: state.chart,
        }));
        return {
            viewId: this.cm.viewManager.current_view,
            charts: internalCharts.map(({ id, title, dsName, chart }) => ({
                id,
                title,
                type: chart.config.type,
                dataSource: dsName,
            })),
            layout: convertPaneView(this.cm, internalCharts),
        };
    }

    subscribe(listener: (event: LegacyRuntimeEvent) => void): () => void {
        const id = `workspace-adapter-${nextListenerId++}`;
        this.cm.addListener(id, (type: string) => {
            if (type === "view_loaded") listener("view-ready");
            else if (type === "chart_added") listener("chart-added");
            else if (type === "chart_removed") listener("chart-removed");
        });
        return () => this.cm.removeListener(id);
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
