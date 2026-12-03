/**
 * PROTOTYPE (layout lab) — throwaway. The lab's charts, and saving its grid layout. The engines and
 * the pane conversion it compares are the workspace's, in `src/react/layout/` and its legacy folder.
 */
import type ChartManager from "@/charts/ChartManager";
import type { Layout12 } from "@/react/layout/engine";
import type { LegacyChart } from "@/react/workspace/legacy/convertPaneView";

export type LabChart = LegacyChart;

export function collectCharts(cm: ChartManager): LabChart[] {
    return Object.entries(cm.charts).map(([id, state]) => ({
        id,
        title: state.chart.config.title || state.chart.config.type,
        dsName: state.dataSource.name,
        chart: state.chart,
    }));
}

/* ---------------- saving (stands in for views_v2.json) ---------------- */

export const storageKey = (cm: ChartManager) =>
    `mdv.layoutLab.v2:${window.location.pathname}:${cm.viewManager?.current_view ?? ""}`;

export function loadSaved(cm: ChartManager): Layout12 | null {
    try {
        const raw = window.localStorage.getItem(storageKey(cm));
        const parsed = raw ? JSON.parse(raw) : null;
        return parsed?.version === 2 ? parsed.layout : null;
    } catch {
        return null;
    }
}

export function save(cm: ChartManager, layout: Layout12) {
    try {
        window.localStorage.setItem(storageKey(cm), JSON.stringify({ version: 2, layout }));
    } catch (error) {
        console.warn("layout lab: could not save", error);
    }
}

export function clearSaved(cm: ChartManager) {
    try {
        window.localStorage.removeItem(storageKey(cm));
    } catch {
        /* nothing to clear */
    }
}
