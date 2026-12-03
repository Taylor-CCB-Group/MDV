/**
 * PROTOTYPE — reads a legacy pane view, for the grid (`convertPaneView`) and for tiling (`panesOf`).
 * Read it before any chart is hosted: being resized changes the size in a chart's config.
 */
import type BaseChart from "@/charts/BaseChart";
import type ChartManager from "@/charts/ChartManager";
import { COLS, compact, GAP_PX, type Item, type Layout12, ROW_PX, toLayout } from "@/react/layout/engine";
import type { Pane, Placed } from "@/react/layout/tiling";

/** A chart of the legacy runtime, with the data source whose pane it is in. */
export type LegacyChart = {
    id: string;
    title: string;
    dsName: string;
    chart: BaseChart<any>;
};

/** gridstack rows in MDV are ~150 px (`GridstackManager.getGrid`), about three lab rows. */
const GS_ROW_PX = 150;

/**
 * Converts a pane view as it opens (ADR 0026): pane by pane in the old left-to-right order,
 * within a pane top to bottom then left to right; each chart keeps its width relative to its
 * pane and is packed row by row into 12 columns, then pulled up so no gaps are left.
 */
export function convertPaneView(cm: ChartManager, charts: readonly LegacyChart[]): Layout12 {
    const panes = (cm.viewData?.dataSources ?? {}) as Record<string, { layout?: string } | undefined>;
    const order = [...Object.keys(panes)];
    for (const c of charts) if (!order.includes(c.dsName)) order.push(c.dsName);

    type Rel = { id: string; top: number; left: number; w: number; hPx: number };
    const sequence: Rel[] = [];
    for (const ds of order) {
        const inPane = charts.filter((c) => c.dsName === ds);
        const grid = panes[ds]?.layout === "gridstack";
        // pixel layouts were saved at whatever width the author's screen had: measure from that
        const paneW = Math.max(
            600,
            ...inPane.map(({ chart }) => (chart.config.position?.[0] ?? 0) + (chart.config.size?.[0] ?? 0)),
        );
        const rels = inPane.map(({ id, chart }): Rel => {
            const cfg = chart.config;
            if (grid && cfg.gsposition && cfg.gssize) {
                const [gx, gy] = cfg.gsposition;
                const [gw, gh] = cfg.gssize;
                return { id, left: gx / COLS, top: gy * GS_ROW_PX, w: gw / COLS, hPx: gh * GS_ROW_PX };
            }
            const [left, top] = cfg.position ?? [0, 0];
            const [width, height] = cfg.size ?? [400, 300];
            return { id, left: left / paneW, top, w: width / paneW, hPx: height };
        });
        rels.sort((a, b) => a.top - b.top || a.left - b.left || (a.id < b.id ? -1 : 1));
        sequence.push(...rels);
    }

    const items: Item[] = [];
    let cx = 0;
    let cy = 0;
    let rowH = 0;
    for (const r of sequence) {
        const w = Math.max(2, Math.min(COLS, Math.round(r.w * COLS)));
        const h = Math.max(3, Math.round((r.hPx + GAP_PX) / (ROW_PX + GAP_PX)));
        if (cx + w > COLS) {
            cx = 0;
            cy += rowH;
            rowH = 0;
        }
        items.push({ i: r.id, x: cx, y: cy, w, h });
        cx += w;
        rowH = Math.max(rowH, h);
    }
    return toLayout(compact(items, COLS));
}

/** Where a chart is in its pane. A hosted chart's config has its card's size, so the pane's is noted on hosting. */
function paneOf(chart: BaseChart<any>): { position?: number[]; size?: number[] } {
    const { position, size } = chart.config;
    return { position: chart.paneGeometry?.position ?? position, size: chart.paneGeometry?.size ?? size };
}

export function panesOf(cm: ChartManager, charts: readonly LegacyChart[]): Pane[] {
    const saved: Record<string, { layout?: string; panelWidth?: number } | undefined> = cm.viewData?.dataSources ?? {};
    const names = new Set([...Object.keys(saved), ...charts.map(({ dsName }) => dsName)]);
    const panes = [...names]
        .map((name) => {
            const own = charts.filter(({ dsName }) => dsName === name);
            const width = Math.max(
                600,
                ...own.map(({ chart }) => (paneOf(chart).position?.[0] ?? 0) + (paneOf(chart).size?.[0] ?? 0)),
            );
            const grid = saved[name]?.layout === "gridstack";
            const placed = own.map(({ id, chart }): Placed => {
                const { config } = chart;
                if (grid && config.gsposition && config.gssize) {
                    const unit = width / COLS;
                    const [x, y] = config.gsposition;
                    const [w, h] = config.gssize;
                    return { id, x: x * unit, y: y * GS_ROW_PX, w: w * unit, h: h * GS_ROW_PX };
                }
                const [x = 0, y = 0] = paneOf(chart).position ?? [];
                const [w = 0, h = 0] = paneOf(chart).size ?? [];
                return { id, x, y, w: w > 0 ? w : 400, h: h > 0 ? h : 300 };
            });
            return { charts: placed, width, share: saved[name]?.panelWidth };
        })
        .filter((pane) => pane.charts.length > 0);
    const shared = panes.every(({ share }) => share);
    return panes.map(({ charts, width, share }) => ({ charts, size: (shared && share) || width }));
}
