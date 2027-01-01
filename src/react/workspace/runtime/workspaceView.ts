/**
 * Workspace views (ADR 0028) to and from what the runtime builds from: each datasource's charts, as
 * a pane view has them, and the layout the workspace opens with. Highlights are not saved yet: a
 * saved view has none, and opening one clears them.
 */
import {
    WORKSPACE_VIEW_VERSION,
    type WorkspaceLayout,
    type WorkspaceView,
    WorkspaceViewSchema,
} from "@/charts/schemas/WorkspaceViewSchema";
import { COLS, compact, findSpot, type Layout12, type Rect, toItems, toLayout } from "@/react/layout/engine";
import { type Pane, type Tiling, tileIds, withoutTile, withTile } from "@/react/layout/tiling";
import type { PaneView, SavedChartConfig } from "./paneView";

/** A chart as the runtime saves it: its id, the datasource it shows, and its config without a pane position. */
export type ChartToSave = { id: string; dataSource: string; config: SavedChartConfig };

/** How the workspace arranges a view's charts, beyond their places on the grid. */
export type Arrangement = {
    mode: WorkspaceLayout["mode"];
    tiling?: Tiling;
    hidden: Layout12;
    locked: string[];
};

export const EMPTY_LAYOUT: WorkspaceLayout = { mode: "grid", grid: {}, tiling: null, hidden: {}, locked: [] };

/** A view's workspace copy, as opened: with the image it was saved with, if it has one. */
export type OpenedView = { view: PaneView; layout: WorkspaceLayout; image?: string };

/**
 * Reads a view's workspace copy. A view a newer MDV saved, or one that is not valid, is refused with
 * the reason, rather than misread.
 */
export function readWorkspaceView(raw: unknown): OpenedView | { error: string } {
    const version = typeof raw === "object" && raw !== null && "version" in raw ? raw.version : undefined;
    if (typeof version === "number" && version > WORKSPACE_VIEW_VERSION) {
        return { error: "This view was saved by a newer MDV, and can't be opened here" };
    }
    const parsed = WorkspaceViewSchema.safeParse(raw);
    if (!parsed.success) return { error: "This view's saved copy is not valid, and can't be opened" };
    const { charts, layout, links, viewImage } = parsed.data;
    // without prototypes: a datasource may be called "constructor"
    const dataSources: PaneView["dataSources"] = Object.create(null);
    const initialCharts: PaneView["initialCharts"] = Object.create(null);
    for (const { id, data, config } of charts) {
        dataSources[data.dataSource] ??= {};
        (initialCharts[data.dataSource] ??= []).push({ ...config, id });
    }
    return { view: { dataSources, initialCharts, links }, layout, ...(viewImage ? { image: viewImage } : {}) };
}

/**
 * The view to save, checked against the format. Links without a type cannot be saved, and are left
 * out and counted. Grid places are whole cells, at least one wide and high. Its thumbnail
 * (`viewImage`) is added once it is taken.
 */
export function toWorkspaceView(
    charts: readonly ChartToSave[],
    links: readonly unknown[],
    layout: WorkspaceLayout,
): { view: WorkspaceView; droppedLinks: number } | { error: string } {
    const typed = links.filter(hasType);
    const view = {
        version: WORKSPACE_VIEW_VERSION,
        charts: charts.map(({ id, dataSource, config }) => ({ id, data: { dataSource }, config })),
        layout: {
            ...layout,
            grid: wholeCells(layout.grid),
            hidden: wholeCells(layout.hidden),
        },
        highlights: [],
        links: typed,
    };
    const parsed = WorkspaceViewSchema.safeParse(view);
    if (!parsed.success) {
        const issue = parsed.error.issues[0];
        return { error: `${issue.path.join(".") || "view"}: ${issue.message}` };
    }
    return { view: parsed.data, droppedLinks: links.length - typed.length };
}

function hasType(link: unknown): link is { type: string } {
    return typeof link === "object" && link !== null && "type" in link && typeof link.type === "string";
}

function wholeCells(layout: Readonly<Record<string, Rect>>): Record<string, Rect> {
    return Object.fromEntries(
        Object.entries(layout).map(([id, { x, y, w, h }]) => [
            id,
            {
                x: Math.max(0, Math.round(x)),
                y: Math.max(0, Math.round(y)),
                w: Math.max(1, Math.round(w)),
                h: Math.max(1, Math.round(h)),
            },
        ]),
    );
}

/**
 * The saved layout for the charts the view has now: places of charts it no longer has are dropped,
 * and a chart without one is placed in the first free spot, and given a tile.
 */
export function savedLayoutFor(
    layout: WorkspaceLayout,
    chartIds: readonly string[],
): { grid: Layout12; arrangement: Arrangement } {
    const ids = new Set(chartIds);
    const hidden = only(layout.hidden, ids);
    const locked = layout.locked.filter((id) => ids.has(id) && !hidden[id]);
    let items = compact(toItems(only(layout.grid, ids)), COLS, new Set(locked));
    let tiling: Tiling | undefined = layout.tiling ?? undefined;
    for (const id of tiling ? tileIds(tiling.root) : []) {
        if (!ids.has(id) && tiling) tiling = withoutTile(tiling, id);
    }
    for (const id of chartIds) {
        if (hidden[id]) continue;
        if (!items.some(({ i }) => i === id)) {
            const size = { w: 4, h: 7 };
            items = [...items, { i: id, ...findSpot(items, size.w, size.h, COLS), ...size }];
        }
        if (tiling && !tileIds(tiling.root).includes(id)) tiling = withTile(tiling, id);
    }
    return { grid: toLayout(items), arrangement: { mode: layout.mode, tiling, hidden, locked } };
}

function only(layout: Readonly<Record<string, Rect>>, ids: ReadonlySet<string>): Layout12 {
    return Object.fromEntries(Object.entries(layout).filter(([id]) => ids.has(id)));
}

/**
 * The grid as one pane, for a view saved before it was ever tiled: it is tiled from this when it
 * first is, as a pane view is from its panes. Cells are given in pixels, as panes are.
 */
export function gridAsPanes(grid: Layout12): Pane[] {
    const charts = Object.entries(grid).map(([id, { x, y, w, h }]) => ({
        id,
        x: x * 100,
        y: y * 50,
        w: w * 100,
        h: h * 50,
    }));
    return charts.length ? [{ size: 1, charts }] : [];
}
