import type { FieldName } from "@/charts/charts";
import { type FieldSpec, type FieldSpecs, flattenFields } from "@/lib/columnTypeHelpers";
import {
    adaptMultiLineConfig,
    keepBrushes,
    MULTI_LINE_REACT_TYPE,
    type MultiLineBrushes,
    type MultiLineConfig,
    type SavedMultiLineConfig,
} from "./multiLineConfig";

/**
 * Merging sibling multi-line charts into one grid chart: a view with a chart per value (one per
 * marker, say) that share their categories and density settings becomes one chart with a cell per
 * value. Never automatic; the user chooses it (see `ViewManager.mergeMultiLineCharts`).
 */

type Pair = [number, number];

/** Where a chart is, as a view saves it: in pixels, and in grid units with the gridstack layout. */
export type ChartPlacement = { size: Pair; position?: Pair; gssize?: Pair; gsposition?: Pair };

/** A chart config as a view saves it; only multi-line charts are read further. */
export type ViewChartConfig = { id: string; type: string };

type MergeableConfig = SavedMultiLineConfig & ChartPlacement;

export type MultiLineMerge = {
    /** The charts to replace, in visual order (top-left first), as they were given. */
    charts: readonly MergeableConfig[];
    /** The chart that replaces them: it takes the first chart's id. */
    config: MultiLineConfig & ChartPlacement;
};

/** The settings that charts must share to be merged: those the cells of one chart share. */
const SHARED_SETTINGS = ["scaletrim", "band_width", "intervals", "stacked", "fill", "share_x"] as const;

/** Either type, as the legacy one converts to the React one when a view loads. */
function isMultiLineConfig(config: ViewChartConfig): config is MergeableConfig {
    return config.type === MULTI_LINE_REACT_TYPE || config.type === "multi_line_chart";
}

/** What charts that can be merged have in common; undefined for one that can't be merged. */
function mergeKey(config: MultiLineConfig): string | undefined {
    if (!config.categories || config.values.length === 0) return undefined;
    return JSON.stringify([config.categories, ...SHARED_SETTINGS.map((key) => config[key])]);
}

type Rect = { x: number; y: number; w: number; h: number };

function isPair(value: unknown): value is Pair {
    return Array.isArray(value) && value.length === 2 && value.every(Number.isFinite);
}

/** A chart's rectangle, in grid units with the gridstack layout and pixels otherwise. */
function rectOf(config: ChartPlacement, gridstack: boolean): Rect | undefined {
    const [position, size] = gridstack ? [config.gsposition, config.gssize] : [config.position, config.size];
    if (!isPair(position) || !isPair(size)) return undefined;
    return { x: position[0], y: position[1], w: size[0], h: size[1] };
}

/**
 * Items in reading order: rows top to bottom, each left to right. A chart starts a new row unless
 * its top is in the upper half of the row's first chart, so charts dragged a few pixels out of
 * line still read as one row. Without a rectangle for each, they stay in the order given.
 */
function inVisualOrder<T>(items: readonly T[], rects: readonly (Rect | undefined)[]): T[] {
    const placed = items.map((item, i) => ({ item, rect: rects[i] }));
    if (!placed.every((p): p is { item: T; rect: Rect } => p.rect !== undefined)) return [...items];
    const byTop = [...placed].sort((a, b) => a.rect.y - b.rect.y || a.rect.x - b.rect.x);
    const rows: { top: number; height: number; members: typeof byTop }[] = [];
    for (const p of byTop) {
        const row = rows.at(-1);
        if (row && p.rect.y < row.top + row.height / 2) row.members.push(p);
        else rows.push({ top: p.rect.y, height: p.rect.h, members: [p] });
    }
    return rows.flatMap((row) => row.members.sort((a, b) => a.rect.x - b.rect.x).map((p) => p.item));
}

/** The rectangle that covers all of them, or undefined if any has none. */
function bounds(rects: readonly (Rect | undefined)[]): { position: Pair; size: Pair } | undefined {
    if (!rects.every((r): r is Rect => r !== undefined) || rects.length === 0) return undefined;
    const x = Math.min(...rects.map((r) => r.x));
    const y = Math.min(...rects.map((r) => r.y));
    const right = Math.max(...rects.map((r) => r.x + r.w));
    const bottom = Math.max(...rects.map((r) => r.y + r.h));
    return { position: [x, y], size: [right - x, bottom - y] };
}

const specKey = (spec: FieldSpec) => (typeof spec === "string" ? spec : JSON.stringify(spec));

/** Each chart's values in turn, without repeats. */
function unionValues(configs: readonly MultiLineConfig[]): FieldSpecs {
    const seen = new Set<string>();
    const values: FieldSpecs = [];
    for (const spec of configs.flatMap((c) => c.values)) {
        const key = specKey(spec);
        if (seen.has(key)) continue;
        seen.add(key);
        values.push(spec);
    }
    return values;
}

/** Every chart's brushes, the first chart's winning where two brush the same value. */
function unionBrushes(configs: readonly MultiLineConfig[], fields: readonly FieldName[]): MultiLineBrushes {
    const brushes: MultiLineBrushes = {};
    for (const config of configs) {
        for (const [field, range] of Object.entries(config.brush)) {
            if (range && !brushes[field]) brushes[field] = range;
        }
    }
    return keepBrushes(brushes, fields);
}

export type MergeOptions = {
    /** Whether the charts are laid out by gridstack, which keeps positions in grid units. */
    gridstack?: boolean;
    /** A column's display name, for the merged chart's title. */
    getName?: (field: FieldName) => string;
};

function mergeGroup(group: readonly MergeableConfig[], { gridstack = false, getName }: MergeOptions): MultiLineMerge {
    const ordered = inVisualOrder(
        group,
        group.map((c) => rectOf(c, gridstack)),
    );
    const adapted = ordered.map(adaptMultiLineConfig);
    const first = adapted[0];
    const values = unionValues(adapted);
    const titles = new Set(ordered.map((c) => c.title));
    const [title] = titles;
    const categories = first.categories ?? "";
    const config: MultiLineConfig & ChartPlacement = {
        ...first,
        title: titles.size === 1 && title ? title : `Densities by ${getName?.(categories) ?? categories}`,
        values,
        grid: { by: "values" },
        brush: unionBrushes(adapted, flattenFields(values)),
        // each cell is labelled with its value; a single chart's label was its value's name
        axis: { ...first.axis, x: { ...first.axis.x, label: null } },
    };
    const px = bounds(ordered.map((c) => rectOf(c, false)));
    if (px) {
        config.position = px.position;
        config.size = px.size;
    }
    const grid = bounds(ordered.map((c) => rectOf(c, true)));
    if (grid) {
        config.gsposition = grid.position;
        config.gssize = grid.size;
    }
    return { charts: ordered, config };
}

/**
 * Groups of a datasource's multi-line charts that could be one chart: those with the same
 * categories and density settings (trim, band width, intervals, stacked, fill, shared x). Each
 * merge gives one chart whose values are all of theirs in visual order, a cell each, with all of
 * their brushes, and which covers the space they took (from the first chart's top-left when they
 * are laid out as a grid). Charts on their own, or of other types, are left out.
 *
 * Configs are read as a view saves them, so legacy `multi_line_chart`s are converted first.
 */
export function findMultiLineMerges(configs: readonly ViewChartConfig[], options: MergeOptions = {}): MultiLineMerge[] {
    const groups = new Map<string, MergeableConfig[]>();
    for (const config of configs) {
        if (!isMultiLineConfig(config)) continue;
        const key = mergeKey(adaptMultiLineConfig(config));
        if (key === undefined) continue;
        const group = groups.get(key);
        if (group) group.push(config);
        else groups.set(key, [config]);
    }
    return [...groups.values()].filter((group) => group.length > 1).map((group) => mergeGroup(group, options));
}
