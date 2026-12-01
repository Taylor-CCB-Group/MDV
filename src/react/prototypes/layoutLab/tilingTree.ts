/**
 * PROTOTYPE (layout lab) — the first tiling of a view, built from its old panes rather than from the
 * 12-column grid, which has already flattened panes into rows. Panes become columns, and each is cut
 * wherever a straight line passes between its charts. It is plain data, so any tiling library can
 * be given it.
 */
import type ChartManager from "@/charts/ChartManager";
import type { Rect } from "./engine";
import type { LabChart } from "./labShared";

/** A chart, or a split of the space it is given: `sizes` are percentages. */
export type Tile = string | TileSplit;
export type TileSplit = { split: "row" | "column"; sizes: number[]; children: Tile[] };
/** `height` is what the tiles need; more than the canvas has means it scrolls. */
export type Tiling = { root: Tile; height: number };

type Placed = Rect & { id: string };
/** `size` is the pane's share of the width, in any unit all the panes use. */
export type Pane = { size: number; charts: Placed[] };
type Split = { split: "row" | "column"; sizes: number[]; children: Node[] };
type Node = Placed | Split;

export const MIN_TILE = { width: 200, height: 180 };
const MAX_TILE_HEIGHT = 700;
/** A tall view has its charts made shorter, though not below the minimum, to stay within this many screens. */
const MAX_SCREENS = 3;
const GS_ROW_PX = 150;
/** Charts may overlap this much and still be cut apart; the least that works is used. */
const TOLERANCES = [8, 30, 60];
const AXES = [
    { split: "column", at: "y", size: "h" },
    { split: "row", at: "x", size: "w" },
] as const;
type Axis = (typeof AXES)[number];

const total = (list: readonly number[]) => list.reduce((sum, n) => sum + n, 0);
const isSplit = (node: Node): node is Split => "split" in node;

export function panesOf(cm: ChartManager, charts: readonly LabChart[]): Pane[] {
    const saved: Record<string, { layout?: string; panelWidth?: number } | undefined> = cm.viewData?.dataSources ?? {};
    const names = new Set([...Object.keys(saved), ...charts.map(({ dsName }) => dsName)]);
    const panes = [...names]
        .map((name) => {
            const own = charts.filter(({ dsName }) => dsName === name);
            const width = Math.max(
                600,
                ...own.map(({ chart: { config } }) => (config.position?.[0] ?? 0) + (config.size?.[0] ?? 0)),
            );
            const grid = saved[name]?.layout === "gridstack";
            const placed = own.map(({ id, chart: { config } }): Placed => {
                if (grid && config.gsposition && config.gssize) {
                    const unit = width / 12;
                    const [x, y] = config.gsposition;
                    const [w, h] = config.gssize;
                    return { id, x: x * unit, y: y * GS_ROW_PX, w: w * unit, h: h * GS_ROW_PX };
                }
                const [x = 0, y = 0] = config.position ?? [];
                const [w = 0, h = 0] = config.size ?? [];
                return { id, x, y, w: w > 0 ? w : 400, h: h > 0 ? h : 300 };
            });
            return { charts: placed, width, share: saved[name]?.panelWidth };
        })
        .filter((pane) => pane.charts.length > 0);
    const shared = panes.every(({ share }) => share);
    return panes.map(({ charts, width, share }) => ({ charts, size: (shared && share) || width }));
}

function extent(charts: readonly Placed[], { at, size }: Axis) {
    const from = Math.min(...charts.map((c) => c[at]));
    return { from, to: Math.max(...charts.map((c) => c[at] + c[size])) };
}

const lengthOf = (charts: readonly Placed[], axis: Axis) => {
    const { from, to } = extent(charts, axis);
    return to - from;
};

/** Groups of charts that lines across an axis separate, in order. */
function cut(charts: readonly Placed[], { at, size }: Axis, tolerance: number): Placed[][] {
    const groups: Placed[][] = [];
    let end = Number.NEGATIVE_INFINITY;
    for (const chart of [...charts].sort((a, b) => a[at] - b[at])) {
        const last = groups.at(-1);
        if (last && chart[at] < end - tolerance) last.push(chart);
        else groups.push([chart]);
        end = Math.max(end, chart[at] + chart[size]);
    }
    return groups;
}

/** When no line passes between the charts, the one that crosses them least. */
function leastCrossing(charts: readonly Placed[]) {
    let best: { crossed: number; axis: Axis; groups: Placed[][] } | undefined;
    for (const axis of AXES) {
        const { at, size } = axis;
        const { from, to } = extent(charts, axis);
        for (const line of charts.flatMap((c) => [c[at], c[at] + c[size]])) {
            const groups = [
                charts.filter((c) => c[at] + c[size] / 2 < line),
                charts.filter((c) => c[at] + c[size] / 2 >= line),
            ];
            if (line <= from + 20 || line >= to - 20 || groups.some((g) => !g.length)) continue;
            const crossing = charts.map((c) => Math.max(0, Math.min(line - c[at], c[at] + c[size] - line)));
            const crossed = total(crossing) / (to - from);
            if (!best || crossed < best.crossed) best = { crossed, axis, groups };
        }
    }
    return best;
}

function build(charts: readonly Placed[]): Node {
    if (charts.length === 1) return charts[0];
    const along = (axis: Axis, groups: Placed[][]): Split => ({
        split: axis.split,
        sizes: groups.map((group) => lengthOf(group, axis)),
        children: groups.map(build),
    });
    for (const tolerance of TOLERANCES) {
        for (const axis of AXES) {
            const groups = cut(charts, axis, tolerance);
            if (groups.length > 1) return along(axis, groups);
        }
    }
    const best = leastCrossing(charts);
    if (best) return along(best.axis, best.groups);
    // all in one place: side by side in a square, so that none is hidden
    const perRow = Math.ceil(Math.sqrt(charts.length));
    const rows: Node[] = [];
    for (let i = 0; i < charts.length; i += perRow) rows.push(equal("row", charts.slice(i, i + perRow)));
    return equal("column", rows);
}

function equal(split: Split["split"], children: Node[]): Node {
    return children.length === 1 ? children[0] : { split, sizes: children.map(() => 1), children };
}

function minWidth(node: Node): number {
    if (!isSplit(node)) return MIN_TILE.width;
    const mins = node.children.map(minWidth);
    return node.split === "row" ? total(mins) : Math.max(...mins);
}

/** Shares out a row's width, giving no child less than its minimum. */
function widthsOf({ sizes, children }: Split, width: number): number[] {
    const mins = children.map(minWidth);
    let widths = sizes.map((size) => (width * size) / total(sizes));
    for (let i = 0; i < children.length; i++) {
        const atMin = widths.map((w, n) => w <= mins[n]);
        const free = width - total(mins.filter((_, n) => atMin[n]));
        const shares = total(sizes.filter((_, n) => !atMin[n]));
        widths = sizes.map((size, n) => (atMin[n] ? mins[n] : (free * size) / shares));
    }
    return widths;
}

/** Breaks rows that are too narrow for their charts into two. */
function wrap(node: Node, width: number): Node {
    if (!isSplit(node)) return node;
    const { split, sizes, children } = node;
    if (split === "column") return { ...node, children: children.map((child) => wrap(child, width)) };
    if (minWidth(node) > width && children.length > 1) {
        const half = Math.ceil(children.length / 2);
        const part = (from: number, to: number): Node =>
            to - from === 1
                ? children[from]
                : { split, sizes: sizes.slice(from, to), children: children.slice(from, to) };
        return wrap(equal("column", [part(0, half), part(half, children.length)]), width);
    }
    const widths = widthsOf(node, width);
    return { ...node, children: children.map((child, n) => wrap(child, widths[n])) };
}

/** The height a node needs at a width. Charts keep their shape, made shorter by `scale`, within limits. */
function heightOf(node: Node, width: number, scale: number): number {
    if (!isSplit(node)) {
        const natural = node.h * Math.min(1, width / node.w) * scale;
        return Math.max(MIN_TILE.height, Math.min(MAX_TILE_HEIGHT, natural));
    }
    const { split, children } = node;
    if (split === "column") return total(children.map((child) => heightOf(child, width, scale)));
    const widths = widthsOf(node, width);
    return Math.max(...children.map((child, n) => heightOf(child, widths[n], scale)));
}

function toTile(node: Node, width: number, scale: number): Tile {
    if (!isSplit(node)) return node.id;
    const { split, children } = node;
    const row = split === "row";
    const widths = row ? widthsOf(node, width) : children.map(() => width);
    const lengths = row ? widths : children.map((child) => heightOf(child, width, scale));
    const result: TileSplit = { split, sizes: [], children: [] };
    children.forEach((child, n) => {
        const size = (100 * lengths[n]) / total(lengths);
        const tile = toTile(child, widths[n], scale);
        // a split inside one of its own direction is the same as having its parts here
        if (typeof tile !== "string" && tile.split === split) {
            result.children.push(...tile.children);
            result.sizes.push(...tile.sizes.map((part) => (part * size) / 100));
        } else {
            result.children.push(tile);
            result.sizes.push(size);
        }
    });
    return result;
}

/** The first tiling of some panes on a canvas, or undefined if they hold no charts. */
export function tilePanes(panes: readonly Pane[], canvas: { width: number; height: number }): Tiling | undefined {
    const used = panes.filter(({ charts }) => charts.length > 0);
    if (!used.length) return undefined;
    const built = used.map(({ charts }) => build(charts));
    const all: Node =
        built.length === 1 ? built[0] : { split: "row", sizes: used.map(({ size }) => size), children: built };
    const root = wrap(all, canvas.width);
    let scale = 1;
    while (scale > 0.3 && heightOf(root, canvas.width, scale) > MAX_SCREENS * canvas.height) scale -= 0.1;
    return {
        root: toTile(root, canvas.width, scale),
        height: Math.max(canvas.height, heightOf(root, canvas.width, scale)),
    };
}

export const tileIds = (tile: Tile): string[] => (typeof tile === "string" ? [tile] : tile.children.flatMap(tileIds));
