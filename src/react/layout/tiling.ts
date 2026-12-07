/**
 * The first tiling of a view, built from its old panes rather than from the 12-column grid, which
 * has already flattened panes into rows. Panes become columns, and each is cut wherever a straight
 * line passes between its charts. It is plain data, so any tiling library can be given it. Reading
 * the panes from a legacy view is `panesOf` in the workspace's legacy folder.
 */
import type { Layout12, Rect } from "./engine";

/** A chart, charts stacked as tabs, or a split of the space it is given: `sizes` are percentages. */
export type Tile = string | TileTabs | TileSplit;
export type TileTabs = { tabs: string[]; active: string };
export type TileSplit = { split: "row" | "column"; sizes: number[]; children: Tile[] };
/** `height` is what the tiles need; more than the canvas has means it scrolls. */
export type Tiling = { root: Tile; height: number };

export type Placed = Rect & { id: string };
/** `size` is the pane's share of the width, in any unit all the panes use. */
export type Pane = { size: number; charts: Placed[] };
type Split = { split: "row" | "column"; sizes: number[]; children: Node[] };
type Node = Placed | Split;

export const MIN_TILE = { width: 200, height: 180 };
const MAX_TILE_HEIGHT = 700;
/** A tall view has its charts made shorter, though not below the minimum, to stay within this many screens. */
const MAX_SCREENS = 3;
/** Charts may overlap this much and still be cut apart; the least that works is used. */
const TOLERANCES = [8, 30, 60];
const AXES = [
    { split: "column", at: "y", size: "h" },
    { split: "row", at: "x", size: "w" },
] as const;
type Axis = (typeof AXES)[number];

const total = (list: readonly number[]) => list.reduce((sum, n) => sum + n, 0);
const isSplit = (node: Node): node is Split => "split" in node;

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
        if (isTileSplit(tile) && tile.split === split) {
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

export const isTileSplit = (tile: Tile): tile is TileSplit => typeof tile !== "string" && "split" in tile;

/** The charts in a tile, in reading order: left to right, then top to bottom, tabs in order. */
export const tileIds = (tile: Tile): string[] =>
    typeof tile === "string" ? [tile] : isTileSplit(tile) ? tile.children.flatMap(tileIds) : [...tile.tabs];

/** A split with one child is that child, and one inside a split of its own direction is merged into it. */
export function tidy(tile: Tile): Tile {
    if (!isTileSplit(tile)) return tile;
    const sizes: number[] = [];
    const children: Tile[] = [];
    tile.children.forEach((child, n) => {
        const tidied = tidy(child);
        if (isTileSplit(tidied) && tidied.split === tile.split) {
            children.push(...tidied.children);
            sizes.push(...tidied.sizes.map((part) => (part * tile.sizes[n]) / 100));
        } else {
            children.push(tidied);
            sizes.push(tile.sizes[n]);
        }
    });
    if (children.length === 1) return children[0];
    const sum = total(sizes);
    return { split: tile.split, sizes: sizes.map((size) => (100 * size) / sum), children };
}

function without(tile: Tile, id: string): Tile | undefined {
    if (typeof tile === "string") return tile === id ? undefined : tile;
    if (!isTileSplit(tile)) {
        const tabs = tile.tabs.filter((tab) => tab !== id);
        if (!tabs.length) return undefined;
        return tabs.length === 1 ? tabs[0] : { tabs, active: tabs.includes(tile.active) ? tile.active : tabs[0] };
    }
    const kept = tile.children.map((child, n) => ({ tile: without(child, id), size: tile.sizes[n] }));
    const left = kept.flatMap(({ tile, size }) => (tile === undefined ? [] : [{ tile, size }]));
    if (!left.length) return undefined;
    return { split: tile.split, sizes: left.map(({ size }) => size), children: left.map(({ tile }) => tile) };
}

/** The tiling without a chart: its neighbours share its space. */
export function withoutTile(tiling: Tiling, id: string): Tiling | undefined {
    const root = without(tiling.root, id);
    return root === undefined ? undefined : { ...tiling, root: tidy(root) };
}

/** Splits the tile holding `beside` in two, with the new chart on its right; a tab group is split as a whole. */
function besideOf(tile: Tile, beside: string, id: string): Tile {
    if (!isTileSplit(tile)) {
        return tileIds(tile).includes(beside) ? { split: "row", sizes: [50, 50], children: [tile, id] } : tile;
    }
    return { ...tile, children: tile.children.map((child) => besideOf(child, beside, id)) };
}

/**
 * The tiling with one more chart: beside the chart `beside` if it is there, or else along the
 * right edge as one more column, as wide as the others are on average. Undefined `tiling` is no
 * tiling yet, which stays so: the first tiling is made from the view when it is needed.
 */
export function withTile(tiling: Tiling | undefined, id: string, beside?: string): Tiling | undefined {
    if (!tiling || tileIds(tiling.root).includes(id)) return tiling;
    const { root } = tiling;
    if (beside && tileIds(root).includes(beside)) return { ...tiling, root: tidy(besideOf(root, beside, id)) };
    const columns =
        isTileSplit(root) && root.split === "row" ? root : { split: "row" as const, sizes: [100], children: [root] };
    const n = columns.children.length;
    return {
        ...tiling,
        root: tidy({
            split: "row",
            sizes: [...columns.sizes.map((size) => (size * n) / (n + 1)), 100 / (n + 1)],
            children: [...columns.children, id],
        }),
    };
}

/**
 * The charts one above another at full width, in the tiling's reading order, each as tall as it is
 * on the grid. A narrow screen shows a tiling like this.
 */
export function stackedLayout(order: readonly string[], layout: Layout12): Layout12 {
    let y = 0;
    return Object.fromEntries(
        order.map((id) => {
            const h = layout[id]?.h ?? 7;
            const place = { x: 0, y, w: 12, h };
            y += h;
            return [id, place];
        }),
    );
}

/** A view's first tiling, of the charts shown; any its panes do not have go along the right edge. */
export function firstTiling(
    panes: readonly Pane[],
    shownIds: readonly string[],
    canvas: { width: number; height: number },
): Tiling | undefined {
    const shown = new Set(shownIds);
    const kept = panes.map((pane) => ({ ...pane, charts: pane.charts.filter(({ id }) => shown.has(id)) }));
    let tiling = tilePanes(kept, canvas);
    const placed = new Set(tiling ? tileIds(tiling.root) : []);
    for (const id of shownIds) {
        if (placed.has(id)) continue;
        tiling = tiling ? withTile(tiling, id) : { root: id, height: canvas.height };
    }
    return tiling;
}
