/**
 * Layout helpers for {@link ChartArrayLayout}. The defaults suit any panel; a chart's
 * `grid_layout` ({@link ChartGridLayout}) can fix the columns, the cells' shape, their smallest
 * size and the space between them.
 */
import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";

/** Layout mode for {@link ChartArrayLayout}; overridable later for user prefs. */
export type ChartArrayLayoutMode = "single" | "grid";

/** Mirrors defaults in chartArrayLayout.css. */
export type ChartArrayLayoutSizing = {
    gap: number;
    paddingX: number;
    paddingY: number;
    minCell: number;
};

export const CHART_ARRAY_LAYOUT_DEFAULT_SIZING: ChartArrayLayoutSizing = {
    gap: 8,
    paddingX: 24,
    paddingY: 24,
    minCell: 260,
};

export function getChartArrayLayoutMode(cellCount: number): ChartArrayLayoutMode {
    // two cells go through the grid too, so a tall panel stacks them rather than splitting it in two
    return cellCount <= 1 ? "single" : "grid";
}

function parseCssPx(value: string): number {
    const parsed = Number.parseFloat(value);
    return Number.isFinite(parsed) ? parsed : 0;
}

export function readChartArraySizingFromRoot(root: HTMLElement): ChartArrayLayoutSizing {
    const styles = getComputedStyle(root);
    const paddingLeft = parseCssPx(styles.paddingLeft);
    const paddingRight = parseCssPx(styles.paddingRight);
    const paddingTop = parseCssPx(styles.paddingTop);
    const paddingBottom = parseCssPx(styles.paddingBottom);
    const gap =
        parseCssPx(styles.columnGap) ||
        parseCssPx(styles.rowGap) ||
        parseCssPx(styles.gap) ||
        CHART_ARRAY_LAYOUT_DEFAULT_SIZING.gap;
    const minCell =
        parseCssPx(styles.getPropertyValue("--mdv-chart-array-min-cell")) || CHART_ARRAY_LAYOUT_DEFAULT_SIZING.minCell;

    return {
        gap,
        paddingX: paddingLeft + paddingRight,
        paddingY: paddingTop + paddingBottom,
        minCell,
    };
}

/** The sizing with a chart's layout options over it: its gap and smallest cell, where set. */
export function chartArraySizingFor(
    base: ChartArrayLayoutSizing,
    layout: ChartGridLayout | null | undefined,
): ChartArrayLayoutSizing {
    return { ...base, gap: layout?.gap ?? base.gap, minCell: layout?.min_size ?? base.minCell };
}

/** The width each of `count` tracks gets of `length`, less the gaps between them. */
function trackShare(length: number, count: number, gap: number) {
    return (length - (count - 1) * gap) / count;
}

/**
 * The most columns a chart's layout can fix for `cellCount` cells in `innerWidth`: no more than
 * there are cells, nor so many that the gaps leave a cell less than a pixel wide.
 */
export function maxFixedChartArrayColumns(cellCount: number, innerWidth: number, gap: number): number {
    const fitting = Math.floor((innerWidth + gap) / (1 + gap));
    return Math.max(1, Math.min(cellCount, fitting));
}

/** Matches `repeat(auto-fill, minmax(min(minCell, 100%), 1fr))` column count. */
export function estimateGridColumnCount(
    innerWidth: number,
    sizing: ChartArrayLayoutSizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
): number {
    if (innerWidth <= 0) return 1;
    const trackMin = Math.min(sizing.minCell, innerWidth);
    return Math.max(1, Math.floor((innerWidth + sizing.gap) / (trackMin + sizing.gap)));
}

/**
 * Column count that lets items share row width evenly, wrapping only when a single-row
 * share would be narrower than {@link ChartArrayLayoutSizing.minCell}.
 */
export function getPreferredGridColumnCount(
    cellCount: number,
    innerWidth: number,
    sizing: ChartArrayLayoutSizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
): number {
    if (cellCount <= 0) return 1;
    const maxColumns = Math.min(estimateGridColumnCount(innerWidth, sizing), cellCount);
    const equalShareWidth = (innerWidth - (cellCount - 1) * sizing.gap) / cellCount;
    if (equalShareWidth >= sizing.minCell) {
        return cellCount;
    }
    const rowsIfMaxColumns = Math.ceil(cellCount / maxColumns);
    return Math.max(1, Math.ceil(cellCount / rowsIfMaxColumns));
}

export type ChartArrayGridChoice = {
    columns: number;
    /** True when every cell fits in the scrollport (no scrolling); otherwise the cells scroll. */
    fillsViewport: boolean;
};

/**
 * A cell's size, unrounded, with `columns` columns that fit the area: filling its share of the
 * width and height, or, keeping `aspectRatio`, as large as fits both.
 */
function fittedCell(
    cellCount: number,
    columns: number,
    innerWidth: number,
    innerHeight: number,
    gap: number,
    aspectRatio: number | undefined,
) {
    const rows = Math.ceil(cellCount / columns);
    const width = trackShare(innerWidth, columns, gap);
    const height = trackShare(innerHeight, rows, gap);
    if (!aspectRatio) return { width, height };
    const fitted = Math.min(width, height * aspectRatio);
    return { width: fitted, height: fitted / aspectRatio };
}

/**
 * Columns for a grid of `cellCount` cells in an `innerWidth` x `innerHeight` area (padding excluded).
 *
 * When every cell can be at least {@link ChartArrayLayoutSizing.minCell} in both directions without
 * scrolling, picks the column count that makes cells as large as possible in their *smaller*
 * dimension, so a wide panel gets a row and a tall one a column rather than a few tall columns.
 * Otherwise the cells scroll, wrapping as {@link getPreferredGridColumnCount} does.
 *
 * `layout` can fix the columns (see {@link maxFixedChartArrayColumns}), so the cells fill their share of the
 * width and scroll only when the rows would otherwise be shorter than the smallest cell (or than
 * the cells are wide); and it can fix the cells' shape (`aspect_ratio`), so they keep it and are as
 * large as fits, or scroll once that is smaller than the smallest cell.
 */
export function chooseChartArrayGrid(
    cellCount: number,
    innerWidth: number,
    innerHeight: number,
    sizing: ChartArrayLayoutSizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
    layout?: ChartGridLayout | null,
): ChartArrayGridChoice {
    if (cellCount <= 0 || innerWidth <= 0) return { columns: 1, fillsViewport: true };
    const aspectRatio = layout?.aspect_ratio;
    if (layout?.columns) {
        const most = maxFixedChartArrayColumns(cellCount, innerWidth, sizing.gap);
        const columns = Math.min(Math.max(1, Math.round(layout.columns)), most);
        const rows = Math.ceil(cellCount / columns);
        const width = trackShare(innerWidth, columns, sizing.gap);
        if (aspectRatio) {
            const height = width / aspectRatio;
            return { columns, fillsViewport: rows * height + (rows - 1) * sizing.gap <= innerHeight + 0.5 };
        }
        const height = trackShare(innerHeight, rows, sizing.gap);
        return { columns, fillsViewport: height >= Math.min(sizing.minCell, width) };
    }
    const maxColumns = Math.min(estimateGridColumnCount(innerWidth, sizing), cellCount);
    let best: { columns: number; side: number } | undefined;
    for (let columns = 1; columns <= maxColumns; columns++) {
        const cell = fittedCell(cellCount, columns, innerWidth, innerHeight, sizing.gap, aspectRatio);
        const side = Math.min(cell.width, cell.height);
        if (side < sizing.minCell) continue;
        // more than half a pixel better; on a tie the fewer columns (and fewer empty slots) win
        if (!best || side > best.side + 0.5) best = { columns, side };
    }
    if (best) return { columns: best.columns, fillsViewport: true };
    // scrolling: a wide shape's height is its smaller side, so it needs the cells that much wider
    const scrolling = aspectRatio && aspectRatio > 1 ? { ...sizing, minCell: sizing.minCell * aspectRatio } : sizing;
    return { columns: getPreferredGridColumnCount(cellCount, innerWidth, scrolling), fillsViewport: false };
}

/** A cell's size in CSS pixels. */
export type ChartArrayCellSize = { width: number; height: number };

/** `length` CSS pixels, rounded down to a whole number of device pixels. */
function floorToDevicePixels(length: number, devicePixelRatio: number) {
    const ratio = devicePixelRatio > 0 ? devicePixelRatio : 1;
    return Math.max(0, Math.floor(length * ratio + 1e-6)) / ratio;
}

/**
 * Every cell's size for a grid chosen by {@link chooseChartArrayGrid}, a whole number of device
 * pixels each way. Left to flex, cells share the width to a fraction of a pixel, so their canvases
 * differ by one device pixel; an isolated layer group shares its offscreen target only between
 * viewports of exactly the same size, so cells must match to the pixel. Filling cells split the
 * height too; the others are square. Cells with a fixed shape (`layout.aspect_ratio`) keep it: as
 * large as fits when they fit, otherwise as wide as their share of the width.
 */
export function chartArrayCellSize(
    cellCount: number,
    { columns, fillsViewport }: ChartArrayGridChoice,
    innerWidth: number,
    innerHeight: number,
    devicePixelRatio: number,
    sizing: ChartArrayLayoutSizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
    layout?: ChartGridLayout | null,
): ChartArrayCellSize {
    const aspectRatio = layout?.aspect_ratio;
    if (aspectRatio) {
        const fitted = fillsViewport
            ? fittedCell(cellCount, columns, innerWidth, innerHeight, sizing.gap, aspectRatio).width
            : trackShare(innerWidth, columns, sizing.gap);
        const width = floorToDevicePixels(fitted, devicePixelRatio);
        return { width, height: floorToDevicePixels(width / aspectRatio, devicePixelRatio) };
    }
    const width = floorToDevicePixels(trackShare(innerWidth, columns, sizing.gap), devicePixelRatio);
    if (!fillsViewport) return { width, height: width };
    const rows = Math.ceil(cellCount / columns);
    const height = floorToDevicePixels(trackShare(innerHeight, rows, sizing.gap), devicePixelRatio);
    return { width, height };
}

/** A grid's arrangement: its columns and rows, whether it fits, and every cell's size. */
export type ChartArrayArrangement = ChartArrayGridChoice & { rows: number; cellSize: ChartArrayCellSize };

/**
 * How `cellCount` cells are arranged in an area, with a chart's layout options (see
 * `chooseChartArrayGrid`). `scrollbarWidth` is what a scrollbar takes of the area's width now: the
 * grid is chosen as if it took none, so whether the cells scroll doesn't turn on the scrollbar
 * that scrolling brings (see `.mdv-chart-array-scroll` in chartArrayLayout.css); the cells are
 * sized to the width there is, and are no more columns than it has room for.
 */
export function arrangeChartArray(
    cellCount: number,
    innerWidth: number,
    innerHeight: number,
    devicePixelRatio: number,
    baseSizing: ChartArrayLayoutSizing,
    layout: ChartGridLayout | null | undefined,
    scrollbarWidth = 0,
): ChartArrayArrangement {
    const sizing = chartArraySizingFor(baseSizing, layout);
    const chosen = chooseChartArrayGrid(cellCount, innerWidth + scrollbarWidth, innerHeight, sizing, layout);
    // no more columns than leave every cell a pixel of the width there is; fewer columns make more
    // rows, which may no longer fit
    const most = maxFixedChartArrayColumns(cellCount, innerWidth, sizing.gap);
    const choice =
        chosen.columns > most
            ? chooseChartArrayGrid(cellCount, innerWidth, innerHeight, sizing, { ...layout, columns: most })
            : chosen;
    const cellSize = chartArrayCellSize(cellCount, choice, innerWidth, innerHeight, devicePixelRatio, sizing, layout);
    return { ...choice, rows: Math.ceil(Math.max(1, cellCount) / choice.columns), cellSize };
}

/** The area a grid lays its cells out in, padding excluded, and the stylesheet's sizing. */
export type ChartArrayArea = {
    innerWidth: number;
    innerHeight: number;
    sizing: ChartArrayLayoutSizing;
    /** The width a vertical scrollbar (or the space kept for one) takes from the area now. */
    scrollbarWidth: number;
};

/**
 * The area of a grid's root (`.mdv-chart-array`), whose parent scrolls it: the root's width and the
 * scrollport's height, less the padding. Client sizes are rounded, possibly up, and cells sized
 * from them could overflow and wrap, so the smaller of each is taken.
 */
export function measureChartArrayArea(root: HTMLElement, scrollRoot: HTMLElement): ChartArrayArea {
    const sizing = readChartArraySizingFromRoot(root);
    const width = Math.min(root.clientWidth, root.getBoundingClientRect().width);
    const height = Math.min(scrollRoot.clientHeight, scrollRoot.getBoundingClientRect().height);
    const scrollStyles = getComputedStyle(scrollRoot);
    const borderX = parseCssPx(scrollStyles.borderLeftWidth) + parseCssPx(scrollStyles.borderRightWidth);
    return {
        innerWidth: Math.max(0, width - sizing.paddingX),
        innerHeight: Math.max(0, height - sizing.paddingY),
        sizing,
        scrollbarWidth: Math.max(0, scrollRoot.offsetWidth - scrollRoot.clientWidth - borderX),
    };
}

/** What a layout preview draws: a chart's grid area, and its cells when it shows a grid. */
export type ChartArrayPreviewSource = ChartArrayArea & {
    /** The cells the grid has, or undefined when the chart shows no grid now. */
    cellCount: number | undefined;
};

/**
 * The grid area of a chart's content element, for a layout preview: its grid's, when it shows
 * one, otherwise the whole element less the default padding.
 */
export function readChartArrayPreviewSource(content: HTMLElement): ChartArrayPreviewSource | undefined {
    const root = content.querySelector<HTMLElement>(".mdv-chart-array");
    const scrollRoot = root?.parentElement;
    if (root && scrollRoot && root.dataset.layout === "grid") {
        const cellCount = root.querySelectorAll(":scope > .mdv-chart-array__cell").length;
        return { ...measureChartArrayArea(root, scrollRoot), cellCount };
    }
    const sizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING;
    const { width, height } = content.getBoundingClientRect();
    if (width <= 0 || height <= 0) return undefined;
    return {
        innerWidth: Math.max(0, width - sizing.paddingX),
        innerHeight: Math.max(0, height - sizing.paddingY),
        sizing,
        scrollbarWidth: 0,
        cellCount: undefined,
    };
}
