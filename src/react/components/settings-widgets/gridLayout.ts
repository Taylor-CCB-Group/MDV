import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";
import { g } from "@/lib/utils";
import {
    CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
    type ChartArrayArrangement,
    type ChartArrayPreviewSource,
    readChartArrayPreviewSource,
} from "../chartArrayLayoutUtils";

/** The values a grid takes for the options a layout leaves out. */
export const GRID_LAYOUT_DEFAULTS = {
    min_size: CHART_ARRAY_LAYOUT_DEFAULT_SIZING.minCell,
    gap: CHART_ARRAY_LAYOUT_DEFAULT_SIZING.gap,
} as const;

/** The cell shapes the widget offers; undefined fills the panel. */
export const CELL_SHAPES: readonly { label: string; value: number | undefined; title: string }[] = [
    {
        label: "Fill",
        value: undefined,
        title: "Fill the panel while every cell fits at the smallest size; square once they scroll",
    },
    { label: "1:1", value: 1, title: "Square cells" },
    { label: "4:3", value: 4 / 3, title: "Landscape cells, 4 wide by 3 high" },
    { label: "16:9", value: 16 / 9, title: "Wide cells, 16 by 9" },
    { label: "3:4", value: 3 / 4, title: "Portrait cells, 3 wide by 4 high" },
];

/** The offered shape an aspect ratio is, if any (to a thousandth). */
export function cellShapeFor(aspectRatio: number | undefined) {
    return CELL_SHAPES.find(
        (shape) =>
            shape.value === aspectRatio ||
            (shape.value !== undefined && aspectRatio !== undefined && Math.abs(shape.value - aspectRatio) < 1e-3),
    );
}

/** An aspect ratio as `w:h`, for one not offered: `1.5:1`. */
export function formatAspectRatio(aspectRatio: number) {
    return `${Number(aspectRatio.toFixed(2))}:1`;
}

/**
 * A layout with `patch` over `current`: options set to undefined, or to their default, are left
 * out, so a layout of defaults is empty.
 */
export function withGridLayoutOptions(
    current: ChartGridLayout | null | undefined,
    patch: Partial<ChartGridLayout>,
): ChartGridLayout {
    const merged: ChartGridLayout = { ...current, ...patch };
    const next: ChartGridLayout = {};
    if (merged.columns !== undefined) next.columns = merged.columns;
    if (merged.aspect_ratio !== undefined) next.aspect_ratio = merged.aspect_ratio;
    if (merged.min_size !== undefined && merged.min_size !== GRID_LAYOUT_DEFAULTS.min_size)
        next.min_size = merged.min_size;
    if (merged.gap !== undefined && merged.gap !== GRID_LAYOUT_DEFAULTS.gap) next.gap = merged.gap;
    return next;
}

/** Whether a layout sets any option. */
export function isCustomGridLayout(layout: ChartGridLayout | null | undefined) {
    return Object.keys(withGridLayoutOptions(layout, {})).length > 0;
}

/** The area and cells a preview shows when the chart has no size: a 4:3 panel of 6 cells. */
export const EXAMPLE_PREVIEW_SOURCE: ChartArrayPreviewSource = {
    innerWidth: 800,
    innerHeight: 600,
    sizing: CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
    scrollbarWidth: 0,
    cellCount: undefined,
};

/** Where each cell of an arrangement is, in its area, as `ChartArrayLayout` centres it. */
export function previewCellRects(
    cellCount: number,
    { columns, rows, fillsViewport, cellSize }: ChartArrayArrangement,
    innerWidth: number,
    innerHeight: number,
    gap: number,
) {
    const gridWidth = columns * cellSize.width + (columns - 1) * gap;
    const gridHeight = rows * cellSize.height + (rows - 1) * gap;
    const left = Math.max(0, (innerWidth - gridWidth) / 2);
    const top = fillsViewport ? Math.max(0, (innerHeight - gridHeight) / 2) : 0;
    return {
        gridHeight,
        rects: Array.from({ length: cellCount }, (_, index) => ({
            x: left + (index % columns) * (cellSize.width + gap),
            y: top + Math.floor(index / columns) * (cellSize.height + gap),
            width: cellSize.width,
            height: cellSize.height,
        })),
    };
}

/**
 * The setting for a chart's grid layout (`grid_layout`), as a widget with a preview of the grid in
 * `content` (the chart's content element). It reads the config each time, so it follows other
 * edits; a layout of defaults is saved as null.
 */
export function getGridLayoutSetting(
    config: { grid_layout?: ChartGridLayout | null },
    content?: () => HTMLElement | undefined,
) {
    return g({
        type: "grid_layout",
        label: "Layout",
        searchTerms: ["columns", "cell shape", "aspect ratio", "smallest cell", "cell size", "spacing", "gap"],
        get current_value(): ChartGridLayout {
            return config.grid_layout ?? {};
        },
        set current_value(_value: ChartGridLayout) {
            // `func` sets the config, which the getter reads back
        },
        preview: () => {
            const element = content?.();
            return element ? readChartArrayPreviewSource(element) : undefined;
        },
        func: (layout: ChartGridLayout) => {
            config.grid_layout = isCustomGridLayout(layout) ? layout : null;
        },
    });
}
