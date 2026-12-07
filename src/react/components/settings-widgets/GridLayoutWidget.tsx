import AddIcon from "@mui/icons-material/Add";
import RemoveIcon from "@mui/icons-material/Remove";
import { Box, IconButton, Slider, ToggleButton, ToggleButtonGroup, Typography } from "@mui/material";
import { alpha, useTheme } from "@mui/material/styles";
import { action } from "mobx";
import { observer } from "mobx-react-lite";
import { useId } from "react";
import type { GuiSpec } from "@/charts/charts";
import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";
import {
    arrangeChartArray,
    type ChartArrayArrangement,
    chartArraySizingFor,
    maxFixedChartArrayColumns,
} from "../chartArrayLayoutUtils";
import {
    CELL_SHAPES,
    cellShapeFor,
    EXAMPLE_PREVIEW_SOURCE,
    formatAspectRatio,
    GRID_LAYOUT_DEFAULTS,
    isCustomGridLayout,
    previewCellRects,
    withGridLayoutOptions,
} from "./gridLayout";
import { SettingsWidget, SettingsWidgetRow } from "./SettingsWidget";

/** The most cells the preview draws; past them, the grid only scrolls further. */
const PREVIEW_CELL_LIMIT = 240;
/** How much of a scrolling grid the preview shows below the panel, as a fraction of its height. */
const PREVIEW_OVERFLOW = 0.5;
const MAX_COLUMNS = 64;

/** A small rectangle of a cell shape, for its button. */
function ShapeIcon({ aspectRatio }: { aspectRatio: number | undefined }) {
    if (aspectRatio === undefined) {
        // a panel split into four, filling it
        return (
            <svg width="16" height="12" viewBox="0 0 16 12" aria-hidden="true">
                <rect x="0.5" y="0.5" width="15" height="11" fill="none" stroke="currentColor" />
                <path d="M8 0.5v11M0.5 6h15" stroke="currentColor" />
            </svg>
        );
    }
    const height = 12;
    const width = Math.min(16, height * aspectRatio);
    const h = width / aspectRatio;
    return (
        <svg width="16" height="12" viewBox="0 0 16 12" aria-hidden="true">
            <rect
                x={(16 - width) / 2 + 0.5}
                y={(12 - h) / 2 + 0.5}
                width={width - 1}
                height={h - 1}
                fill="none"
                stroke="currentColor"
            />
        </svg>
    );
}

/**
 * The chart's grid area, drawn small, with its cells as the layout being edited places them; a
 * grid that scrolls shows a little of what lies below the panel, faded.
 */
function GridLayoutPreview({
    cellCount,
    arrangement,
    innerWidth,
    innerHeight,
    gap,
}: {
    cellCount: number;
    arrangement: ChartArrayArrangement;
    innerWidth: number;
    innerHeight: number;
    gap: number;
}) {
    const theme = useTheme();
    const drawn = Math.min(cellCount, PREVIEW_CELL_LIMIT);
    const { rects, gridHeight } = previewCellRects(drawn, arrangement, innerWidth, innerHeight, gap);
    const overflow = arrangement.fillsViewport ? 0 : Math.min(gridHeight - innerHeight, innerHeight * PREVIEW_OVERFLOW);
    const height = innerHeight + Math.max(0, overflow);
    const cellColor = theme.palette.primary.main;
    const fadeId = useId();
    const scrolls = overflow > 0;
    return (
        <svg
            viewBox={`0 0 ${innerWidth} ${height}`}
            preserveAspectRatio="xMidYMin meet"
            style={{ width: "100%", height: 132, display: "block" }}
            role="img"
            aria-label={`Preview: ${arrangement.columns} columns, ${arrangement.rows} rows${arrangement.fillsViewport ? "" : ", scrolling"}`}
        >
            <defs>
                {/* what lies below the panel fades out */}
                <linearGradient id={fadeId} x1="0" x2="0" y1="0" y2="1">
                    <stop offset="0" stopColor={theme.palette.background.paper} stopOpacity="0.55" />
                    <stop offset="1" stopColor={theme.palette.background.paper} stopOpacity="1" />
                </linearGradient>
            </defs>
            <rect x="0" y="0" width={innerWidth} height={innerHeight} fill={alpha(theme.palette.text.primary, 0.04)} />
            {rects.map((rect, index) =>
                rect.y >= height ? null : (
                    <rect
                        // biome-ignore lint/suspicious/noArrayIndexKey: cells are only positions here
                        key={index}
                        x={rect.x}
                        y={rect.y}
                        width={rect.width}
                        height={rect.height}
                        rx={Math.min(rect.width, rect.height) * 0.03}
                        fill={alpha(cellColor, 0.18)}
                        stroke={alpha(cellColor, 0.75)}
                        vectorEffect="non-scaling-stroke"
                    />
                ),
            )}
            {scrolls && <rect x="0" y={innerHeight} width={innerWidth} height={overflow} fill={`url(#${fadeId})`} />}
            {/* the panel's edge, over the cells: dashed along the bottom where the grid scrolls on */}
            <path
                d={`M0 ${innerHeight}V0H${innerWidth}V${innerHeight}`}
                fill="none"
                stroke={alpha(theme.palette.text.primary, 0.35)}
                vectorEffect="non-scaling-stroke"
            />
            <path
                d={`M0 ${innerHeight}H${innerWidth}`}
                fill="none"
                stroke={alpha(theme.palette.text.primary, 0.35)}
                strokeDasharray={scrolls ? "4 3" : undefined}
                vectorEffect="non-scaling-stroke"
            />
        </svg>
    );
}

/**
 * A grid's layout as one widget: how many columns (as many as suit, or a fixed number), the
 * cells' shape (filling the panel, or a fixed aspect ratio), the smallest a cell gets before the
 * grid wraps or scrolls, and the space between cells, with a preview of the chart's grid as they
 * lay it out. Every change goes to `func` as a whole layout, with defaults left out.
 */
export default observer(function GridLayoutWidget({ props }: { props: GuiSpec<"grid_layout"> }) {
    const layout: ChartGridLayout = props.current_value ?? {};
    const source = props.preview?.() ?? EXAMPLE_PREVIEW_SOURCE;
    const cellCount = source.cellCount ?? 6;
    const sizing = chartArraySizingFor(source.sizing, layout);
    const { innerWidth, innerHeight, scrollbarWidth } = source;
    const arrangement = arrangeChartArray(cellCount, innerWidth, innerHeight, 1, source.sizing, layout, scrollbarWidth);
    const minSizeId = useId();
    const gapId = useId();

    const update = action((patch: Partial<ChartGridLayout>) => {
        // over the config as it is now, not as this render saw it: a slider sends many changes
        const next = withGridLayoutOptions(props.current_value, patch);
        props.current_value = next;
        props.func?.(next);
    });

    const columnsFixed = layout.columns !== undefined;
    // as laid out: fixed columns the panel can't fit are fewer here than in the config
    const shownColumns = arrangement.columns;
    const mostColumns = Math.min(MAX_COLUMNS, maxFixedChartArrayColumns(cellCount, source.innerWidth, sizing.gap));
    const setColumns = (columns: number) => update({ columns: Math.min(MAX_COLUMNS, Math.max(1, columns)) });
    const shape = cellShapeFor(layout.aspect_ratio);
    const minSizeMatters = !(columnsFixed && layout.aspect_ratio !== undefined);
    const minSize = layout.min_size ?? GRID_LAYOUT_DEFAULTS.min_size;
    const gap = layout.gap ?? GRID_LAYOUT_DEFAULTS.gap;
    const cell = arrangement.cellSize;

    return (
        <SettingsWidget
            title={props.label}
            summary={`${arrangement.columns} × ${arrangement.rows} · ${Math.round(cell.width)} × ${Math.round(cell.height)} px`}
            onReset={() => update({ columns: undefined, aspect_ratio: undefined, min_size: undefined, gap: undefined })}
            canReset={isCustomGridLayout(layout)}
        >
            <GridLayoutPreview
                cellCount={cellCount}
                arrangement={arrangement}
                innerWidth={source.innerWidth}
                innerHeight={source.innerHeight}
                gap={sizing.gap}
            />
            <Typography variant="caption" color="text.secondary" sx={{ textAlign: "center", marginTop: -0.5 }}>
                {source.cellCount === undefined ? "6 example cells" : `${cellCount} cells in this chart`}
                {arrangement.fillsViewport ? ", all in view" : ", scrolling"}
            </Typography>

            <SettingsWidgetRow label="Columns">
                <ToggleButton
                    value="auto"
                    size="small"
                    selected={!columnsFixed}
                    onChange={() => update({ columns: columnsFixed ? undefined : shownColumns })}
                    title={
                        columnsFixed ? "Choose the columns to suit the panel" : "Fix the number of columns at this many"
                    }
                    sx={{ paddingY: 0.25, paddingX: 1, textTransform: "none" }}
                >
                    Auto
                </ToggleButton>
                <IconButton
                    size="small"
                    aria-label="Fewer columns"
                    disabled={shownColumns <= 1}
                    onClick={() => setColumns(shownColumns - 1)}
                >
                    <RemoveIcon fontSize="small" />
                </IconButton>
                <Typography
                    variant="body2"
                    aria-live="polite"
                    color={columnsFixed ? "text.primary" : "text.secondary"}
                    sx={{ minWidth: "1.5em", textAlign: "center", fontVariantNumeric: "tabular-nums" }}
                >
                    {shownColumns}
                </Typography>
                <IconButton
                    size="small"
                    aria-label="More columns"
                    disabled={shownColumns >= mostColumns}
                    onClick={() => setColumns(shownColumns + 1)}
                >
                    <AddIcon fontSize="small" />
                </IconButton>
            </SettingsWidgetRow>

            <SettingsWidgetRow label="Cell shape">
                <ToggleButtonGroup
                    exclusive
                    size="small"
                    value={shape ? shape.label : "custom"}
                    onChange={(_, label: string | null) => {
                        if (label === null || label === "custom") return;
                        update({ aspect_ratio: CELL_SHAPES.find((s) => s.label === label)?.value });
                    }}
                    aria-label="Cell shape"
                    sx={{ flexWrap: "wrap" }}
                >
                    {CELL_SHAPES.map(({ label, value, title }) => (
                        <ToggleButton
                            key={label}
                            value={label}
                            title={title}
                            sx={{ gap: 0.5, paddingY: 0.25, paddingX: 0.6, textTransform: "none" }}
                        >
                            <ShapeIcon aspectRatio={value} />
                            {label}
                        </ToggleButton>
                    ))}
                    {!shape && layout.aspect_ratio !== undefined && (
                        <ToggleButton value="custom" sx={{ paddingY: 0.25, paddingX: 0.75, textTransform: "none" }}>
                            {formatAspectRatio(layout.aspect_ratio)}
                        </ToggleButton>
                    )}
                </ToggleButtonGroup>
            </SettingsWidgetRow>

            <Box
                title={
                    minSizeMatters
                        ? undefined
                        : "With fixed columns and a fixed shape, the cells' size follows the width"
                }
            >
                <SettingsWidgetRow label="Smallest cell" htmlFor={minSizeId} value={`${minSize} px`}>
                    <Slider
                        id={minSizeId}
                        size="small"
                        min={100}
                        max={800}
                        step={10}
                        value={minSize}
                        disabled={!minSizeMatters}
                        onChange={(_, value) => {
                            if (typeof value === "number") update({ min_size: value });
                        }}
                        aria-label="Smallest cell"
                    />
                </SettingsWidgetRow>
            </Box>

            <SettingsWidgetRow label="Spacing" htmlFor={gapId} value={`${gap} px`}>
                <Slider
                    id={gapId}
                    size="small"
                    min={0}
                    max={32}
                    step={1}
                    value={gap}
                    onChange={(_, value) => {
                        if (typeof value === "number") update({ gap: value });
                    }}
                    aria-label="Spacing between cells"
                />
            </SettingsWidgetRow>
        </SettingsWidget>
    );
});
