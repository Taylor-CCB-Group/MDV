/**
 * Multi-chart layout shell (density grid and similar): a cell per item, laid out to suit the
 * panel, or as the chart's `grid_layout` options say (see `chooseChartArrayGrid`).
 */
import { observer } from "mobx-react-lite";
import {
    type CSSProperties,
    type ReactNode,
    type Ref,
    useCallback,
    useContext,
    useImperativeHandle,
    useRef,
} from "react";
import "./chartArrayLayout.css";
import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";
import { ChartContext } from "../context";
import { useChartArrayLayoutGeometry } from "../hooks/useChartArrayLayoutGeometry";
import { type ChartArrayCellSize, type ChartArrayLayoutMode, getChartArrayLayoutMode } from "./chartArrayLayoutUtils";

/** The grid's CSS variables (see chartArrayLayout.css). */
function gridVariables(
    columns: number,
    cellSize: ChartArrayCellSize | null,
    options: ChartGridLayout | null | undefined,
): Record<string, string> {
    const variables: Record<string, string> = { "--mdv-chart-array-columns": String(columns) };
    if (cellSize) {
        variables["--mdv-chart-array-cell-width"] = `${cellSize.width}px`;
        variables["--mdv-chart-array-cell-height"] = `${cellSize.height}px`;
    }
    if (options?.gap !== undefined) variables["--mdv-chart-array-gap"] = `${options.gap}px`;
    if (options?.min_size !== undefined) variables["--mdv-chart-array-min-cell"] = `${options.min_size}px`;
    return variables;
}

/** The layout options of the chart this is in, if any. */
function useChartGridLayout(): ChartGridLayout | null | undefined {
    const chart = useContext(ChartContext);
    const config: { grid_layout?: ChartGridLayout | null } | undefined = chart?.config;
    return config?.grid_layout;
}

export type ChartArrayLayoutHandle = {
    root: HTMLDivElement | null;
    cells: readonly (HTMLDivElement | null)[];
};

type ChartArrayLayoutProps = {
    cellCount: number;
    cellKeys?: readonly string[];
    /** Defaults from {@link getChartArrayLayoutMode}. */
    layout?: ChartArrayLayoutMode;
    /** Columns, cell shape, smallest cell and gap; defaults to the chart's `grid_layout`. */
    options?: ChartGridLayout | null;
    layoutRef?: Ref<ChartArrayLayoutHandle>;
    className?: string;
    style?: CSSProperties;
    /** A cell's content, which fills it; a cell's own canvas belongs here. */
    renderCell: (index: number) => ReactNode;
};

export default observer(function ChartArrayLayout({
    cellCount,
    cellKeys,
    layout,
    options: givenOptions,
    layoutRef,
    className,
    style,
    renderCell,
}: ChartArrayLayoutProps) {
    const layoutMode = layout ?? getChartArrayLayoutMode(cellCount);
    const chartOptions = useChartGridLayout();
    const options = givenOptions === undefined ? chartOptions : givenOptions;
    const rootRef = useRef<HTMLDivElement>(null);
    const { gridFillsViewport, gridColumns, cellSize } = useChartArrayLayoutGeometry(
        rootRef,
        cellCount,
        layoutMode,
        options,
    );
    const cellRefs = useRef<(HTMLDivElement | null)[]>([]);

    const setCellRef = useCallback((index: number, element: HTMLDivElement | null) => {
        cellRefs.current[index] = element;
    }, []);

    useImperativeHandle(
        layoutRef,
        () => ({
            get root() {
                return rootRef.current;
            },
            get cells() {
                return cellRefs.current;
            },
        }),
        [],
    );

    return (
        <div
            ref={rootRef}
            className={["mdv-chart-array", className].filter(Boolean).join(" ")}
            data-layout={layoutMode}
            data-grid-fill={layoutMode === "grid" && gridFillsViewport ? "true" : undefined}
            data-cell-size={layoutMode === "grid" && cellSize ? "fixed" : undefined}
            style={layoutMode === "grid" ? { ...style, ...gridVariables(gridColumns, cellSize, options) } : style}
        >
            {Array.from({ length: cellCount }, (_, index) => (
                <div
                    key={cellKeys?.[index] ?? index}
                    ref={(element) => setCellRef(index, element)}
                    className="mdv-chart-array__cell"
                    data-chart-array-index={String(index)}
                >
                    {renderCell(index)}
                </div>
            ))}
        </div>
    );
});
