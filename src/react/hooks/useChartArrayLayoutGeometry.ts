/**
 * Resize-driven column count and viewport-fill detection for chart-array grid mode, following the
 * chart's layout options (`grid_layout`).
 */
import { type RefObject, useLayoutEffect, useState } from "react";
import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";
import {
    arrangeChartArray,
    type ChartArrayCellSize,
    type ChartArrayLayoutMode,
    measureChartArrayArea,
} from "../components/chartArrayLayoutUtils";

export type ChartArrayLayoutGeometry = {
    gridFillsViewport: boolean;
    gridColumns: number;
    /** Every grid cell's size, in whole device pixels (see `chartArrayCellSize`); null until measured. */
    cellSize: ChartArrayCellSize | null;
};

const DEFAULT_GEOMETRY: ChartArrayLayoutGeometry = {
    gridFillsViewport: true,
    gridColumns: 1,
    cellSize: null,
};

export function useChartArrayLayoutGeometry(
    layoutRootRef: RefObject<HTMLDivElement | null>,
    cellCount: number,
    layoutMode: ChartArrayLayoutMode,
    layout?: ChartGridLayout | null,
): ChartArrayLayoutGeometry {
    const [geometry, setGeometry] = useState(DEFAULT_GEOMETRY);
    // by value: the options are a config object, replaced or edited in place
    const { columns, aspect_ratio, min_size, gap } = layout ?? {};

    useLayoutEffect(() => {
        if (layoutMode !== "grid" || cellCount === 0) {
            setGeometry(DEFAULT_GEOMETRY);
            return;
        }

        let cancelled = false;
        let resizeObserver: ResizeObserver | null = null;

        const measure = () => {
            if (cancelled) return;
            const root = layoutRootRef.current;
            const scrollRoot = root?.parentElement;
            if (!root || !scrollRoot) return;

            const { innerWidth, innerHeight, sizing, scrollbarWidth } = measureChartArrayArea(root, scrollRoot);
            // the chart's own window: a popped-out chart may be on a screen of another density
            const pixelRatio = root.ownerDocument.defaultView?.devicePixelRatio ?? 1;
            const options = { columns, aspect_ratio, min_size, gap };
            const choice = arrangeChartArray(
                cellCount,
                innerWidth,
                innerHeight,
                pixelRatio,
                sizing,
                options,
                scrollbarWidth,
            );
            const { cellSize } = choice;
            setGeometry((previous) =>
                previous.gridColumns === choice.columns &&
                previous.gridFillsViewport === choice.fillsViewport &&
                previous.cellSize?.width === cellSize.width &&
                previous.cellSize?.height === cellSize.height
                    ? previous
                    : { gridColumns: choice.columns, gridFillsViewport: choice.fillsViewport, cellSize },
            );
        };

        // moving to a screen of another pixel density resizes nothing, but changes the rounding
        let pixelRatioQuery: MediaQueryList | null = null;
        const watchPixelRatio = () => {
            pixelRatioQuery?.removeEventListener("change", onPixelRatioChange);
            const view = layoutRootRef.current?.ownerDocument.defaultView;
            if (!view) return;
            pixelRatioQuery = view.matchMedia(`(resolution: ${view.devicePixelRatio}dppx)`);
            pixelRatioQuery.addEventListener("change", onPixelRatioChange);
        };
        function onPixelRatioChange() {
            measure();
            watchPixelRatio();
        }

        let setupAttempts = 0;
        const setup = () => {
            if (cancelled) return;
            const root = layoutRootRef.current;
            const scrollRoot = root?.parentElement;
            if (!root || !scrollRoot) {
                if (setupAttempts < 20) {
                    setupAttempts += 1;
                    requestAnimationFrame(setup);
                }
                return;
            }

            resizeObserver?.disconnect();
            measure();
            watchPixelRatio();
            resizeObserver = new ResizeObserver(measure);
            resizeObserver.observe(scrollRoot);
            resizeObserver.observe(root);
        };

        setup();
        window.addEventListener("resize", measure);

        return () => {
            cancelled = true;
            resizeObserver?.disconnect();
            pixelRatioQuery?.removeEventListener("change", onPixelRatioChange);
            window.removeEventListener("resize", measure);
        };
    }, [layoutRootRef, cellCount, layoutMode, columns, aspect_ratio, min_size, gap]);

    if (layoutMode !== "grid") {
        return DEFAULT_GEOMETRY;
    }
    return geometry;
}
