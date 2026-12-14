import { type RefObject, useLayoutEffect, useState } from "react";
import type { ChartArrayLayoutHandle } from "../components/ChartArrayLayout";

function allCellIndices(cellCount: number) {
    return Array.from({ length: cellCount }, (_, index) => index);
}

/**
 * The indices of the cells in or near view: see {@link useChartArrayVisibility}. Until the
 * observer reports, and while no cell intersects, every cell.
 */
export function useChartArrayVisibleIndices(
    scrollRootRef: RefObject<HTMLElement | null>,
    layoutRef: RefObject<ChartArrayLayoutHandle | null>,
    cellCount: number,
    cellsKey: string,
): number[] {
    return useChartArrayVisibility(scrollRootRef, layoutRef, cellCount, cellsKey).indices;
}

/**
 * The indices of the cells in or near view, from an IntersectionObserver, and whether they are
 * known: until the observer has reported a cell in view (never, in a hidden tab), `indices` is
 * every cell, so what draws them draws everything but what costs more than drawing (pulling
 * computed samples, say) should wait for `known`. `cellsKey` changes
 * whenever the layout or a cell is a new element (a remounted layout and scroll container; a new
 * cell in a slot, even with the same number of cells), and a change observes them again, from a
 * clean slate.
 */
export function useChartArrayVisibility(
    scrollRootRef: RefObject<HTMLElement | null>,
    layoutRef: RefObject<ChartArrayLayoutHandle | null>,
    cellCount: number,
    cellsKey: string,
): { indices: number[]; known: boolean } {
    const [visibleIndices, setVisibleIndices] = useState<number[]>(() =>
        cellCount > 0 ? allCellIndices(cellCount) : [],
    );
    const [known, setKnown] = useState(false);

    // biome-ignore lint/correctness/useExhaustiveDependencies: cellsKey is the trigger for new cell elements
    useLayoutEffect(() => {
        if (cellCount === 0) {
            setVisibleIndices([]);
            return;
        }

        let cancelled = false;
        let observer: IntersectionObserver | null = null;
        let setupAttempts = 0;
        const intersectionByIndex = new Map<number, boolean>();
        const observedCells = new WeakSet<HTMLElement>();

        const syncVisible = () => {
            const indices = [...intersectionByIndex.entries()]
                .filter(([, isVisible]) => isVisible)
                .map(([index]) => index)
                .sort((a, b) => a - b);
            setVisibleIndices(indices.length > 0 ? indices : allCellIndices(cellCount));
            setKnown(indices.length > 0);
        };

        const setup = () => {
            if (cancelled) return;
            const scrollRoot = scrollRootRef.current;
            if (!scrollRoot) {
                // the grid can mount well after this (it shows a placeholder until its device
                // is ready), and nothing else would set this up then
                requestAnimationFrame(setup);
                return;
            }

            if (!observer) {
                observer = new IntersectionObserver(
                    (entries) => {
                        for (const entry of entries) {
                            // not `instanceof HTMLElement`: a cell made in a popout's document
                            // is that window's, and would fail it
                            const index = Number(entry.target.getAttribute("data-chart-array-index"));
                            if (!Number.isInteger(index) || index < 0 || index >= cellCount) continue;
                            intersectionByIndex.set(index, entry.isIntersecting);
                        }
                        syncVisible();
                    },
                    { root: scrollRoot, rootMargin: "64px" },
                );
            }

            const cells = layoutRef.current?.cells ?? [];
            let observed = 0;
            for (let i = 0; i < cellCount; i++) {
                const cell = cells[i];
                if (cell) {
                    if (!observedCells.has(cell)) {
                        observer.observe(cell);
                        observedCells.add(cell);
                    }
                    observed += 1;
                }
            }
            syncVisible();
            if (observed < cellCount && setupAttempts < 20) {
                setupAttempts += 1;
                requestAnimationFrame(setup);
            }
        };

        setup();

        return () => {
            cancelled = true;
            observer?.disconnect();
        };
    }, [scrollRootRef, layoutRef, cellCount, cellsKey]);

    return { indices: visibleIndices, known };
}
