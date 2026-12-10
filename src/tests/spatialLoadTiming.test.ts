import { renderHook } from "@testing-library/react";
import type { DeckGLRef } from "deck.gl";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";

const recordSpatialLoaded = vi.fn();
let browserTelemetryActive = true;

vi.mock("@/react/spatialdata/perf", () => ({
    recordSpatialLoaded,
    spatialPerfEnabled: false,
}));
vi.mock("@/utils/browserTelemetry", () => ({
    isBrowserTelemetryActive: () => browserTelemetryActive,
}));

const { resetSpatialChartOpened, skipSpatialFirstLoad, useMarkSpatialChartOpened, useSpatialLoadTiming } = await import(
    "@/react/spatialdata/load_timing"
);

/** A deck at `zoom` whose layers report loaded or not, as `layer.isLoaded` does. */
function deckAt(zoom: number, ...loaded: boolean[]) {
    const viewport = { width: 800, height: 600, zoom, center: [0, 0, 0] };
    const getViewports = vi.fn(() => [viewport]);
    const deck = { props: { layers: [loaded.map((isLoaded) => ({ isLoaded }))] }, getViewports };
    return { deck } as unknown as DeckGLRef;
}

const describeLoad = () => ({ layers: "1", image_layers: "1" });

describe("useSpatialLoadTiming", () => {
    let now: number;
    let deckRef: { current: DeckGLRef | null };
    let chart: object;
    let afterRender: () => void;

    beforeEach(() => {
        recordSpatialLoaded.mockClear();
        browserTelemetryActive = true;
        now = 1000;
        vi.spyOn(performance, "now").mockImplementation(() => now);
        deckRef = { current: null };
        chart = {};
        renderHook(() => useMarkSpatialChartOpened(chart));
        afterRender = renderHook(() => useSpatialLoadTiming(deckRef, chart, describeLoad)).result.current;
    });

    afterEach(() => {
        vi.restoreAllMocks();
    });

    /** Draw a frame of `deck` at time `at`. */
    function frame(at: number, deck: DeckGLRef) {
        now = at;
        deckRef.current = deck;
        afterRender();
    }

    it("reports the first load from when the chart opened, once", () => {
        frame(1800, deckAt(0, false));
        expect(recordSpatialLoaded).not.toHaveBeenCalled();

        frame(2500, deckAt(0, true));
        frame(2600, deckAt(0, true));

        expect(recordSpatialLoaded).toHaveBeenCalledTimes(1);
        expect(recordSpatialLoaded).toHaveBeenCalledWith("first", 1500, describeLoad());
    });

    it("does not report first load while renderer.isLoading is true even if host layers report loaded", () => {
        const loadingChart = {};
        renderHook(() => useMarkSpatialChartOpened(loadingChart));
        const { result, rerender } = renderHook(
            ({ isLoading }) => useSpatialLoadTiming(deckRef, loadingChart, describeLoad, isLoading),
            { initialProps: { isLoading: true } },
        );
        const initialCallback = result.current;

        now = 1400;
        deckRef.current = deckAt(0, true);
        result.current();
        expect(recordSpatialLoaded).not.toHaveBeenCalled();

        rerender({ isLoading: false });
        // Callback stays referentially stable across `isLoading` changes.
        expect(result.current).toBe(initialCallback);

        now = 2200;
        deckRef.current = deckAt(0, true, false);
        result.current();
        expect(recordSpatialLoaded).not.toHaveBeenCalled();

        now = 2600;
        deckRef.current = deckAt(0, true, true);
        result.current();
        expect(recordSpatialLoaded).toHaveBeenCalledTimes(1);
        expect(recordSpatialLoaded).toHaveBeenCalledWith("first", 1600, describeLoad());
    });

    it("does not report a second first load when the canvas remounts", () => {
        frame(2500, deckAt(0, true));
        recordSpatialLoaded.mockClear();

        afterRender = renderHook(() => useSpatialLoadTiming(deckRef, chart, describeLoad)).result.current;
        frame(10000, deckAt(0, false));
        frame(10500, deckAt(0, true));

        expect(recordSpatialLoaded).not.toHaveBeenCalled();
    });

    it("reports a settle from the last frame that moved, when tiles had to load", () => {
        frame(2000, deckAt(0, true));
        recordSpatialLoaded.mockClear();

        frame(3000, deckAt(1, true, false));
        frame(3100, deckAt(2, true, false));
        frame(3300, deckAt(2, true, false));
        frame(3400, deckAt(2, true, true));

        expect(recordSpatialLoaded).toHaveBeenCalledTimes(1);
        expect(recordSpatialLoaded).toHaveBeenCalledWith("settle", 300, describeLoad());
    });

    it("reports nothing for a move that needed no new tiles", () => {
        frame(2000, deckAt(0, true));
        recordSpatialLoaded.mockClear();

        frame(3000, deckAt(1, true));
        frame(3100, deckAt(1, true));

        expect(recordSpatialLoaded).not.toHaveBeenCalled();
    });

    it("resets first-load start time on retry and skips first load when started in grid mode", () => {
        const retriedChart = {};
        renderHook(() => useMarkSpatialChartOpened(retriedChart));
        now = 5000;
        resetSpatialChartOpened(retriedChart);
        const retriedAfterRender = renderHook(() => useSpatialLoadTiming(deckRef, retriedChart, describeLoad)).result
            .current;

        now = 5400;
        deckRef.current = deckAt(0, true);
        retriedAfterRender();
        expect(recordSpatialLoaded).toHaveBeenCalledWith("first", 400, describeLoad());

        recordSpatialLoaded.mockClear();
        const gridChart = {};
        renderHook(() => useMarkSpatialChartOpened(gridChart));
        skipSpatialFirstLoad(gridChart);
        const gridAfterRender = renderHook(() => useSpatialLoadTiming(deckRef, gridChart, describeLoad)).result.current;

        now = 9000;
        deckRef.current = deckAt(0, true);
        gridAfterRender();
        expect(recordSpatialLoaded).not.toHaveBeenCalled();

        // Also when `skipFirst` is passed to `useSpatialLoadTiming` (e.g. cellGrid mode)
        // and later turned off.
        const cellGridChart = {};
        renderHook(() => useMarkSpatialChartOpened(cellGridChart));
        const { result: cellGridResult, rerender: rerenderCellGrid } = renderHook(
            ({ skipFirst }) => useSpatialLoadTiming(deckRef, cellGridChart, describeLoad, false, skipFirst),
            { initialProps: { skipFirst: true } },
        );
        rerenderCellGrid({ skipFirst: false });
        now = 12000;
        deckRef.current = deckAt(0, true);
        cellGridResult.current();
        expect(recordSpatialLoaded).not.toHaveBeenCalled();
    });

    it("short-circuits per-frame work when both perf and browser telemetry are off", () => {
        browserTelemetryActive = false;
        const deck = deckAt(0, true);
        frame(2000, deck);

        expect(deck.deck?.getViewports).not.toHaveBeenCalled();
        expect(recordSpatialLoaded).not.toHaveBeenCalled();
    });

    it("waits for non-empty layers and keeps first load across initial framing moves", () => {
        frame(1500, deckAt(0));
        frame(1700, deckAt(1, false));
        expect(recordSpatialLoaded).not.toHaveBeenCalled();

        frame(2100, deckAt(1, true));
        expect(recordSpatialLoaded).toHaveBeenCalledTimes(1);
        expect(recordSpatialLoaded).toHaveBeenCalledWith("first", 1100, describeLoad());
    });
});
