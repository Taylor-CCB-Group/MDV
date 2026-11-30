import type { DeckGLRef, Layer, LayersList } from "deck.gl";
import { type RefObject, useCallback, useEffect, useRef, useState } from "react";
import { isBrowserTelemetryActive } from "@/utils/browserTelemetry";
import { recordSpatialLoaded, spatialPerfEnabled } from "./perf";

/**
 * Finds when the SpatialData.js canvas has drawn every layer fully loaded, and reports
 * how long that took through `recordSpatialLoaded` in `perf.ts`.
 *
 * deck.gl's `layer.isLoaded` is only true once a layer's data has arrived, and for the
 * tile layers that draw images, once every tile in view has loaded. So the first frame
 * drawn while every layer reports loaded (and `@spatialdata/vis` is not still fetching
 * store elements into new layers) is when the user sees the finished picture.
 *
 * - `first`: from when the chart opened (`useMarkSpatialChartOpened`) to that frame.
 * - `settle`: from the last frame whose viewport moved to that frame. Only recorded when
 *   the move left some layer loading, so moving over tiles already in memory adds nothing.
 *
 * The viewport is read from deck itself after each frame, because the chart's view
 * state prop does not change on every pan or zoom.
 */

const openedAt = new WeakMap<object, number>();
/** Charts whose first load is recorded, so a canvas remount does not report it again. */
const firstLoaded = new WeakSet<object>();

/** Call in the chart's root component, so `first` includes opening the store. */
export function useMarkSpatialChartOpened(chart: object) {
    useState(() => {
        if (!openedAt.has(chart)) openedAt.set(chart, performance.now());
        return null;
    });
}

/** Reset the `first` start time, e.g. when retrying after a failed store load. */
export function resetSpatialChartOpened(chart: object) {
    openedAt.set(chart, performance.now());
}

/** Mark `first` as inapplicable (e.g. chart started in region/density grid mode). */
export function skipSpatialFirstLoad(chart: object) {
    firstLoaded.add(chart);
}

function flattenLayers(layers: LayersList, out: Layer[] = []): Layer[] {
    for (const layer of layers) {
        if (Array.isArray(layer)) flattenLayers(layer, out);
        else if (layer) out.push(layer);
    }
    return out;
}

type Pending = { kind: "first" | "settle"; since: number; waited: boolean };

export function useSpatialLoadTiming(
    deckRef: RefObject<DeckGLRef | null>,
    chart: object,
    describe: () => Record<string, string>,
    isLoading = false,
    skipFirst = false,
) {
    const pending = useRef<Pending | null>(
        firstLoaded.has(chart)
            ? null
            : { kind: "first", since: openedAt.get(chart) ?? performance.now(), waited: true },
    );
    const lastViewport = useRef<string | null>(null);
    // Read via ref so `onAfterRender` keeps its identity across `isLoading` transitions.
    const isLoadingRef = useRef(isLoading);
    isLoadingRef.current = isLoading;

    useEffect(() => {
        if (!skipFirst) return;
        firstLoaded.add(chart);
        if (pending.current?.kind === "first") pending.current = null;
    }, [chart, skipFirst]);

    // Runs after every frame while perf or browser telemetry can still record. Once both
    // are settled off, neither can turn on without a reload, so this becomes a cheap no-op.
    return useCallback(() => {
        if (!spatialPerfEnabled && !isBrowserTelemetryActive()) return;
        const deck = deckRef.current?.deck;
        if (!deck) return;
        const now = performance.now();

        const viewport = deck.getViewports()[0];
        if (viewport) {
            const key = `${viewport.width}x${viewport.height} ${viewport.zoom} ${viewport.center}`;
            const moved = lastViewport.current !== null && key !== lastViewport.current;
            lastViewport.current = key;
            // Opening the chart frames the view; that wait belongs to `first`.
            if (moved && pending.current?.kind !== "first") {
                pending.current = { kind: "settle", since: now, waited: false };
            }
        }

        const current = pending.current;
        if (!current) return;
        if (isLoadingRef.current) {
            current.waited = true;
            return;
        }
        const drawn = flattenLayers(deck.props.layers);
        if (drawn.length === 0) return;
        if (!drawn.every((layer) => layer.isLoaded)) {
            current.waited = true;
            return;
        }
        pending.current = null;
        if (current.kind === "first") firstLoaded.add(chart);
        if (current.waited) recordSpatialLoaded(current.kind, now - current.since, describe());
    }, [deckRef, chart, describe]);
}
