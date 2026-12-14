/**
 * PROTOTYPE (see ./model.ts): the region-free patch grid's layer for each cell in view of a grid by
 * region. The grid reports its cells in view; each one's region is pulled, and its result drawn
 * in its cell through its region's frame, under the render stack entry's id so the stack orders it.
 */
import type { Layer } from "@deck.gl/core";
import type { Matrix4 } from "@math.gl/core";
import type { RenderStack } from "@spatialdata/layers";
import { walkRenderStackEntries } from "@spatialdata/layers";
import { PolygonLayer } from "deck.gl";
import { autorun } from "mobx";
import { useEffect, useMemo, useState } from "react";
import type DataStore from "@/datastore/DataStore";
import { frameToChartMatrix } from "@/react/spatialdata/computed_element_layers";
import { REGION_FREE_ENTRY_ID, regionFree } from "./model";

const NONE: ReadonlyMap<string, Layer[]> = new Map();

/** Viridis-ish, from few cells (dark) to many (yellow). */
function ramp(t: number): [number, number, number] {
    const stops: [number, number, number][] = [
        [68, 1, 84],
        [59, 82, 139],
        [33, 145, 140],
        [94, 201, 98],
        [253, 231, 37],
    ];
    const x = Math.min(Math.max(t, 0), 1) * (stops.length - 1);
    const i = Math.min(Math.floor(x), stops.length - 2);
    const f = x - i;
    const [a, b] = [stops[i], stops[i + 1]];
    return [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f];
}

function hasEntry(stack: RenderStack | undefined) {
    if (!stack) return false;
    for (const e of walkRenderStackEntries(stack.entries)) if (e.id === REGION_FREE_ENTRY_ID) return true;
    return false;
}

export function useRegionFreeLayers(
    stack: RenderStack | undefined,
    dataStore: DataStore,
    regionsInView: readonly string[],
    dataToWorld: Matrix4,
): ReadonlyMap<string, Layer[]> {
    const model = regionFree.get();
    const drawn = !!model && hasEntry(stack);
    const inViewKey = regionsInView.join("\0");
    // biome-ignore lint/correctness/useExhaustiveDependencies: `inViewKey` stands for `regionsInView`
    useEffect(() => {
        if (drawn) model.setInView(dataStore, regionsInView);
    }, [drawn, model, dataStore, inViewKey]);

    // re-read results when a run settles or a frame resolves
    const [tick, setTick] = useState(0);
    useEffect(() => {
        if (!model) return;
        return autorun(() => {
            void model.version;
            void model.frames.size;
            void [...model.states.values()];
            setTick((t) => t + 1);
        });
    }, [model]);

    // biome-ignore lint/correctness/useExhaustiveDependencies: `tick` and `inViewKey` stand for the model's state
    return useMemo(() => {
        if (!drawn || !model) return NONE;
        const byRegion = new Map<string, Layer[]>();
        const results = regionsInView.flatMap((region) => {
            const r = model.result(region);
            return r ? [{ region, ...r }] : [];
        });
        // one colour scale across the regions in view, so cells compare
        let max = 1;
        for (const { result } of results) for (const n of result.columns.n_cells) max = Math.max(max, n);
        for (const { region, result, stale } of results) {
            const frame = model.frames.get(region);
            if (!frame) continue;
            const g = result.tiles;
            const n = result.columns.n_cells;
            byRegion.set(region, [
                new PolygonLayer<number>({
                    id: REGION_FREE_ENTRY_ID,
                    data: Array.from({ length: result.size }, (_, i) => i),
                    getPolygon: (i: number) => {
                        const o = i * 8;
                        return [
                            [g[o], g[o + 1]],
                            [g[o + 2], g[o + 3]],
                            [g[o + 4], g[o + 5]],
                            [g[o + 6], g[o + 7]],
                        ];
                    },
                    getFillColor: (i: number) => [...ramp(n[i] / max), 255],
                    getLineColor: stale ? [255, 120, 0, 200] : [255, 255, 255, 90],
                    lineWidthMinPixels: stale ? 2 : 1,
                    stroked: true,
                    filled: true,
                    // a stale result stays on screen, dimmed and outlined, until its new one lands
                    opacity: stale ? 0.35 : 0.7,
                    modelMatrix: frameToChartMatrix(frame, dataToWorld),
                    updateTriggers: { getFillColor: [max], getLineColor: [stale] },
                }),
            ]);
        }
        return byRegion;
    }, [drawn, model, tick, inViewKey, dataToWorld]);
}
