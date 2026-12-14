import { Matrix4 } from "@math.gl/core";
import { describe, expect, test } from "vitest";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import type DataStore from "@/datastore/DataStore";
import {
    type ComputedLayerInput,
    computedElementRegion,
    computedLayersByRegion,
    frameToChartMatrix,
    quadGeometry,
} from "@/react/spatialdata/computed_element_layers";

describe("computed element layers", () => {
    test("place frame geometry on a chart whose datasource is in another space", () => {
        // the chart's positions are frame / 2, shifted: frame = 2 · data + (100, 50)
        const chartFrame = { toAnalysis: Array.from(new Matrix4().translate([100, 50, 0]).scale([2, 2, 1])) };
        const m = frameToChartMatrix(chartFrame, new Matrix4().identity());
        expect(Array.from(m.transformAsPoint([300, 250, 0]))).toEqual([100, 100, 0]);
        // then the chart's own data → world, as for its scatter
        const scaled = frameToChartMatrix(chartFrame, new Matrix4().scale([0.5, 0.5, 1]));
        expect(Array.from(scaled.transformAsPoint([300, 250, 0]))).toEqual([50, 50, 0]);
    });

    test("draw tiles when the result has them, else the shapes", () => {
        const geometry = new Float32Array(8);
        const tiles = new Float32Array(8);
        expect(quadGeometry({ geometry, tiles }, "tiles")).toBe(tiles);
        expect(quadGeometry({ geometry, tiles }, "shapes")).toBe(geometry);
        expect(quadGeometry({ geometry }, "tiles")).toBe(geometry);
        expect(quadGeometry({ size: 0 })).toBeUndefined();
    });

    test("a grid draws each element in its own region's cell, through that region's frame", () => {
        // a table of two patches, both passing its filter
        const store = {
            size: 2,
            filterSize: 2,
            filterArray: new Uint8Array(2),
            columnIndex: {},
            getColorFunction: () => () => [0, 0, 0],
        } as unknown as DataStore;
        const geometry = new Float32Array(16);
        const input = (id: string, region: string | undefined): ComputedLayerInput => ({
            id,
            region,
            store,
            geometry,
            opacity: 0.6,
            colorBy: "n_cells",
        });
        // data columns → world as the scatter places them; each region's frame is its own
        const dataToWorld = new Matrix4().scale([0.5, 0.5, 1]);
        const frameA = { toAnalysis: Array.from(new Matrix4().scale([0.325, 0.325, 1])) };
        const frameB = { toAnalysis: Array.from(new Matrix4().translate([100, 0, 0])) };
        const byRegion = computedLayersByRegion(
            [
                input("computed:a", "A"),
                input("computed:b", "B"),
                // a region whose frame is not resolved yet, one with no region, one not computed yet
                input("computed:c", "C"),
                input("computed:none", undefined),
                { ...input("computed:pending", "A"), store: undefined },
            ],
            new Map([
                ["A", frameA],
                ["B", frameB],
            ]),
            dataToWorld,
        );
        expect([...byRegion.keys()].sort()).toEqual(["A", "B"]);
        const [a] = byRegion.get("A") ?? [];
        // ids stay the render stack entry's, so the stack orders the layer in each cell
        expect(byRegion.get("A")?.map((l) => l.id)).toEqual(["computed:a"]);
        expect(Array.from(a.props.modelMatrix as Matrix4)).toEqual(Array.from(frameToChartMatrix(frameA, dataToWorld)));
        const [b] = byRegion.get("B") ?? [];
        // 100 µm along x in B's frame is the data origin, which the scatter puts at the world origin
        expect(new Matrix4(b.props.modelMatrix as Matrix4).transformAsPoint([100, 0, 0])).toEqual([0, 0, 0]);
    });

    test("an element's region is its output's coordinates region", () => {
        const element = {
            output: {
                kind: "element",
                elementType: "shapes",
                name: "p",
                coordinates: { datasource: "cells", region: "S1" },
                table: { name: "p", key: "patch_id", columns: [] },
            },
        } as unknown as ComputedNodeSpec;
        expect(computedElementRegion(element)).toBe("S1");
        expect(
            computedElementRegion({ output: { kind: "datasource" } } as unknown as ComputedNodeSpec),
        ).toBeUndefined();
        expect(computedElementRegion(undefined)).toBeUndefined();
    });
});
