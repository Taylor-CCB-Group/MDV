import { Matrix4 } from "@math.gl/core";
import { describe, expect, test } from "vitest";
import { frameToChartMatrix, quadGeometry, RangeTweens } from "@/react/spatialdata/computed_element_layers";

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

    test("move a colour range to a new one over time, carrying on from where it is if it changes again", () => {
        const tweens = new RangeTweens(100);
        const at = (min: number, max: number, now: number) => tweens.at(new Map([["k", [min, max] as const]]), now);
        // first seen: drawn as it is
        expect(at(0, 10, 0)).toEqual({ ranges: new Map([["k", [0, 10]]]), moving: false });
        // widened: starts where it was, eases to the new range, then rests
        expect(at(0, 20, 1000).ranges.get("k")).toEqual([0, 10]);
        const half = at(0, 20, 1050);
        expect(half.moving).toBe(true);
        expect(half.ranges.get("k")).toEqual([0, 15]);
        // changed again mid-way: from 15, not from 10 or 20
        expect(at(0, 40, 1050).ranges.get("k")).toEqual([0, 15]);
        expect(at(0, 40, 1150)).toEqual({ ranges: new Map([["k", [0, 40]]]), moving: false });
        // missing for a moment (a table being replaced), then back with a new range: still eased
        tweens.at(new Map(), 1200);
        expect(at(0, 80, 1300).ranges.get("k")).toEqual([0, 40]);
    });
});
