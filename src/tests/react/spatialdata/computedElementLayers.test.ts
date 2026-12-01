import { Matrix4 } from "@math.gl/core";
import { describe, expect, test } from "vitest";
import { frameToChartMatrix, quadGeometry } from "@/react/spatialdata/computed_element_layers";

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
});
