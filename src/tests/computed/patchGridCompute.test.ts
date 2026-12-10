import { describe, expect, test } from "vitest";
import { patchGridCompute } from "@/computed/ops/patchGridCompute";
import type { Affine2 } from "@/spatial_stats/analysisFrame";

/** Cells on a regular lattice over [0, 400) × [0, 200), one per 10 units. */
function lattice() {
    const x: number[] = [];
    const y: number[] = [];
    for (let i = 5; i < 400; i += 10) {
        for (let j = 5; j < 200; j += 10) {
            x.push(i);
            y.push(j);
        }
    }
    return { x: Float32Array.from(x), y: Float32Array.from(y) };
}

const identity: Affine2 = [1, 0, 0, 1, 0, 0];

describe("patchGridCompute", () => {
    test("tiles the cells' extent and counts the cells in each patch", () => {
        const { x, y } = lattice();
        const r = patchGridCompute({
            x,
            y,
            affine: identity,
            sample: "s",
            size: 100,
            stride: 50,
            minCells: 1,
            resolution: 1,
        });
        expect(r.size).toBeGreaterThan(0);
        expect(r.columns.patch_id[0]).toMatch(/^s:patch_\d{5}$/);
        expect(new Set(r.columns.sample)).toEqual(new Set(["s"]));
        // a full interior patch of a 10-unit lattice holds 10 × 10 cells
        expect(Math.max(...r.columns.n_cells)).toBe(100);
        expect(r.geometry.length).toBe(r.size * 8);
    });

    test("keeps only patches with enough cells", () => {
        // a hole in one corner leaves the patches over it short of cells
        const full0 = lattice();
        const keep = Array.from(full0.x, (v, i) => v >= 100 || full0.y[i] >= 100);
        const x = full0.x.filter((_, i) => keep[i]);
        const y = full0.y.filter((_, i) => keep[i]);
        const all = patchGridCompute({
            x,
            y,
            affine: identity,
            sample: "s",
            size: 100,
            stride: 50,
            minCells: 0,
            resolution: 1,
        });
        const full = patchGridCompute({
            x,
            y,
            affine: identity,
            sample: "s",
            size: 100,
            stride: 50,
            minCells: 100,
            resolution: 1,
        });
        expect(full.size).toBeLessThan(all.size);
        expect(Math.min(...full.columns.n_cells)).toBeGreaterThanOrEqual(100);
    });

    test("geometry and bounds are in the frame", () => {
        const { x, y } = lattice();
        // the frame is data × 2, shifted by (1000, 0)
        const affine: Affine2 = [2, 0, 0, 2, 1000, 0];
        const r = patchGridCompute({ x, y, affine, sample: "s", size: 200, stride: 100, minCells: 1, resolution: 1 });
        const { x0, y0, x1, y1 } = r.columns;
        expect(Math.min(...x0)).toBeGreaterThanOrEqual(1000);
        expect(Array.from(r.geometry.subarray(0, 8))).toEqual([x0[0], y0[0], x1[0], y0[0], x1[0], y1[0], x0[0], y1[0]]);
        expect(x1[0] - x0[0]).toBe(200);
    });

    test("tiles are the stride-sized squares at the patches' centres, covering the region once", () => {
        const { x, y } = lattice();
        const r = patchGridCompute({
            x,
            y,
            affine: identity,
            sample: "s",
            size: 100,
            stride: 50,
            minCells: 1,
            resolution: 1,
        });
        const { cx, cy } = r.columns;
        const t = r.tiles;
        expect(Array.from(t.subarray(0, 8))).toEqual([
            cx[0] - 25,
            cy[0] - 25,
            cx[0] + 25,
            cy[0] - 25,
            cx[0] + 25,
            cy[0] + 25,
            cx[0] - 25,
            cy[0] + 25,
        ]);
        // with stride = size, a tile is the whole patch
        const whole = patchGridCompute({
            x,
            y,
            affine: identity,
            sample: "s",
            size: 100,
            stride: 100,
            minCells: 1,
            resolution: 1,
        });
        expect(Array.from(whole.tiles)).toEqual(Array.from(whole.geometry));
    });

    test("only the region's cells, when a region is given", () => {
        const { x, y } = lattice();
        const codes = Uint8Array.from(x, (v) => (v < 200 ? 0 : 1));
        const r = patchGridCompute({
            x,
            y,
            region: { codes, code: 0 },
            affine: identity,
            sample: "left",
            size: 100,
            stride: 50,
            minCells: 1,
            resolution: 1,
        });
        expect(Math.max(...r.columns.x1)).toBeLessThanOrEqual(200 + 1);
    });

    test("no cells, no patches", () => {
        const r = patchGridCompute({
            x: new Float32Array(),
            y: new Float32Array(),
            affine: identity,
            sample: "s",
            size: 100,
            stride: 50,
            minCells: 1,
            resolution: 1,
        });
        expect(r.size).toBe(0);
        expect(r.geometry.length).toBe(0);
    });
});
