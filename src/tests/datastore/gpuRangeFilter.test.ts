import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { f32AtLeast, f32AtMost, gpuCanEvaluate } from "@/datastore/gpuRangeFilter";
import RangeDimension from "@/datastore/RangeDimension";
import { assertConsistent, createStore, passingRows, rng, settleFilters, stubWorker } from "./dimensionHarness";

describe("f32 bounds", () => {
    const random = rng(7);
    const values = [
        0,
        -0,
        1,
        -1,
        0.1,
        -0.1,
        1 / 3,
        1e-40,
        -1e-40,
        3.4028235677973366e38,
        1e39,
        -1e39,
        Number.POSITIVE_INFINITY,
        Number.NEGATIVE_INFINITY,
        ...Array.from({ length: 500 }, () => (random() - 0.5) * 10 ** Math.floor(random() * 20 - 10)),
    ];
    const f32s = new Float32Array([
        ...values,
        ...values.map((v) => v * (1 + 1e-7)),
        ...values.map((v) => v * (1 - 1e-7)),
    ]);

    test("f32AtLeast(v) is an f32 that x >= compares against exactly as v", () => {
        for (const v of values) {
            const b = f32AtLeast(v);
            expect(Math.fround(b)).toBe(b);
            for (const x of f32s) {
                if (x >= v !== x >= b) throw new Error(`x=${x} v=${v} bound=${b}`);
            }
        }
    });

    test("f32AtMost(v) is an f32 that x <= compares against exactly as v", () => {
        for (const v of values) {
            const b = f32AtMost(v);
            expect(Math.fround(b)).toBe(b);
            for (const x of f32s) {
                if (x <= v !== x <= b) throw new Error(`x=${x} v=${v} bound=${b}`);
            }
        }
    });
});

test("gpuCanEvaluate only accepts f32 value columns", () => {
    const f = new Float32Array(4);
    const i = new Int32Array(4);
    expect(gpuCanEvaluate({ kind: "range", data: f, min: 0, max: 1 })).toBe(true);
    expect(gpuCanEvaluate({ kind: "range", data: i, min: 0, max: 1 })).toBe(false);
    expect(gpuCanEvaluate({ kind: "poly", data1: f, data2: i, points: [] })).toBe(false);
    expect(gpuCanEvaluate({ kind: "screenPoly", data1: f, data2: f, data3: f, matrix: [], points: [] })).toBe(true);
});

describe("RangeDimension.gpuFilter without WebGPU", () => {
    const restore = { minRows: RangeDimension.asyncFilterMinRows, gpu: RangeDimension.gpuFilter };
    beforeEach(() => {
        stubWorker({ rangeFilter: true });
        vi.spyOn(console, "log").mockImplementation(() => {});
        RangeDimension.asyncFilterMinRows = 0;
        RangeDimension.gpuFilter = true;
    });
    afterEach(() => {
        RangeDimension.asyncFilterMinRows = restore.minRows;
        RangeDimension.gpuFilter = restore.gpu;
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    test("falls back to the worker", async () => {
        const ds = createStore(6, [{ field: "x", datatype: "double", data: [0, 1, 2, 3, 4, 5] }]);
        const dim = ds.getDimension("range_dimension");
        const done = dim.filter("filterRange", ["x"], { min: 1.5, max: 4 });
        await expect(done).resolves.toBe(true);
        await settleFilters(ds);
        expect(passingRows(ds)).toEqual([2, 3, 4]);
        assertConsistent(ds);
    });
});
