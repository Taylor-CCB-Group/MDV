import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { f32AtLeast, f32AtMost, gpuCanEvaluate, gpuFiltering } from "@/datastore/gpuRangeFilter";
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

describe("gpuFiltering without WebGPU", () => {
    const restore = { asyncMinRows: RangeDimension.asyncFilterMinRows, ...gpuFiltering };
    let workers: ReturnType<typeof stubWorker>;
    beforeEach(() => {
        workers = stubWorker({ rangeFilter: true, filteredIndex: true });
        vi.spyOn(console, "log").mockImplementation(() => {});
        RangeDimension.asyncFilterMinRows = 0;
        Object.assign(gpuFiltering, { override: true, minRows: 0 });
    });
    afterEach(() => {
        RangeDimension.asyncFilterMinRows = restore.asyncMinRows;
        Object.assign(gpuFiltering, { override: restore.override, minRows: restore.minRows });
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    test("range filters and filtered indices fall back to their workers", async () => {
        const ds = createStore(6, [{ field: "x", datatype: "double", data: [0, 1, 2, 3, 4, 5] }]);
        const dim = ds.getDimension("range_dimension");
        await expect(dim.filter("filterRange", ["x"], { min: 1.5, max: 4 })).resolves.toBe(true);
        await settleFilters(ds);
        expect(passingRows(ds)).toEqual([2, 3, 4]);
        assertConsistent(ds);

        const indices = ds.getFilteredIndices();
        const [worker] = workers.filteredIndexWorkers;
        await vi.waitFor(() => expect(worker.queue.length).toBe(1));
        worker.runNext();
        expect(Array.from(await indices)).toEqual([2, 3, 4]);
    });

    /** A GPU client whose first request fails only when the test says so; later ones keep every row. */
    function stalledGpuClient() {
        let fail: (e: Error) => void = () => {};
        let calls = 0;
        const client = {
            evaluate: (_spec: unknown, size: number) => {
                calls++;
                if (calls === 1) return new Promise<Uint8Array>((_, reject) => (fail = reject));
                return Promise.resolve(new Uint8Array(Math.ceil(size / 4) * 4).fill(1));
            },
            cancelQueued() {},
            destroy() {},
        };
        return { client, calls: () => calls, fail: () => fail(new Error("device error")) };
    }

    test("a GPU request that fails after a newer one started does not go to the worker", async () => {
        vi.spyOn(console, "warn").mockImplementation(() => {});
        const ds = createStore(6, [{ field: "x", datatype: "double", data: [0, 1, 2, 3, 4, 5] }]);
        const dim = ds.getDimension("range_dimension");
        const stalled = stalledGpuClient();
        Object.assign(dim, { _gpuClient: Promise.resolve(stalled.client) });
        const first = dim.filter("filterRange", ["x"], { min: 1.5, max: 4 });
        await expect(dim.filter("filterRange", ["x"], { min: 0, max: 5 })).resolves.toBe(true);
        stalled.fail();
        await expect(first).resolves.toBe(false);
        expect(workers.rangeFilterWorkers).toHaveLength(0);
    });

    test("a GPU request that fails after destroy does not start a worker", async () => {
        vi.spyOn(console, "warn").mockImplementation(() => {});
        const ds = createStore(6, [{ field: "x", datatype: "double", data: [0, 1, 2, 3, 4, 5] }]);
        const dim = ds.getDimension("range_dimension");
        const stalled = stalledGpuClient();
        Object.assign(dim, { _gpuClient: Promise.resolve(stalled.client) });
        // after destroy nothing reports back, so give the fallback time to run instead of awaiting the filter
        void dim.filter("filterRange", ["x"], { min: 1.5, max: 4 });
        await vi.waitFor(() => expect(stalled.calls()).toBe(1));
        dim.destroy();
        stalled.fail();
        await new Promise((resolve) => setTimeout(resolve, 10));
        expect(workers.rangeFilterWorkers).toHaveLength(0);
    });

    test("destroy while the GPU device is being acquired runs neither the GPU nor the worker", async () => {
        const ds = createStore(6, [{ field: "x", datatype: "double", data: [0, 1, 2, 3, 4, 5] }]);
        const dim = ds.getDimension("range_dimension");
        const stalled = stalledGpuClient();
        let acquired: (client: typeof stalled.client) => void = () => {};
        Object.assign(dim, { _gpuClient: new Promise((resolve) => (acquired = resolve)) });
        void dim.filter("filterRange", ["x"], { min: 1.5, max: 4 });
        dim.destroy();
        acquired(stalled.client);
        await new Promise((resolve) => setTimeout(resolve, 10));
        expect(stalled.calls()).toBe(0);
        expect(workers.rangeFilterWorkers).toHaveLength(0);
    });
});

describe("gpuFilteringEnabled", () => {
    // fresh modules: an earlier test may have found no device, which is remembered per module
    const load = async () => {
        vi.resetModules();
        const { gpuFilteringEnabled } = await import("@/datastore/gpuRangeFilter");
        const { gpuFilteringSetting } = await import("@/lib/browserSettings");
        return { gpuFilteringEnabled, gpuFilteringSetting };
    };
    afterEach(() => {
        Reflect.deleteProperty(navigator, "gpu");
    });

    test("is on by default where WebGPU exists, and follows the setting", async () => {
        const { gpuFilteringEnabled, gpuFilteringSetting } = await load();
        expect(gpuFilteringSetting.defaultValue).toBe("gpu");
        Object.defineProperty(navigator, "gpu", { value: {}, configurable: true });
        expect(gpuFilteringEnabled()).toBe(true);
        gpuFilteringSetting.set("workers");
        expect(gpuFilteringEnabled()).toBe(false);
    });

    test("is off without WebGPU, whatever the setting", async () => {
        const { gpuFilteringEnabled, gpuFilteringSetting } = await load();
        gpuFilteringSetting.set("gpu");
        expect(gpuFilteringEnabled()).toBe(false);
    });
});

describe("GpuRangeFilterClient on a device that reports errors", () => {
    /** A stand-in GPUDevice: records uploads and submits, and pops `scopeError` from its error scopes. */
    function fakeDevice(limits: { maxStorageBufferBindingSize: number; maxBufferSize: number }) {
        const state: {
            uploads: number;
            submits: number;
            scopeError: { message: string } | null;
            depth: number;
            pipelines: number;
            usages: number[];
        } = {
            uploads: 0,
            submits: 0,
            scopeError: null,
            depth: 0,
            pipelines: 0,
            usages: [],
        };
        const buffer = () => ({
            size: 0,
            destroy() {},
            mapAsync: async () => {},
            getMappedRange: () => new ArrayBuffer(16),
            unmap() {},
        });
        const device = {
            limits,
            lost: new Promise(() => {}),
            createBuffer: (d: { size: number; usage: number }) => {
                state.usages.push(d.usage);
                return { ...buffer(), size: d.size };
            },
            createShaderModule: () => ({}),
            createComputePipeline: () => {
                state.pipelines++;
                return { getBindGroupLayout: () => ({}) };
            },
            createBindGroup: () => ({}),
            createCommandEncoder: () => ({
                beginComputePass: () => ({ setPipeline() {}, setBindGroup() {}, dispatchWorkgroups() {}, end() {} }),
                copyBufferToBuffer() {},
                finish: () => ({}),
            }),
            queue: {
                writeBuffer: (b: { size: number }) => {
                    if (b.size > 96) state.uploads++;
                },
                submit: () => {
                    state.submits++;
                },
            },
            pushErrorScope: () => {
                state.depth++;
            },
            popErrorScope: async () => {
                state.depth--;
                return state.scopeError;
            },
        };
        return { device, state };
    }

    const load = async (limits: { maxStorageBufferBindingSize: number; maxBufferSize: number }) => {
        vi.resetModules();
        const fake = fakeDevice(limits);
        const adapter = { limits, requestDevice: async () => fake.device };
        Object.defineProperty(navigator, "gpu", { value: { requestAdapter: async () => adapter }, configurable: true });
        const mod = await import("@/datastore/gpuRangeFilter");
        const client = await mod.GpuRangeFilterClient.create();
        if (!client) throw new Error("no client");
        return { ...fake, client, mod };
    };
    afterEach(() => {
        Reflect.deleteProperty(navigator, "gpu");
        vi.doUnmock("intraspatial/gpu/scan/streamCompact");
    });
    const spec = (data: Float32Array) => ({ kind: "range" as const, data, min: 0.25, max: 0.75 });

    test("refuses a column larger than the device can bind, without submitting", async () => {
        const { client, state, mod } = await load({
            maxStorageBufferBindingSize: 64,
            maxBufferSize: 1024,
        });
        await expect(client.evaluate(spec(new Float32Array(100)), 100)).rejects.toBeInstanceOf(
            mod.GpuFilterUnsupported,
        );
        expect(state.submits).toBe(0);
        expect(state.depth).toBe(0);
    });

    test("rejects when the error scopes catch an error, and uploads the column again next time", async () => {
        const { client, state, mod } = await load({
            maxStorageBufferBindingSize: 1 << 20,
            maxBufferSize: 1 << 20,
        });
        const data = new Float32Array(100);
        state.scopeError = { message: "binding too large" };
        await expect(client.evaluate(spec(data), 100)).rejects.toBeInstanceOf(mod.GpuFilterUnsupported);
        expect(state.depth).toBe(0);
        state.scopeError = null;
        await expect(client.evaluate(spec(data), 100)).resolves.toBeInstanceOf(Uint8Array);
        expect(state.uploads).toBe(2);
    });

    test("uploads arrays named transient again on every request, and reuses the rest", async () => {
        const { client, state } = await load({ maxStorageBufferBindingSize: 1 << 20, maxBufferSize: 1 << 20 });
        const column = new Float32Array(100);
        await client.evaluate(spec(column), 100);
        await client.evaluate(spec(column), 100);
        expect(state.uploads).toBe(1);
        const chartOwned = new Float32Array(100);
        await client.evaluate(spec(chartOwned), 100, new Set([chartOwned]));
        await client.evaluate(spec(chartOwned), 100, new Set([chartOwned]));
        expect(state.uploads).toBe(3);
    });

    test("forgetResidentColumn drops a copy without going through a client", async () => {
        const { client, state, mod } = await load({ maxStorageBufferBindingSize: 1 << 20, maxBufferSize: 1 << 20 });
        const column = new Float32Array(100);
        await client.evaluate(spec(column), 100);
        mod.forgetResidentColumn(column);
        await client.evaluate(spec(column), 100);
        expect(state.uploads).toBe(2);
    });

    test("after a failed request, its output buffer and pipeline are created again", async () => {
        const { client, state } = await load({ maxStorageBufferBindingSize: 1 << 20, maxBufferSize: 1 << 20 });
        /** STORAGE | COPY_SRC: the mask output, as opposed to columns, uniforms and staging */
        const outputs = () => state.usages.filter((u) => u === (0x80 | 0x04)).length;
        const data = new Float32Array(100);
        await client.evaluate(spec(data), 100);
        expect([outputs(), state.pipelines]).toEqual([1, 1]);
        state.scopeError = { message: "out of memory" };
        await expect(client.evaluate(spec(data), 100)).rejects.toThrow();
        state.scopeError = null;
        await client.evaluate(spec(data), 100);
        expect([outputs(), state.pipelines]).toEqual([2, 2]);
    });

    test("refuses an array shorter than the row count, without submitting", async () => {
        const { client, state, mod } = await load({ maxStorageBufferBindingSize: 1 << 20, maxBufferSize: 1 << 20 });
        await expect(client.evaluate(spec(new Float32Array(50)), 100)).rejects.toBeInstanceOf(mod.GpuFilterUnsupported);
        expect(state.submits).toBe(0);
    });

    test("filtered indices reject when the error scopes catch an error, and resolve otherwise", async () => {
        vi.doMock("intraspatial/gpu/scan/streamCompact", () => ({
            streamCompactGpu: async () => ({ indices: new Uint32Array([1, 3, 0, 0]), count: 2 }),
        }));
        const { state, mod } = await load({ maxStorageBufferBindingSize: 1 << 20, maxBufferSize: 1 << 20 });
        const filter = new Uint8Array([1, 0, 1, 0]);
        state.scopeError = { message: "out of memory" };
        await expect(mod.gpuFilteredIndices(filter)).rejects.toBeInstanceOf(mod.GpuFilterUnsupported);
        expect(state.depth).toBe(0);
        state.scopeError = null;
        const indices = await mod.gpuFilteredIndices(filter);
        expect(Array.from(indices ?? [])).toEqual([1, 3]);
        expect(state.depth).toBe(0);
    });
});
