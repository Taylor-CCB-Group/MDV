import DataStore from "../../src/datastore/DataStore.js";
import { gpuFiltering } from "../../src/datastore/gpuRangeFilter";

/**
 * End-to-end check of the `gpuFiltering` wiring in a real DataStore: the same range and polygon
 * filters with the flag off (workers) and on (GPU), comparing passing rows, filtered indices and
 * timings. `?n=1000000`.
 */
const n = Number(new URLSearchParams(location.search).get("n") ?? 1_000_000);

function makeStore() {
    const ds = new DataStore(n, {
        name: "bench",
        size: n,
        columns: ["x", "y"].map((field) => ({ field, name: field, datatype: "double" })),
    } as never);
    let seed = 99;
    const rnd = () => {
        seed = (seed * 1664525 + 1013904223) >>> 0;
        return (100 * seed) / 2 ** 32;
    };
    for (const field of ["x", "y"]) ds.setColumnData(field, Array.from({ length: n }, rnd));
    return ds;
}

async function run(gpu: boolean) {
    gpuFiltering.override = gpu;
    const ds = makeStore();
    const range = ds.getDimension("range_dimension");
    const poly = ds.getDimension("range_dimension");
    // a cold round (device, uploads, pipelines), then a warm one with new arguments, as a second brush would be
    const round = async (shift: number) => {
        const t0 = performance.now();
        await range.filter("filterRange", ["x"], { min: 20 + shift, max: 70 + shift });
        await poly.filter(
            "filterPoly",
            ["x", "y"],
            [
                [10 + shift, 10],
                [90, 20],
                [60, 90],
                [30, 50],
            ],
        );
        const filterMs = performance.now() - t0;
        const t1 = performance.now();
        const indices = await ds.getFilteredIndices();
        return { filterMs, indicesMs: performance.now() - t1, indices };
    };
    const cold = await round(0);
    const { filterMs, indicesMs, indices } = await round(1);
    return {
        filterSize: ds.filterSize,
        indices,
        filterMs,
        indicesMs,
        cold: { filter: cold.filterMs, indices: cold.indicesMs },
    };
}

const w = window as Window & { __bench?: unknown; __benchError?: string };
(async () => {
    const cpu = await run(false);
    const gpu = await run(true);
    const same = cpu.indices.length === gpu.indices.length && cpu.indices.every((v, i) => v === gpu.indices[i]);
    w.__bench = {
        n,
        filterSize: [cpu.filterSize, gpu.filterSize],
        indicesMatch: same,
        sharedOutput: gpu.indices.buffer instanceof SharedArrayBuffer,
        warmMs: {
            worker: { filter: cpu.filterMs, indices: cpu.indicesMs },
            gpu: { filter: gpu.filterMs, indices: gpu.indicesMs },
        },
        coldMs: { worker: cpu.cold, gpu: gpu.cold },
    };
    (document.getElementById("status") as HTMLElement).textContent = JSON.stringify(w.__bench);
})().catch((e) => {
    w.__benchError = String(e?.stack ?? e);
});
