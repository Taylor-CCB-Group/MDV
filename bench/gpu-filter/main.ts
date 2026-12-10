import Dimension from "../../src/datastore/Dimension.js";
import { GpuRangeFilterClient } from "../../src/datastore/gpuRangeFilter";
import { RangeFilterClient } from "../../src/datastore/rangeFilterClient";
import { evaluateFilterSpec, type FilterSpec } from "../../src/datastore/rangeFilterEval";

/**
 * Times RangeDimension's filter specs on the CPU (sync), on the filter worker (today's path for
 * large datasets) and on WebGPU, at several row counts. Results go to the page and to
 * `window.__bench` for `run.mjs`. Query params: `?n=100000,1000000` and `?reps=10`.
 */

type Kind = FilterSpec["kind"];
const KINDS: Kind[] = ["range", "square", "poly", "screenPoly"];
const params = new URLSearchParams(location.search);
const SIZES = (params.get("n") ?? "100000,1000000,10000000").split(",").map(Number);
const REPS = Number(params.get("reps") ?? 10);

type Columns = { x: Float32Array; y: Float32Array; z: Float32Array };

/** Two blobs plus uniform background in [0, 100]^3, ~0.1% NaN, in shared memory like DataStore columns. */
function makeColumns(n: number): Columns {
    const cols = ["x", "y", "z"].map(() => new Float32Array(new SharedArrayBuffer(n * 4)));
    let seed = 12345;
    const rnd = () => {
        seed = (seed * 1664525 + 1013904223) >>> 0;
        return seed / 2 ** 32;
    };
    const gauss = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(2 * Math.PI * rnd());
    for (let i = 0; i < n; i++) {
        const c = rnd();
        for (const col of cols) {
            col[i] = c < 0.4 ? 30 + 8 * gauss() : c < 0.8 ? 70 + 8 * gauss() : 100 * rnd();
        }
        if (rnd() < 0.001) cols[i % 3][i] = Number.NaN;
    }
    return { x: cols[0], y: cols[1], z: cols[2] };
}

function star(cx: number, cy: number, r: number, t: number, vertices = 24): Array<[number, number]> {
    return Array.from({ length: vertices }, (_, k) => {
        const a = (2 * Math.PI * k) / vertices + t * 0.01;
        const rr = k % 2 ? r : r * 0.55;
        return [cx + rr * Math.cos(a), cy + rr * Math.sin(a)];
    });
}

/** A spec of each kind, nudged by `t` so successive requests differ as they do while brushing. */
function makeSpec(kind: Kind, c: Columns, t: number): FilterSpec {
    const d = t * 0.05;
    switch (kind) {
        case "range":
            return { kind, data: c.x, min: 25 + d, max: 60 + d };
        case "square":
            return { kind, data1: c.x, data2: c.y, range1: [20 + d, 75 + d], range2: [20, 75] };
        case "poly":
            return { kind, data1: c.x, data2: c.y, points: star(50 + d, 50, 35, t) };
        case "screenPoly":
            // a mild perspective: pixels = 8 * data / (1 + z/1000)
            return {
                kind,
                data1: c.x,
                data2: c.y,
                data3: c.z,
                matrix: [8, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0.001, 0, 0, 0, 1],
                points: star(400 + d * 8, 400, 280, t),
            };
    }
}

const median = (xs: number[]) => {
    const s = [...xs].sort((a, b) => a - b);
    return s.length ? s[Math.floor(s.length / 2)] : Number.NaN;
};

async function timeIt(reps: number, fn: (t: number) => unknown | Promise<unknown>) {
    const times: number[] = [];
    for (let r = 0; r < reps; r++) {
        const t0 = performance.now();
        await fn(r + 1);
        times.push(performance.now() - t0);
    }
    return median(times);
}

const nextFrame = () => new Promise<number>((resolve) => requestAnimationFrame(resolve));

/**
 * One request per frame for `frames` frames, as a brush drag issues them (latest-wins clients
 * drop the stale ones). Reports how many results landed and their latency.
 */
async function brush(
    evaluate: (spec: FilterSpec, size: number) => Promise<Uint8Array | null>,
    kind: Kind,
    c: Columns,
    size: number,
    frames = 60,
) {
    const latencies: number[] = [];
    const pending: Promise<void>[] = [];
    for (let f = 0; f < frames; f++) {
        await nextFrame();
        const t0 = performance.now();
        pending.push(
            evaluate(makeSpec(kind, c, f + 100), size).then((mask) => {
                if (mask) latencies.push(performance.now() - t0);
            }),
        );
    }
    await Promise.all(pending);
    return { landed: latencies.length, frames, latency: median(latencies) };
}

/** Cost of the CPU commit that remains after a mask arrives (phase 1 keeps it). */
function commitCost(size: number, masks: Uint8Array[]) {
    const parent = {
        size,
        filterSize: size,
        filterArray: new Uint8Array(size),
        invalidateFilteredIndices() {},
    };
    const dim = new Dimension(parent);
    // biome-ignore lint/suspicious/noExplicitAny: the bench drives a private method directly
    const apply = (m: Uint8Array) => (dim as any)._applyInclude(m);
    apply(masks[0]);
    const times = masks.slice(1).map((m) => {
        const t0 = performance.now();
        apply(m);
        return performance.now() - t0;
    });
    return median(times);
}

type Row = {
    n: number;
    kind: Kind;
    selected: number;
    cpuSync: number;
    worker: number;
    gpuCold: number;
    gpuWarm: number;
    gpuResident: number;
    commit: number;
    mismatches: number;
    workerBrush: { landed: number; frames: number; latency: number };
    gpuBrush: { landed: number; frames: number; latency: number };
};

const fmt = (v: number) => (Number.isFinite(v) ? v.toFixed(v < 10 ? 2 : 1) : "–");

function render(rows: Row[], adapterInfo: string) {
    const table = document.getElementById("out") as HTMLTableElement;
    const head =
        "<tr><th>n</th><th>kind</th><th>kept</th><th>cpu sync</th><th>worker</th><th>gpu cold</th><th>gpu warm</th>" +
        "<th>gpu resident</th><th>commit</th><th>mismatch</th><th>brush worker</th><th>brush gpu</th></tr>";
    table.innerHTML =
        head +
        rows
            .map(
                (r) =>
                    `<tr><td>${r.n.toLocaleString()}</td><td>${r.kind}</td><td>${(100 * r.selected).toFixed(0)}%</td>` +
                    [r.cpuSync, r.worker, r.gpuCold, r.gpuWarm, r.gpuResident, r.commit]
                        .map((v) => `<td>${fmt(v)}</td>`)
                        .join("") +
                    `<td>${r.mismatches}</td>` +
                    [r.workerBrush, r.gpuBrush]
                        .map((b) => `<td>${b.landed}/${b.frames} @ ${fmt(b.latency)}</td>`)
                        .join("") +
                    "</tr>",
            )
            .join("");
    (document.getElementById("status") as HTMLElement).textContent =
        `${adapterInfo} — median ms over ${REPS} runs; brush = results landed / frames issued @ median latency ms`;
}

async function main() {
    const gpu = await GpuRangeFilterClient.create();
    if (!gpu) throw new Error("WebGPU unavailable");
    const info = (gpu.device as GPUDevice & { adapterInfo?: GPUAdapterInfo }).adapterInfo;
    const adapterInfo = info ? `${info.vendor} ${info.architecture} ${info.description}`.trim() : "WebGPU";
    const rows: Row[] = [];
    for (const n of SIZES) {
        const c = makeColumns(n);
        const worker = new RangeFilterClient(
            () => new Worker(new URL("../../src/datastore/rangeFilterWorker.ts", import.meta.url), { type: "module" }),
        );
        const workerEval = (spec: FilterSpec) => worker.evaluate(spec, n);
        await workerEval(makeSpec("range", c, 0)); // spin the worker up
        for (const kind of KINDS) {
            const cpuMask = new Uint8Array(n);
            const cpuSync = await timeIt(Math.min(REPS, 5), (t) =>
                evaluateFilterSpec(makeSpec(kind, c, t), n, cpuMask),
            );
            const workerMs = await timeIt(REPS, (t) => workerEval(makeSpec(kind, c, t)));
            const t0 = performance.now();
            await gpu.evaluate(makeSpec(kind, c, 0), n);
            const gpuCold = performance.now() - t0;
            const gpuWarm = await timeIt(REPS, (t) => gpu.evaluate(makeSpec(kind, c, t), n));
            const gpuResident = await timeIt(REPS, (t) => gpu.evaluateResident(makeSpec(kind, c, t), n));

            const ref = new Uint8Array(n);
            evaluateFilterSpec(makeSpec(kind, c, 7), n, ref);
            const got = (await gpu.evaluate(makeSpec(kind, c, 7), n)) as Uint8Array;
            let mismatches = 0;
            let selected = 0;
            for (let i = 0; i < n; i++) {
                if (ref[i] !== got[i]) mismatches++;
                selected += ref[i];
            }
            const masks: Uint8Array[] = [];
            for (let t = 1; t <= 6; t++) {
                const m = new Uint8Array(n);
                evaluateFilterSpec(makeSpec(kind, c, t * 20), n, m);
                masks.push(m);
            }
            const commit = commitCost(n, masks);
            const workerBrush = await brush((s) => workerEval(s), kind, c, n);
            const gpuBrush = await brush((s, size) => gpu.evaluate(s, size), kind, c, n);
            rows.push({
                n,
                kind,
                selected: selected / n,
                cpuSync,
                worker: workerMs,
                gpuCold,
                gpuWarm,
                gpuResident,
                commit,
                mismatches,
                workerBrush,
                gpuBrush,
            });
            render(rows, adapterInfo);
        }
        worker.terminate();
    }
    return { adapterInfo, reps: REPS, rows };
}

const w = window as Window & { __bench?: unknown; __benchError?: string };
main()
    .then((result) => {
        w.__bench = result;
        (document.getElementById("status") as HTMLElement).append(" — done");
    })
    .catch((e) => {
        w.__benchError = String(e?.stack ?? e);
        (document.getElementById("status") as HTMLElement).textContent = `failed: ${w.__benchError}`;
    });
