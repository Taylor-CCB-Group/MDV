import { streamCompactGpu } from "intraspatial/gpu/scan/streamCompact";
import { gpuFilteringSetting } from "@/lib/browserSettings";
import type { FilterSpec, NumericArray } from "./rangeFilterEval";

/**
 * Evaluates RangeDimension filter specs with WebGPU compute, as a sibling of `RangeFilterClient`
 * (same `evaluate(spec, size)` contract, latest-wins). Used when {@link gpuFilteringEnabled}.
 *
 * Phase-1 shape: columns are uploaded once and stay resident (keyed by the typed array), each
 * request runs one kernel that writes a byte-per-row mask (four rows per u32 word, so the
 * readback is the same layout `Dimension.commitFilter` takes), and the mask is read back.
 *
 * Differences from `rangeFilterEval.ts`:
 * - Column values are f32 on the GPU. Only `Float32Array` columns are exact; other arrays are
 *   converted, which loses precision above 2^24. Callers should fall back for those.
 * - `range` / `square` bounds are rounded inwards to f32 (the smallest f32 >= min, the largest
 *   f32 <= max). For f32 data that gives the same result as the f64 comparison.
 * - `poly` / `screenPoly` arithmetic is f32 rather than f64, so rows within rounding error of an
 *   edge can land on the other side (1–2 rows in 10M in testing).
 * - Resident columns are cached by array identity. DataStore calls {@link forgetResidentColumn}
 *   when a column changes; arrays a chart passes in itself (not store columns) are named in
 *   `evaluate`'s `transient` and uploaded again on every request, since their owner may rewrite them.
 */

/**
 * GPU filtering, chosen by the "Filtering" browser setting (on by default). When on,
 * `RangeDimension` evaluates filters at or above its async thresholds with
 * {@link GpuRangeFilterClient}, and `DataStore.getFilteredIndices` lists passing rows with
 * intraspatial's GPU stream compaction from `minRows` rows. Both fall back to their workers.
 *
 * `override` (tests) forces it on or off regardless of the setting and of WebGPU
 * being present.
 */
export const gpuFiltering: { minRows: number; override: boolean | null } = { minRows: 100_000, override: null };

/** Set once no WebGPU device could be had, so later requests go straight to the workers. */
let deviceUnavailable = false;

/** Whether filters should try the GPU path; false without WebGPU, so there is no extra async hop. */
export function gpuFilteringEnabled(): boolean {
    if (gpuFiltering.override !== null) return gpuFiltering.override;
    if (deviceUnavailable || typeof navigator === "undefined" || !navigator.gpu) return false;
    return gpuFilteringSetting.get() === "gpu";
}

/**
 * The ascending indices of rows whose `filterArray` byte is 0 (DataStore's "passes every filter"),
 * compacted on the GPU. `filterArray` is copied to the GPU before this returns, so the result is
 * for the filter as it is now. Resolves to `null` without WebGPU.
 */
export function gpuFilteredIndices(filterArray: Uint8Array): Promise<Uint32Array | null> {
    // a private copy: it is read after awaits, by which time the filter may have changed
    const snapshot = filterArray.slice();
    const run = compacting.then(() => compactOnGpu(snapshot));
    compacting = run.catch(() => {});
    return run;
}

/**
 * Compactions run one at a time, so the error scopes each pushes are the ones it pops: the
 * scopes stay open across awaits, and interleaved requests would pop each other's.
 */
let compacting: Promise<unknown> = Promise.resolve();

/**
 * `streamCompactGpu` throws for an over-limit binding itself; the scopes catch what it can't
 * check, such as a failed allocation, which would otherwise read back stale indices.
 */
async function compactOnGpu(snapshot: Uint8Array): Promise<Uint32Array | null> {
    const device = await getFilterDevice();
    if (!device) return null;
    device.pushErrorScope("out-of-memory");
    device.pushErrorScope("validation");
    const outcome = await streamCompactGpu(snapshot, { pass: "eq", value: 0, device }).then(
        (compacted) => ({ compacted, thrown: undefined }),
        (thrown: unknown) => ({ compacted: null, thrown: thrown ?? new Error("compaction failed") }),
    );
    const errors = await Promise.all([device.popErrorScope(), device.popErrorScope()]);
    if (outcome.thrown !== undefined || !outcome.compacted) throw outcome.thrown;
    const error = errors.find((e) => e !== null);
    if (error) throw new GpuFilterUnsupported(`GPU compaction failed: ${error.message}`);
    const { indices, count } = outcome.compacted;
    // shared, like the worker's output, so it can be handed to other workers without a copy
    const out = new Uint32Array(new SharedArrayBuffer(count * Uint32Array.BYTES_PER_ELEMENT));
    out.set(indices.subarray(0, count));
    return out;
}

/** Thrown for specs this prototype cannot evaluate exactly; callers fall back to the CPU. */
export class GpuFilterUnsupported extends Error {}

type Job = {
    spec: FilterSpec;
    size: number;
    transient: ReadonlySet<NumericArray>;
    resolve: (mask: Uint8Array | null) => void;
    reject: (error: unknown) => void;
};

type Kind = FilterSpec["kind"];

const WG = 256;
/** GPUBufferUsage / GPUMapMode values, spelled out: the globals are absent outside WebGPU browsers. */
const Usage = { MAP_READ: 0x1, COPY_SRC: 0x4, COPY_DST: 0x8, UNIFORM: 0x40, STORAGE: 0x80 } as const;
const MAP_MODE_READ = 0x1;
/** uniform layout: mat4x4 (64) + vec4 bounds (16) + n, nPoints, regionIndex, hasRegion (16) */
const UNIFORM_BYTES = 96;

const PREAMBLE = /* wgsl */ `
struct P {
    m: mat4x4<f32>,
    bounds: vec4<f32>,
    n: u32,
    nPoints: u32,
    regionIndex: f32,
    hasRegion: u32,
};
@group(0) @binding(0) var<uniform> p: P;
@group(0) @binding(1) var<storage, read_write> outWords: array<u32>;

fn isNan(v: f32) -> bool {
    let b = bitcast<u32>(v);
    return (b & 0x7f800000u) == 0x7f800000u && (b & 0x007fffffu) != 0u;
}
fn isFinite(v: f32) -> bool {
    return (bitcast<u32>(v) & 0x7f800000u) != 0x7f800000u;
}
`;

const POLY_FNS = /* wgsl */ `
fn inPoly(x: f32, y: f32) -> bool {
    var inside = false;
    var prev = p.nPoints - 1u;
    for (var curr = 0u; curr < p.nPoints; curr++) {
        let a = points[curr];
        let b = points[prev];
        if ((a.y > y) != (b.y > y) && x < ((b.x - a.x) * (y - a.y)) / (b.y - a.y) + a.x) {
            inside = !inside;
        }
        prev = curr;
    }
    return inside;
}
`;

const KEEP: Record<Kind, string> = {
    range: /* wgsl */ `
@group(0) @binding(2) var<storage, read> data1: array<f32>;
fn keep(i: u32) -> bool {
    let v = data1[i];
    return !isNan(v) && v >= p.bounds.x && v <= p.bounds.y;
}`,
    square: /* wgsl */ `
@group(0) @binding(2) var<storage, read> data1: array<f32>;
@group(0) @binding(3) var<storage, read> data2: array<f32>;
fn keep(i: u32) -> bool {
    let v1 = data1[i];
    let v2 = data2[i];
    return isFinite(v1) && isFinite(v2)
        && v1 >= p.bounds.x && v1 <= p.bounds.y && v2 >= p.bounds.z && v2 <= p.bounds.w;
}`,
    poly: /* wgsl */ `
@group(0) @binding(2) var<storage, read> data1: array<f32>;
@group(0) @binding(3) var<storage, read> data2: array<f32>;
@group(0) @binding(5) var<storage, read> points: array<vec2<f32>>;
@group(0) @binding(6) var<storage, read> region: array<f32>;
${POLY_FNS}
fn keep(i: u32) -> bool {
    let x = data1[i];
    let y = data2[i];
    if (!isFinite(x) || !isFinite(y)) { return false; }
    if (x < p.bounds.x || y < p.bounds.y || x > p.bounds.z || y > p.bounds.w) { return false; }
    if (p.hasRegion != 0u && region[i] != p.regionIndex) { return false; }
    return inPoly(x, y);
}`,
    screenPoly: /* wgsl */ `
@group(0) @binding(2) var<storage, read> data1: array<f32>;
@group(0) @binding(3) var<storage, read> data2: array<f32>;
@group(0) @binding(4) var<storage, read> data3: array<f32>;
@group(0) @binding(5) var<storage, read> points: array<vec2<f32>>;
${POLY_FNS}
fn keep(i: u32) -> bool {
    let X = data1[i];
    let Y = data2[i];
    let Z = data3[i];
    if (isNan(X) || isNan(Y) || isNan(Z)) { return false; }
    let c = p.m * vec4<f32>(X, Y, Z, 1.0);
    if (!(c.w > 0.0)) { return false; }
    let x = c.x / c.w;
    let y = c.y / c.w;
    if (!(x >= p.bounds.x && x <= p.bounds.z && y >= p.bounds.y && y <= p.bounds.w)) { return false; }
    return inPoly(x, y);
}`,
};

const MAIN = /* wgsl */ `
@compute @workgroup_size(${WG})
fn main(@builtin(global_invocation_id) g: vec3<u32>, @builtin(num_workgroups) nw: vec3<u32>) {
    let w = g.y * nw.x * ${WG}u + g.x;
    let base = w * 4u;
    if (base >= p.n) { return; }
    var word = 0u;
    for (var k = 0u; k < 4u; k++) {
        let i = base + k;
        if (i < p.n && keep(i)) { word = word | (1u << (8u * k)); }
    }
    outWords[w] = word;
}
`;

/** Resident columns, shared by every client (they all use the one filter device). */
const residentColumns = new WeakMap<NumericArray, { buffer: GPUBuffer; rows: number }>();

/**
 * Forgets the resident copy of `data`, e.g. after it was edited in place. DataStore calls this for
 * every changed column, whether or not a filter currently uses it, so a later filter can't reuse a
 * stale copy.
 */
export function forgetResidentColumn(data: NumericArray) {
    residentColumns.get(data)?.buffer.destroy();
    residentColumns.delete(data);
}

let devicePromise: Promise<GPUDevice | null> | null = null;

/** A device of our own for now; phase 2 would share deck's so columns can be shared too. */
export function getFilterDevice(): Promise<GPUDevice | null> {
    devicePromise ??= (async () => {
        const gpu = typeof navigator !== "undefined" ? navigator.gpu : undefined;
        if (!gpu) return null;
        const adapter = await gpu.requestAdapter({ powerPreference: "high-performance" });
        if (!adapter) return null;
        return adapter.requestDevice({
            requiredLimits: {
                maxStorageBufferBindingSize: adapter.limits.maxStorageBufferBindingSize,
                maxBufferSize: adapter.limits.maxBufferSize,
            },
        });
    })()
        .catch(() => null)
        .then((device) => {
            if (!device) deviceUnavailable = true;
            // a lost device (driver reset, sleep) is not recovered: later requests use the workers
            device?.lost.then(() => {
                deviceUnavailable = true;
            });
            return device;
        });
    return devicePromise;
}

export class GpuRangeFilterClient {
    private pipelines = new Map<Kind, GPUComputePipeline>();
    private uniform: GPUBuffer;
    private output: GPUBuffer | null = null;
    private pointsBuf: GPUBuffer | null = null;
    private dummy: GPUBuffer;
    private inFlight: Job | null = null;
    private queued: Job | null = null;
    /** Columns uploaded by the current request, dropped again if it fails. */
    private uploaded: NumericArray[] = [];
    /** The current request's arrays to upload again rather than reuse. */
    private transient: ReadonlySet<NumericArray> = new Set();

    private constructor(readonly device: GPUDevice) {
        this.uniform = device.createBuffer({
            size: UNIFORM_BYTES,
            usage: Usage.UNIFORM | Usage.COPY_DST,
        });
        this.dummy = device.createBuffer({ size: 16, usage: Usage.STORAGE });
    }

    /** Resolves to `null` when WebGPU is unavailable. */
    static async create(): Promise<GpuRangeFilterClient | null> {
        const device = await getFilterDevice();
        return device ? new GpuRangeFilterClient(device) : null;
    }

    /**
     * Resolves to an include mask for rows `[0, size)`, or `null` if superseded first. Arrays in
     * `transient` are uploaded again rather than reused: their owner may rewrite them without telling
     * the store.
     */
    evaluate(
        spec: FilterSpec,
        size: number,
        transient: ReadonlySet<NumericArray> = new Set(),
    ): Promise<Uint8Array | null> {
        return new Promise((resolve, reject) => {
            const job: Job = { spec, size, transient, resolve, reject };
            if (this.inFlight) {
                this.queued?.resolve(null);
                this.queued = job;
            } else {
                this.run(job);
            }
        });
    }

    /** Drops the queued request, if any; an in-flight one cannot be recalled. */
    cancelQueued() {
        this.queued?.resolve(null);
        this.queued = null;
    }

    /** Forgets the resident copy of `data`; see {@link forgetResidentColumn}. */
    invalidate(data: NumericArray) {
        forgetResidentColumn(data);
    }

    destroy() {
        this.cancelQueued();
        this.uniform.destroy();
        this.output?.destroy();
        this.pointsBuf?.destroy();
        this.dummy.destroy();
    }

    private async run(job: Job) {
        this.inFlight = job;
        this.transient = job.transient;
        try {
            job.resolve(await this.evaluateNow(job.spec, job.size));
        } catch (e) {
            job.reject(e);
        }
        this.inFlight = null;
        const next = this.queued;
        this.queued = null;
        if (next) this.run(next);
    }

    private async evaluateNow(spec: FilterSpec, size: number): Promise<Uint8Array> {
        const wordBytes = Math.ceil(size / 4) * 4;
        if (isEmptySpec(spec)) return new Uint8Array(wordBytes);
        const staging = await this.checked(() => this.submitWithReadback(spec, size, wordBytes));
        await staging.mapAsync(MAP_MODE_READ);
        // copied out: the mask outlives the staging buffer, and commitFilter wants a word-aligned array
        const mask = new Uint8Array(wordBytes);
        mask.set(new Uint8Array(staging.getMappedRange()));
        staging.unmap();
        staging.destroy();
        return mask;
    }

    /** Submits the kernel and a copy of its mask into a new mappable buffer, which it returns. */
    private submitWithReadback(spec: FilterSpec, size: number, wordBytes: number): GPUBuffer {
        const out = this.encode(spec, size);
        const staging = this.device.createBuffer({ size: wordBytes, usage: Usage.MAP_READ | Usage.COPY_DST });
        const enc = this.device.createCommandEncoder();
        enc.copyBufferToBuffer(out, 0, staging, 0, wordBytes);
        this.device.queue.submit([enc.finish()]);
        return staging;
    }

    /**
     * Runs `submit` inside validation and out-of-memory error scopes. WebGPU reports an over-limit
     * binding or a failed allocation there, not as an exception: the dispatch is skipped and a
     * stale mask would read back. `submit` must not await, so no other work lands in the scopes.
     * Any error throws, which sends the filter to the worker.
     */
    private async checked(submit: () => GPUBuffer): Promise<GPUBuffer> {
        const device = this.device;
        this.uploaded = [];
        device.pushErrorScope("out-of-memory");
        device.pushErrorScope("validation");
        let result: GPUBuffer | undefined;
        let thrown: unknown;
        try {
            result = submit();
        } catch (e) {
            thrown = e;
        }
        const errors = await Promise.all([device.popErrorScope(), device.popErrorScope()]);
        const error = errors.find((e) => e !== null);
        if (thrown === undefined && !error && result) return result;
        result?.destroy();
        // anything created for this request may be invalid (e.g. a failed allocation) yet still pass
        // the reuse checks: drop it all so the next request creates it again
        for (const data of this.uploaded) this.invalidate(data);
        this.output?.destroy();
        this.output = null;
        this.pointsBuf?.destroy();
        this.pointsBuf = null;
        this.pipelines.clear();
        throw thrown ?? new GpuFilterUnsupported(`GPU filter failed: ${error?.message}`);
    }

    /** Uploads anything missing, writes the uniforms and submits the kernel; returns the mask buffer. */
    private encode(spec: FilterSpec, size: number): GPUBuffer {
        const device = this.device;
        const words = Math.ceil(size / 4);
        // an f32 column is the largest binding; past the device limits WebGPU does not throw, the
        // dispatch is skipped and the stale mask reads back, so refuse and let the worker filter
        const columnBytes = words * 16;
        if (columnBytes > device.limits.maxStorageBufferBindingSize || columnBytes > device.limits.maxBufferSize) {
            throw new GpuFilterUnsupported(`${size} rows exceed this device's storage buffer limits`);
        }
        const out = this.outputBuffer(words * 4);
        const u = new ArrayBuffer(UNIFORM_BYTES);
        const f = new Float32Array(u);
        const ui = new Uint32Array(u);
        ui[20] = size;
        const bindings: Array<[number, GPUBuffer]> = [];
        switch (spec.kind) {
            case "range":
                f[16] = f32AtLeast(spec.min);
                f[17] = f32AtMost(spec.max);
                bindings.push([2, this.column(spec.data, size)]);
                break;
            case "square":
                f[16] = f32AtLeast(spec.range1[0]);
                f[17] = f32AtMost(spec.range1[1]);
                f[18] = f32AtLeast(spec.range2[0]);
                f[19] = f32AtMost(spec.range2[1]);
                bindings.push([2, this.column(spec.data1, size)], [3, this.column(spec.data2, size)]);
                break;
            case "poly":
            case "screenPoly": {
                const pts = spec.points;
                let [minX, minY, maxX, maxY] = [
                    Number.POSITIVE_INFINITY,
                    Number.POSITIVE_INFINITY,
                    Number.NEGATIVE_INFINITY,
                    Number.NEGATIVE_INFINITY,
                ];
                const flat = new Float32Array(Math.max(pts.length, 1) * 2);
                pts.forEach(([x, y], k) => {
                    flat[2 * k] = x;
                    flat[2 * k + 1] = y;
                    minX = Math.min(minX, x);
                    minY = Math.min(minY, y);
                    maxX = Math.max(maxX, x);
                    maxY = Math.max(maxY, y);
                });
                // bbox is only a pre-test; widen it by rounding outwards
                f[16] = f32AtMost(minX);
                f[17] = f32AtMost(minY);
                f[18] = f32AtLeast(maxX);
                f[19] = f32AtLeast(maxY);
                ui[21] = pts.length;
                bindings.push(
                    [2, this.column(spec.data1, size)],
                    [3, this.column(spec.data2, size)],
                    [5, this.points(flat)],
                );
                if (spec.kind === "poly") {
                    const region = spec.region;
                    if (region?.data) {
                        f[22] = region.index;
                        ui[23] = 1;
                        bindings.push([6, this.column(region.data, size)]);
                    } else {
                        bindings.push([6, this.dummy]);
                    }
                } else {
                    f.set(Array.from(spec.matrix), 0);
                    bindings.push([4, this.column(spec.data3, size)]);
                }
                break;
            }
        }
        device.queue.writeBuffer(this.uniform, 0, u);
        const pipeline = this.pipeline(spec.kind);
        const bindGroup = device.createBindGroup({
            layout: pipeline.getBindGroupLayout(0),
            entries: [
                { binding: 0, resource: { buffer: this.uniform } },
                { binding: 1, resource: { buffer: out } },
                ...bindings.map(([binding, buffer]) => ({ binding, resource: { buffer } })),
            ],
        });
        const groups = Math.max(1, Math.ceil(words / WG));
        const x = Math.min(groups, 65535);
        const y = Math.ceil(groups / x);
        const enc = device.createCommandEncoder();
        const pass = enc.beginComputePass();
        pass.setPipeline(pipeline);
        pass.setBindGroup(0, bindGroup);
        pass.dispatchWorkgroups(x, y);
        pass.end();
        device.queue.submit([enc.finish()]);
        return out;
    }

    private pipeline(kind: Kind) {
        let pipeline = this.pipelines.get(kind);
        if (!pipeline) {
            const module = this.device.createShaderModule({
                code: PREAMBLE + KEEP[kind] + MAIN,
                label: `filter:${kind}`,
            });
            pipeline = this.device.createComputePipeline({ layout: "auto", compute: { module, entryPoint: "main" } });
            this.pipelines.set(kind, pipeline);
        }
        return pipeline;
    }

    private column(data: NumericArray, size: number): GPUBuffer {
        // an array a chart passed in isn't resized when rows are added; the CPU excludes the rows it
        // lacks, which the kernel can't tell from zeros
        if (data.length < size) {
            throw new GpuFilterUnsupported(`column has ${data.length} values for ${size} rows`);
        }
        const cached = residentColumns.get(data);
        const values = () =>
            data instanceof Float32Array
                ? data.subarray(0, size)
                : Float32Array.from({ length: size }, (_, i) => data[i]);
        // a column that grew in place (DataStore.updateSize) is uploaded again
        if (cached && cached.rows >= size) {
            if (this.transient.has(data)) {
                const v = values();
                this.device.queue.writeBuffer(cached.buffer, 0, v.buffer, v.byteOffset, v.byteLength);
                this.uploaded.push(data);
            }
            return cached.buffer;
        }
        cached?.buffer.destroy();
        const v = values();
        const buffer = this.device.createBuffer({
            size: Math.max(16, Math.ceil(size / 4) * 16),
            usage: Usage.STORAGE | Usage.COPY_DST,
        });
        this.device.queue.writeBuffer(buffer, 0, v.buffer, v.byteOffset, v.byteLength);
        residentColumns.set(data, { buffer, rows: size });
        this.uploaded.push(data);
        return buffer;
    }

    private outputBuffer(bytes: number) {
        if (!this.output || this.output.size < bytes) {
            this.output?.destroy();
            this.output = this.device.createBuffer({
                size: Math.max(4, bytes),
                usage: Usage.STORAGE | Usage.COPY_SRC,
            });
        }
        return this.output;
    }

    private points(flat: Float32Array) {
        if (!this.pointsBuf || this.pointsBuf.size < flat.byteLength) {
            this.pointsBuf?.destroy();
            this.pointsBuf = this.device.createBuffer({
                size: Math.max(16, flat.byteLength * 2),
                usage: Usage.STORAGE | Usage.COPY_DST,
            });
        }
        this.device.queue.writeBuffer(this.pointsBuf, 0, flat);
        return this.pointsBuf;
    }
}

/**
 * Whether the GPU result matches the CPU one up to f32 rounding of polygon arithmetic: every
 * value column must already be f32. (Region codes are small integers, exact in f32.)
 */
export function gpuCanEvaluate(spec: FilterSpec): boolean {
    switch (spec.kind) {
        case "range":
            return spec.data instanceof Float32Array;
        case "square":
        case "poly":
            return spec.data1 instanceof Float32Array && spec.data2 instanceof Float32Array;
        case "screenPoly":
            return [spec.data1, spec.data2, spec.data3].every((d) => d instanceof Float32Array);
    }
}

/** Specs whose CPU result is all-excluded and which the GPU can't reproduce from f32 bounds. */
function isEmptySpec(spec: FilterSpec) {
    switch (spec.kind) {
        case "range":
            return Number.isNaN(spec.min) || Number.isNaN(spec.max);
        case "square":
            return [...spec.range1, ...spec.range2].some(Number.isNaN);
        case "poly":
            return (
                spec.points.length === 0 ||
                (spec.region !== undefined && (!spec.region.data || spec.region.index === -1))
            );
        case "screenPoly":
            return spec.points.length === 0;
    }
}

const f32 = new Float32Array(1);
const i32 = new Int32Array(f32.buffer);

/** One f32 step towards +Infinity (`v` finite or -Infinity). */
function nextUp(v: number) {
    if (v === 0) return 1.401298464324817e-45;
    f32[0] = v;
    i32[0] += v > 0 ? 1 : -1;
    return f32[0];
}
function nextDown(v: number) {
    return -nextUp(-v);
}

/** The smallest f32 >= v, so `x >= result` matches `x >= v` for every f32 x. */
export function f32AtLeast(v: number) {
    const r = Math.fround(v);
    return r < v ? nextUp(r) : r;
}

/** The largest f32 <= v, so `x <= result` matches `x <= v` for every f32 x. */
export function f32AtMost(v: number) {
    const r = Math.fround(v);
    return r > v ? nextDown(r) : r;
}
