import { Buffer, type Device } from "@luma.gl/core";
import { WebGPUBuffer } from "@luma.gl/webgpu";
import type { Positions } from "intraspatial/gpu/spatial/positions";

/**
 * The coordinate columns a chart draws its points at, for every row in order. Layers drawing
 * every row share one GPU copy of them (see `sharedPositionsBuffer`) rather than each building
 * its own from an accessor.
 */
export type PositionColumns = {
    x: ArrayLike<number>;
    y: ArrayLike<number>;
    /** Null in 2D: z is 0. */
    z: ArrayLike<number> | null;
    /** Rows, `DataStore.size`; the columns may be longer. */
    n: number;
    /** Changes whenever the columns' values do, as they are edited in place (column offsets). */
    version: string;
};

/**
 * x, y, z, then three zeros, per row: deck's layout for a double-precision position on WebGPU,
 * where the low half cannot be a constant and is read from the same buffer. Density layers read
 * x and y from it with a stride of 6.
 */
const FLOATS_PER_ROW = 6;
const BYTES_PER_ROW = FLOATS_PER_ROW * Float32Array.BYTES_PER_ELEMENT;
/**
 * The attribute's `value`, read by deck only for its type: a `Float32Array` tells it, on WebGPU,
 * that the low half is in the buffer (WebGPU has no constant attributes, and luma reports an error
 * for one). deck also finds the layer's bounds from it, which come out null; only the collision
 * and mask extensions read those.
 */
const NO_VALUE = new Float32Array(0);

type Entry = {
    y: ArrayLike<number>;
    z: ArrayLike<number> | null;
    n: number;
    version: string;
    buffer: Buffer;
    /** What `instancePositions` is given, one object per buffer: deck re-binds on a new identity. */
    attribute: { buffer: Buffer; value: Float32Array; size: 3; stride: number; offset: 0 };
};

/** Per device (each deck canvas has its own), then per x column; a few entries share an x at most. */
const cache = new WeakMap<Device, WeakMap<object, Entry[]>>();

/** The buffer's contents: `FLOATS_PER_ROW` per row. Exported for tests. */
export function interleave({ x, y, z, n }: PositionColumns) {
    const out = new Float32Array(n * FLOATS_PER_ROW);
    for (let i = 0; i < n; i++) {
        const o = i * FLOATS_PER_ROW;
        out[o] = x[i];
        out[o + 1] = y[i];
        out[o + 2] = z ? z[i] : 0;
    }
    return out;
}

function entryFor(device: Device, columns: PositionColumns): Entry {
    let byX = cache.get(device);
    if (!byX) {
        byX = new WeakMap();
        cache.set(device, byX);
    }
    let entries = byX.get(columns.x);
    if (!entries) {
        entries = [];
        byX.set(columns.x, entries);
    }
    const entry = entries.find((e) => e.y === columns.y && e.z === columns.z);
    if (entry && entry.n === columns.n) {
        if (entry.version !== columns.version) {
            // edited in place: rewrite the same buffer, so every layer holding it sees the new values
            entry.buffer.write(interleave(columns));
            entry.version = columns.version;
        }
        return entry;
    }
    // new columns, or rows added: a new buffer. The old one is left to garbage collection rather
    // than destroyed, as a layer that has not updated yet may still draw from it.
    const usage =
        device.type === "webgpu" ? Buffer.VERTEX | Buffer.STORAGE | Buffer.COPY_DST : Buffer.VERTEX | Buffer.COPY_DST;
    const buffer = device.createBuffer({ id: "mdv-shared-positions", usage, data: interleave(columns) });
    const created: Entry = {
        y: columns.y,
        z: columns.z,
        n: columns.n,
        version: columns.version,
        buffer,
        attribute: { buffer, value: NO_VALUE, size: 3, stride: BYTES_PER_ROW, offset: 0 },
    };
    if (entry) entries.splice(entries.indexOf(entry), 1, created);
    else entries.push(created);
    return created;
}

/** The external `instancePositions` attribute for a points layer drawing every row in order. */
export function sharedPositionsAttribute(device: Device, columns: PositionColumns) {
    return entryFor(device, columns).attribute;
}

/**
 * The same buffer as a DensityLayer's `positions`, or null off WebGPU. The positions registry
 * keys on the buffer, so every density layer over these columns shares it, and its bounds.
 */
export function sharedPositionsAxes(device: Device, columns: PositionColumns): Positions | null {
    const { buffer } = entryFor(device, columns);
    if (!(buffer instanceof WebGPUBuffer)) return null;
    const handle = buffer.handle;
    return {
        x: { buffer: handle, offset: 0, stride: FLOATS_PER_ROW },
        y: { buffer: handle, offset: 1, stride: FLOATS_PER_ROW },
        n: columns.n,
    };
}

/** Row lists that are every row in order, `[0, n)`: the rows `PositionColumns` describes. */
const everyRow = new WeakSet<object>();

/** Marks `rows` as every row in order, so layers drawing them may use the shared positions. */
export function markEveryRow<T extends object>(rows: T): T {
    everyRow.add(rows);
    return rows;
}

/** Whether `rows` was marked as every row in order. A subset (highlights, a grid cell) is not. */
export function isEveryRow(rows: unknown): boolean {
    return typeof rows === "object" && rows !== null && everyRow.has(rows);
}
