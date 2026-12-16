import type { NumericArrayType, NumericColumnData } from "@/lib/columnTypeHelpers";
import { defaultWorkerPoolSize, WorkerPool } from "@/lib/workerPool";

export type HistogramWorkerInput = {
    data: SharedArrayBuffer;
    min: number;
    max: number;
    bins: number;
    arrayType: NumericArrayType;
    byteOffset: number;
    length: number;
};

export function createHistogram(
    originalData: NumericColumnData,
    min: number,
    max: number,
    bins: number,
    indices?: ArrayLike<number>,
) {
    if (bins <= 0 || max <= min) return new Array(bins).fill(0);
    const histogram = new Array(bins).fill(0);
    const binWidth = (max - min) / bins;
    const addValue = (value: number) => {
        if (Number.isNaN(value)) return;
        const bin = value === max ? bins - 1 : Math.floor((value - min) / binWidth);
        if (bin >= 0 && bin < bins) {
            histogram[bin]++;
        }
    };

    if (indices) {
        for (let i = 0; i < indices.length; i++) {
            addValue(originalData[indices[i]]);
        }
        return histogram;
    }

    for (let i = 0; i < originalData.length; i++) {
        addValue(originalData[i]);
    }
    return histogram;
}

/**
 * Bins a whole column, read from its shared buffer. Unlike {@link createHistogram}, a column whose
 * `min` and `max` are equal puts the rows at `max` in the last bin rather than returning zeros.
 */
export function computeColumnHistogram({ arrayType, data, min, max, bins, byteOffset, length }: HistogramWorkerInput) {
    const values =
        arrayType === "int32"
            ? new Int32Array(data, byteOffset, length)
            : arrayType === "uint32"
              ? new Uint32Array(data, byteOffset, length)
              : new Float32Array(data, byteOffset, length);
    const histogram: number[] = new Array(bins).fill(0);
    const binWidth = (max - min) / bins;
    for (let i = 0; i < values.length; i++) {
        const value = values[i];
        const bin = value === max ? bins - 1 : Math.floor((value - min) / binWidth);
        if (bin >= 0 && bin < bins) {
            histogram[bin]++;
        }
    }
    return histogram;
}

let columnHistogramPool: WorkerPool<HistogramWorkerInput, number[]> | undefined;

/**
 * Bin a whole column on workers shared by every caller (see {@link WorkerPool}), or on the main
 * thread if they fail. The column's shared buffer is read by the worker, not copied. Rejects with
 * an `AbortError` once `signal` is aborted.
 */
export function queryHistogramWorker(input: HistogramWorkerInput, signal?: AbortSignal) {
    columnHistogramPool ??= new WorkerPool({
        name: "Histogram",
        createWorker: () =>
            new Worker(new URL("../../datastore/rawHistogramWorker.ts", import.meta.url), { type: "module" }),
        size: defaultWorkerPoolSize(),
        fallback: computeColumnHistogram,
    });
    return columnHistogramPool.query(input, { signal });
}
