import { runInWorker } from "@/computed/runInWorker";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, regionsScaleFrame } from "./analysisFrame";
import type { CodeArray, CrossPcfRequest, CrossPcfResponse, NumericArray } from "./crossPcfCompute";
import type { DomainSource } from "./domainSource";
import { readRegionStore } from "./regionSpatialData";
import { spatialDataRegionFrame } from "./spatialDataFrame";

/**
 * The analysis frame for rows of `region` (a key of `regions.all_regions`): the SpatialData
 * transform of the region's image when the project was converted from SpatialData, else the
 * `regions.scale` stopgap. With no region, a datastore with a single SpatialData region uses that one
 * (converted projects also carry image-only regions such as a lossy OME-TIFF, which don't count).
 */
export async function resolveAnalysisFrame(dataStore: DataStore, region?: string): Promise<AnalysisFrame> {
    const fallback = regionsScaleFrame(dataStore.regions);
    const { entry, sdata, error } = await readRegionStore(dataStore, region);
    if (error) return { ...fallback, provenance: `${fallback.provenance} (${error})` };
    if (!entry || !sdata) return fallback;
    const frame = spatialDataRegionFrame(sdata, entry);
    if ("error" in frame) return { ...fallback, provenance: `${fallback.provenance} (${frame.error})` };
    return frame;
}

export type CrossPcfOptions = {
    /** Categorical column whose categories are the cell types. Default: `regions.default_color` if
     *  categorical, else the first text column with 2–256 categories. */
    typeColumn?: string;
    /** Default: `resolveAnalysisFrame(dataStore, source.region)`. Domain and cells both use it. */
    frame?: AnalysisFrame;
    /** In the frame's unit. */
    rMax?: number;
    nBins?: number;
    /** Clip each anchor's annulus to the domain — exact near the boundary. Default true. */
    edgeCorrected?: boolean;
    /** Abort terminates the worker; the promise rejects with the signal's reason. */
    signal?: AbortSignal;
};

export type CrossPcfResult = CrossPcfResponse & {
    source: string;
    typeColumn: string;
    /** Category labels, index-aligned to the matrix axes. */
    labels: string[];
    frame: AnalysisFrame;
};

/** What a cross-PCF run reads, already loaded: `computeCrossPCF` loads them, as does a computed node. */
export type CrossPcfInputs = {
    x: { name: string; data?: unknown };
    y: { name: string; data?: unknown };
    type: { field: string; name: string; data?: unknown; values?: string[] };
    /** Restrict cells to rows whose `column` holds `value` (the source's region). */
    region?: { column: { name: string; data?: unknown; values?: string[] }; value: string };
    source: DomainSource;
    frame: AnalysisFrame;
};

export type CrossPcfParams = { rMax: number; nBins: number; edgeCorrected: boolean };

/** Run cross-PCF in the compute worker. Abort terminates it; the promise rejects with the signal's reason. */
export async function runCrossPcf(
    inputs: CrossPcfInputs,
    params: CrossPcfParams,
    signal?: AbortSignal,
): Promise<CrossPcfResult> {
    const { x, y, type, region, source, frame } = inputs;
    const labels = type.values;
    if (!labels) throw new Error(`${type.name} is not a categorical column`);
    const request: CrossPcfRequest = {
        x: numericData(x),
        y: numericData(y),
        type: { codes: codeData(type), nTypes: labels.length },
        frame,
        domain: await source.toDomain(frame),
        rMax: params.rMax,
        nBins: params.nBins,
        edgeCorrected: params.edgeCorrected,
    };
    if (region) {
        const code = region.column.values?.indexOf(region.value) ?? -1;
        if (code < 0) throw new Error(`Region ${region.value} not found in ${region.column.name}`);
        request.region = { codes: codeData(region.column), code };
    }
    const result = await runInWorker("crossPcf", request, signal);
    return { ...result, source: source.label, typeColumn: type.field, labels, frame };
}

/**
 * Cross-PCF matrix of the cells inside a domain, with the domain as the observation window
 * (intraspatial `crossPCFMatrixBinned`), computed in a worker. For one-off runs (the debug
 * triggers); a chart runs it as a computed node (`src/computed/ops/crossPcf.ts`), which keys and
 * caches it.
 */
export async function computeCrossPCF(
    dataStore: DataStore,
    source: DomainSource,
    opts: CrossPcfOptions = {},
): Promise<CrossPcfResult> {
    const regions = dataStore.regions;
    const typeColumn = opts.typeColumn ?? defaultTypeColumn(dataStore);
    if (!typeColumn) throw new Error("No categorical cell-type column found: pass typeColumn");
    const regionField = source.region !== undefined ? regions?.region_field : undefined;
    const frame = opts.frame ?? (await resolveAnalysisFrame(dataStore, source.region));

    const [x, y, type, regionCol] = await Promise.all([
        loadColumn(dataStore.name, source.columns[0]),
        loadColumn(dataStore.name, source.columns[1]),
        loadColumn(dataStore.name, typeColumn),
        regionField ? loadColumn(dataStore.name, regionField) : undefined,
    ]);
    const region = regionCol && source.region !== undefined ? { column: regionCol, value: source.region } : undefined;
    return runCrossPcf(
        { x, y, type, region, source, frame },
        { rMax: opts.rMax ?? 100, nBins: opts.nBins ?? 20, edgeCorrected: opts.edgeCorrected ?? true },
        opts.signal,
    );
}

/** The array DataStore built for a numeric column, whatever its datatype maps to. */
export function numericData(col: { name: string; data?: unknown }): NumericArray {
    const { data } = col;
    if (data instanceof Float32Array || data instanceof Int32Array) return data;
    throw new Error(`${col.name} is not a numeric column`);
}

export function codeData(col: { name: string; data?: unknown }): CodeArray {
    const { data } = col;
    if (data instanceof Uint8Array || data instanceof Uint16Array) return data;
    throw new Error(`${col.name} is not a categorical column`);
}

/** `regions.default_color` if categorical, else the first text column with 2–256 categories. */
export function defaultTypeColumn(dataStore: DataStore): string | undefined {
    const isCategorical = (c: { datatype: string; values?: unknown[] } | undefined) =>
        !!c &&
        (c.datatype === "text" || c.datatype === "text16") &&
        (c.values?.length ?? 0) >= 2 &&
        (c.values?.length ?? 0) <= 256;
    const preferred = dataStore.regions?.default_color;
    if (preferred && isCategorical(dataStore.columnIndex[preferred])) return preferred;
    return dataStore.columns.find((c) => isCategorical(c) && c.field !== dataStore.regions?.region_field)?.field;
}

/** Debug output: the r-averaged g for every non-empty pair. */
export function logCrossPCF(res: CrossPcfResult) {
    const { nTypes: K, nBins: B, g, counts, labels } = res;
    const present = [...Array(K).keys()].filter((t) => counts[t] > 0);
    const meanG: Record<string, Record<string, string>> = {};
    for (const a of present) {
        const row: Record<string, string> = {};
        for (const b of present) {
            let s = 0;
            for (let k = 0; k < B; k++) s += g[a * K * B + b * B + k];
            row[labels[b]] = (s / B).toFixed(2);
        }
        meanG[`${labels[a]} (n=${counts[a]})`] = row;
    }
    const inside = res.candidates - (res.outside ?? 0);
    console.log(
        `[cross-PCF] ${res.source}: ${inside} cells inside (of ${res.candidates} in bbox), ` +
            `${present.length}/${K} ${res.typeColumn} types, r ∈ [0, ${res.r[B - 1] + res.r[0]}) ${res.frame.unit}, ` +
            `${B} bins, ${res.ms.toFixed(0)} ms; frame: ${res.frame.provenance}`,
    );
    console.log("[cross-PCF] mean g over r (row = anchor type, column = neighbour type)");
    console.table(meanG);
    return meanG;
}
