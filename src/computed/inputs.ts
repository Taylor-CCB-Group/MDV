import { when } from "mobx";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, withPhysicalUnit } from "@/spatial_stats/analysisFrame";
import type { DomainSource } from "@/spatial_stats/domainSource";
import { type DomainSourceEnv, resolveDomainSourceRef } from "@/spatial_stats/domainSourceRef";
import type { ComputedNodeSpec, DerivedDataSource, InputRef } from "./computedSpec";
import { digest, stableJSON } from "./digest";
import type { ImageInput } from "./raster/spatialDataRaster";

/** An input read for a run, with the key that stands for its content. */
export type ResolvedInput =
    | { kind: "column"; key: string; column: LoadedDataColumn<DataType> }
    | { kind: "domain"; key: string; source: DomainSource }
    | { kind: "frame"; key: string; frame: AnalysisFrame }
    /** Stored columns as plain values: a `columns` input. */
    | { kind: "columns"; key: string; size: number; columns: ColumnValues[] }
    /**
     * A row selection: every row, or those passing a datasource's filter, by index (a stored
     * datasource) or by key value (a derived one, whose rows are its writers' joined result).
     */
    | { kind: "rows"; key: string; all: true }
    | { kind: "rows"; key: string; all: false; indices?: Uint32Array; keys?: ReadonlySet<string> }
    /** A SpatialData image or labels element: its channels as tiled pyramids, and where they sit. */
    | ({ kind: "image"; key: string } & ImageInput)
    /** Another node's result; `port`, when the edge names one, is the output column it wants. */
    | { kind: "node"; key: string; node: string; port?: string; value: unknown };
export type ResolvedInputs = Record<string, ResolvedInput>;

/** A column's values: numbers, or text as strings. */
export type ColumnValues = { field: string; values: ArrayLike<number> | readonly string[] };

/**
 * An input bound to the current app state. Binding is synchronous and reads observable state (a
 * column's version, a selection's geometry), so a MobX reaction that binds re-runs when an input
 * changes; loading is the async part.
 */
export type BoundInput = { load(signal: AbortSignal): Promise<ResolvedInput> };

/** Where inputs are read from. The app's is `appInputEnv`; tests pass their own. */
export type InputEnv = {
    dataStore(name: string): DataStore;
    domainEnv(dataStore: DataStore): DomainSourceEnv;
    loadColumn(dataStore: DataStore, field: string): Promise<LoadedDataColumn<DataType>>;
    resolveFrame(dataStore: DataStore, region?: string): Promise<AnalysisFrame>;
    /**
     * A SpatialData image or labels element, by region key and element. Synchronous for its key
     * (the store's path, the coordinate system and the element: source stores are never written,
     * ADR-0023); `load` opens it. Which channels and level are read are the node's params.
     * `datasource`, for a sample's image, is the partition's: its region entry is the one read.
     */
    image?(source: ImageSource, datasource?: string): { key: string; load(signal: AbortSignal): Promise<ImageInput> };
    /**
     * A derived datasource of the graph, by name. A `rows` input on one selects by its key; a
     * `column` or `columns` input naming one is refused, since node-made columns are read
     * through edges. Only a graph runtime has one.
     */
    derived?(name: string): DerivedDataSource | undefined;
    /**
     * The evaluation of another node, for `node` inputs. Only a graph runtime has one: a node a
     * chart evaluates on its own has no edges.
     */
    node?(id: string): UpstreamNode | undefined;
    /**
     * The sample a partitioned node's run is for (a region key of its partition's datasource).
     * Set by the graph runtime on each sample's run; absent for a node that runs once.
     */
    sample?: string;
};

export type ImageRef = Extract<InputRef, { kind: "image" }>;
/** An image element of one region's store: an image ref with its region resolved. */
export type ImageSource = { region: string; element: string };

/**
 * The element `ref` names in `sample`'s store: its own region if it names one, else the sample's.
 * What a partitioned node reads for that sample, and what a picker describing it should load.
 */
export function imageSource(ref: Pick<ImageRef, "region" | "element">, sample?: string): ImageSource | undefined {
    const region = ref.region ?? sample;
    return region === undefined ? undefined : { region, element: ref.element };
}

/** What a `node` input reads of the node it names: observable, so binding re-runs when it settles. */
export type UpstreamNode = {
    /** `running` from the moment an input changes until the new key's result (or error) is in. */
    readonly status: "idle" | "running" | "done" | "error";
    readonly result: unknown;
    readonly key: { key: string } | undefined;
    readonly error: string | undefined;
};

/** Resolves once `fn` holds; rejects with the signal's reason if aborted first. */
function until(fn: () => boolean, signal: AbortSignal): Promise<void> {
    signal.throwIfAborted();
    const p = when(fn);
    const onAbort = () => p.cancel();
    signal.addEventListener("abort", onAbort, { once: true });
    return p.then(
        () => signal.removeEventListener("abort", onAbort),
        () => {
            throw signal.reason;
        },
    );
}

/** The key of a frame: its matrix and unit. Where it came from is display, not content. */
export function frameKey(frame: AnalysisFrame) {
    return `frame:${stableJSON({ m: frame.toAnalysis, unit: frame.unit })}`;
}

const decoder = new TextDecoder();

/** A loaded column's values: its data, or for text its strings, one per row. */
export function columnValues(c: LoadedDataColumn<DataType>): ArrayLike<number> | readonly string[] {
    const { values, data } = c;
    if (c.datatype === "unique") {
        // fixed-width UTF-8, NUL-padded: `stringLength` bytes a row
        const width = Number(c.stringLength);
        const n = width > 0 ? Math.floor(data.length / width) : 0;
        const bytes = new Uint8Array(data.buffer, data.byteOffset, data.byteLength);
        const out: string[] = new Array(n);
        for (let i = 0; i < n; i++) {
            out[i] = decoder.decode(bytes.subarray(i * width, (i + 1) * width)).replaceAll("\0", "");
        }
        return out;
    }
    if (!values || c.datatype === "multitext") return data;
    const out: string[] = new Array(data.length);
    for (let i = 0; i < data.length; i++) out[i] = String(values[data[i]] ?? "");
    return out;
}

/**
 * A row selection. `"filtered"` follows the datasource's filter, so a node reading it must say
 * so (`live.filters: "follow"`); capturing a selection as a snapshot is not supported yet.
 */
function bindRows(ref: Extract<InputRef, { kind: "rows" }>, env: InputEnv, spec?: ComputedNodeSpec): BoundInput {
    if (ref.rows === "all") {
        const key = `rows:${stableJSON([ref.datasource, "all"])}`;
        return { load: async () => ({ kind: "rows", key, all: true }) };
    }
    if (ref.rows !== "filtered") throw new Error("Computed inputs: gate rows are not supported yet");
    if (spec?.live?.filters !== "follow") {
        throw new Error(`Node "${spec?.id}" reads filtered rows: it must follow filters ("live.filters": "follow")`);
    }
    const derived = env.derived?.(ref.datasource);
    let store: DataStore | undefined;
    try {
        store = env.dataStore(ref.datasource);
    } catch {
        store = undefined; // a derived datasource not registered yet: no filter on it
    }
    if (!store)
        return { load: async () => ({ kind: "rows", key: `rows:${stableJSON([ref.datasource, "all"])}`, all: true }) };
    void store.filterGeneration; // read while binding: a filter change re-binds
    const pass: number[] = [];
    for (let i = 0; i < store.size; i++) if (store.filterArray[i] === 0) pass.push(i);
    if (pass.length === store.size) {
        return { load: async () => ({ kind: "rows", key: `rows:${stableJSON([ref.datasource, "all"])}`, all: true }) };
    }
    if (derived) {
        // by key, since the store's rows are an earlier join than the one the node may read
        const column = store.columnIndex[derived.key];
        if (!column) throw new Error(`Derived datasource "${ref.datasource}" has no key column "${derived.key}"`);
        const keys = pass.map((i) => String(column.getValue(i)));
        const key = `rows:${digest(stableJSON([ref.datasource, keys]))}`;
        return { load: async () => ({ kind: "rows", key, all: false, keys: new Set(keys) }) };
    }
    const key = `rows:${stableJSON([ref.datasource, "filtered", store.filterGeneration, store.size])}`;
    return { load: async () => ({ kind: "rows", key, all: false, indices: Uint32Array.from(pass) }) };
}

/**
 * One sample's rows of a datasource, by the value of its region field: cached per loaded column,
 * at its version (an edit to region values writes the same array).
 */
const sampleRowsCache = new WeakMap<object, { version: number; bySample: Map<string, Uint32Array> }>();

async function sampleRows(env: InputEnv, ds: DataStore, sample: string): Promise<Uint32Array> {
    const field = ds.regions?.region_field;
    if (!field) throw new Error(`Datasource "${ds.name}" has no region field to run per sample over`);
    const column = await env.loadColumn(ds, field);
    const version = ds.columnVersion(field);
    const cached = sampleRowsCache.get(column.data);
    let bySample = cached?.version === version ? cached.bySample : undefined;
    if (!bySample) {
        // every sample's rows in one pass over the codes: the next sample's pull is free
        const values = column.values ?? [];
        const counts = new Uint32Array(values.length);
        for (let i = 0; i < column.data.length; i++) counts[column.data[i]]++;
        const lists = Array.from(counts, (n) => new Uint32Array(n));
        const fill = new Uint32Array(values.length);
        for (let i = 0; i < column.data.length; i++) {
            const code = column.data[i];
            lists[code][fill[code]++] = i;
        }
        bySample = new Map(values.map((v, code) => [String(v), lists[code]]));
        sampleRowsCache.set(column.data, { version, bySample });
    }
    const rows = bySample.get(sample);
    if (!rows) throw new Error(`Datasource "${ds.name}" has no sample "${sample}"`);
    return rows;
}

/** A column with only `rows`, in their order. */
export function takeRows(c: LoadedDataColumn<DataType>, rows: Uint32Array): LoadedDataColumn<DataType> {
    if (c.datatype === "multitext") throw new Error(`Column "${c.field}": multitext is not read per sample yet`);
    const width = c.datatype === "unique" ? Number(c.stringLength) : 1;
    // the same kind of array, then overwritten
    const data = c.data.slice(0, rows.length * width);
    if (width === 1) for (let i = 0; i < rows.length; i++) data[i] = c.data[rows[i]];
    else
        for (let i = 0; i < rows.length; i++)
            data.set(c.data.subarray(rows[i] * width, (rows[i] + 1) * width), i * width);
    return { ...c, data };
}

/** The sample this input resolves for: a partitioned run's, on the partition's datasource only. */
function sampleOf(datasource: string, env: InputEnv, spec?: ComputedNodeSpec): string | undefined {
    return spec?.partition?.datasource === datasource ? env.sample : undefined;
}

export function bindInput(ref: InputRef, env: InputEnv, spec?: ComputedNodeSpec): BoundInput {
    switch (ref.kind) {
        case "column":
        case "columns": {
            const fields = ref.kind === "column" ? [ref.field] : ref.fields;
            const names = fields.map((f) => {
                if (typeof f !== "string") throw new Error("Computed inputs: column queries are not supported yet");
                return f;
            });
            if (env.derived?.(ref.datasource)) {
                throw new Error(
                    `Computed inputs: "${ref.datasource}" is made by computed nodes; read its columns through a node edge, not by name (a node saved by an earlier MDV may need to be made again)`,
                );
            }
            const ds = env.dataStore(ref.datasource);
            const versions = names.map((f) => ds.columnVersion(f));
            // a sample's rows: which rows those are follows the region field's version
            const sample = sampleOf(ref.datasource, env, spec);
            const regionField = ds.regions?.region_field;
            const rowsOf = sample !== undefined && regionField ? [sample, ds.columnVersion(regionField)] : [];
            const keyOf = (i: number) => `column:${stableJSON([ds.name, names[i], versions[i], ...rowsOf])}`;
            const rows = () => (sample === undefined ? undefined : sampleRows(env, ds, sample));
            const load = async (f: string, only: Uint32Array | undefined) => {
                const column = await env.loadColumn(ds, f);
                return only ? takeRows(column, only) : column;
            };
            if (ref.kind === "column") {
                return {
                    load: async () => ({ kind: "column", key: keyOf(0), column: await load(names[0], await rows()) }),
                };
            }
            return {
                load: async () => {
                    const only = await rows();
                    const loaded = await Promise.all(names.map((f) => load(f, only)));
                    return {
                        kind: "columns",
                        key: `columns:${stableJSON(names.map((_, i) => keyOf(i)))}`,
                        size: only?.length ?? ds.size,
                        columns: loaded.map((c, i) => ({ field: names[i], values: columnValues(c) })),
                    };
                },
            };
        }
        case "rows":
            if (sampleOf(ref.datasource, env, spec) !== undefined) {
                throw new Error("Computed inputs: rows of a stored datasource are not read per sample yet");
            }
            return bindRows(ref, env, spec);
        case "domain": {
            const source = resolveDomainSourceRef(ref.ref, env.domainEnv(env.dataStore(ref.datasource)));
            return { load: async () => ({ kind: "domain", key: `domain:${source.key}`, source }) };
        }
        case "frame": {
            const ds = env.dataStore(ref.datasource);
            return {
                load: async () => {
                    const resolved = await env.resolveFrame(ds, ref.region ?? sampleOf(ref.datasource, env, spec));
                    const um = ref.micrometresPerUnit;
                    const frame =
                        um && resolved.unit !== "µm" ? withPhysicalUnit(resolved, um, "chart setting") : resolved;
                    return { kind: "frame", key: frameKey(frame), frame };
                },
            };
        }
        case "raster":
            // one channel per input, as zonal statistics read before image inputs
            throw new Error(
                "Computed inputs: single-channel raster inputs are no longer read; this node was made by an earlier MDV: remove it and add it again",
            );
        case "image": {
            if (!env.image) throw new Error("Computed inputs: images are not available here");
            // no region: the sample's, from the partition's datasource
            const sample = ref.region === undefined ? spec?.partition && env.sample : undefined;
            const at = imageSource(ref, sample);
            if (!at) {
                throw new Error(
                    `Computed inputs: the image "${ref.element}" names no region, so it is read per sample, and this node does not run per sample`,
                );
            }
            const source = env.image(at, sample === undefined ? undefined : spec?.partition?.datasource);
            return {
                load: async (signal) => ({ kind: "image", key: source.key, ...(await source.load(signal)) }),
            };
        }
        case "node": {
            const upstream = env.node?.(ref.node);
            if (!upstream) throw new Error(`Computed inputs: node "${ref.node}" is not in this graph`);
            // read while binding, so a downstream reaction re-runs when the upstream node settles
            const settled = () => upstream.status === "done" || upstream.status === "error";
            settled();
            void upstream.key;
            return {
                load: async (signal) => {
                    await until(settled, signal);
                    if (upstream.status === "error") {
                        throw new Error(`Node "${ref.node}" failed: ${upstream.error}`);
                    }
                    const k = upstream.key?.key;
                    if (k === undefined) throw new Error(`Node "${ref.node}" has no result`);
                    return {
                        kind: "node",
                        key: ref.port ? `${k}#${ref.port}` : k,
                        node: ref.node,
                        port: ref.port,
                        value: upstream.result,
                    };
                },
            };
        }
        default:
            throw new Error(`Computed inputs: "${ref.kind}" inputs are not supported yet`);
    }
}

/** Every non-node input of `spec`, bound. */
export function bindInputs(spec: ComputedNodeSpec, env: InputEnv): [string, BoundInput][] {
    return Object.entries(spec.inputs).map(([port, ref]) => [port, bindInput(ref, env, spec)]);
}

function wrongInput(inputs: ResolvedInputs, port: string, kind: ResolvedInput["kind"]) {
    const i = inputs[port];
    return new Error(i ? `Input "${port}" is a ${i.kind}, not a ${kind}` : `Missing input "${port}"`);
}

export function columnInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "column") throw wrongInput(inputs, port, "column");
    return i.column;
}

export function domainInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "domain") throw wrongInput(inputs, port, "domain");
    return i.source;
}

export function nodeInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "node") throw wrongInput(inputs, port, "node");
    return i;
}

export function frameInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "frame") throw wrongInput(inputs, port, "frame");
    return i.frame;
}

export function imageInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "image") throw wrongInput(inputs, port, "image");
    return i;
}

export function columnsInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "columns") throw wrongInput(inputs, port, "columns");
    return i;
}

export function rowsInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "rows") throw wrongInput(inputs, port, "rows");
    return i;
}
