import { when } from "mobx";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, withPhysicalUnit } from "@/spatial_stats/analysisFrame";
import type { DomainSource } from "@/spatial_stats/domainSource";
import { type DomainSourceEnv, resolveDomainSourceRef } from "@/spatial_stats/domainSourceRef";
import type { ComputedNodeSpec, DerivedDataSource, InputRef } from "./computedSpec";
import { baseNode, joinDerivedTable } from "./derivedTable";
import { digest, stableJSON } from "./digest";
import type { RasterInput } from "./raster/spatialDataRaster";

/** An input read for a run, with the key that stands for its content. */
export type ResolvedInput =
    | { kind: "column"; key: string; column: LoadedDataColumn<DataType> }
    | { kind: "domain"; key: string; source: DomainSource }
    | { kind: "frame"; key: string; frame: AnalysisFrame }
    /**
     * Columns as plain values: a `columns` input, or a `column` input on a derived datasource.
     * `rowKeys`, for a derived datasource, is its key column, so rows can be matched by key.
     */
    | { kind: "columns"; key: string; size: number; columns: ColumnValues[]; rowKeys?: readonly string[] }
    /**
     * A row selection: every row, or those passing a datasource's filter, by index (a stored
     * datasource) or by key value (a derived one, whose rows are its writers' joined result).
     */
    | { kind: "rows"; key: string; all: true }
    | { kind: "rows"; key: string; all: false; indices?: Uint32Array; keys?: ReadonlySet<string> }
    /** One channel of a SpatialData image or labels element, as a tiled pyramid. */
    | ({ kind: "raster"; key: string } & RasterInput)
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
     * A SpatialData raster, by region key and element. Synchronous for its key (the store's path,
     * the element, channel and level: source stores are never written, ADR-0023); `load` opens it.
     */
    raster?(ref: RasterRef): { key: string; load(signal: AbortSignal): Promise<RasterInput> };
    /**
     * A derived datasource of the graph, for `column`, `columns` and `rows` inputs that name one:
     * its columns are read from the nodes that write it (joined on its key), not from its store,
     * which is written only after they settle. Only a graph runtime has one.
     */
    derived?(name: string): DerivedSource | undefined;
    /**
     * The evaluation of another node, for `node` inputs. Only a graph runtime has one: a node a
     * chart evaluates on its own has no edges.
     */
    node?(id: string): UpstreamNode | undefined;
};

export type RasterRef = Extract<InputRef, { kind: "raster" }>;

/** A derived datasource and the evaluations of the nodes that write it (those being followed). */
export type DerivedSource = { ds: DerivedDataSource; writer(id: string): UpstreamNode | undefined };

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
 * The runs of the writers `fields` need: the base node, which makes the rows, and the nodes that
 * make those columns (upstream of the reader, as the graph's checks require). Read while binding,
 * so a reaction that binds re-runs when they settle. Other writers are left out: one stopped
 * mid-run, or failed, must not hold up or fail a reader that does not use its columns.
 */
function writerRuns(derived: DerivedSource, fields: readonly string[]): [string, UpstreamNode][] {
    const wanted = new Set(fields);
    const needed = new Set([baseNode(derived.ds)]);
    for (const c of derived.ds.columns) if (wanted.has(c.field)) needed.add(c.node);
    const runs: [string, UpstreamNode][] = [];
    for (const id of derived.ds.nodes) {
        if (!needed.has(id)) continue;
        const run = derived.writer(id);
        if (!run) continue;
        void run.status;
        void run.key;
        runs.push([id, run]);
    }
    return runs;
}

/** Wait for `runs` to settle and join their results; the key is theirs. */
async function joinedWriters(
    name: string,
    derived: DerivedSource,
    runs: [string, UpstreamNode][],
    signal: AbortSignal,
) {
    const settled = () => runs.every(([, r]) => r.status === "done" || r.status === "error");
    await until(settled, signal);
    const results = new Map<string, unknown>();
    const keys: string[] = [];
    for (const [id, run] of runs) {
        if (run.status === "error") throw new Error(`Node "${id}", which writes "${name}", failed: ${run.error}`);
        const k = run.key?.key;
        if (k === undefined) throw new Error(`Node "${id}" has no result`);
        results.set(id, run.result);
        keys.push(k);
    }
    return { table: joinDerivedTable(derived.ds, results), keys };
}

function bindDerivedColumns(name: string, fields: string[], derived: DerivedSource): BoundInput {
    const runs = writerRuns(derived, fields);
    return {
        load: async (signal) => {
            const { table, keys } = await joinedWriters(name, derived, runs, signal);
            const rowKeys = table.columns[derived.ds.key];
            return {
                kind: "columns",
                key: `derived:${stableJSON([name, fields, keys])}`,
                size: table.size,
                columns: fields.map((field) => {
                    const values = table.columns[field];
                    if (!values) throw new Error(`Derived datasource "${name}" has no column "${field}"`);
                    return { field, values };
                }),
                rowKeys: rowKeys ? Array.from(rowKeys, String) : undefined,
            };
        },
    };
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
        const column = store.columnIndex[derived.ds.key];
        if (!column) throw new Error(`Derived datasource "${ref.datasource}" has no key column "${derived.ds.key}"`);
        const keys = pass.map((i) => String(column.getValue(i)));
        const key = `rows:${digest(stableJSON([ref.datasource, keys]))}`;
        return { load: async () => ({ kind: "rows", key, all: false, keys: new Set(keys) }) };
    }
    const key = `rows:${stableJSON([ref.datasource, "filtered", store.filterGeneration, store.size])}`;
    return { load: async () => ({ kind: "rows", key, all: false, indices: Uint32Array.from(pass) }) };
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
            const derived = env.derived?.(ref.datasource);
            if (derived) return bindDerivedColumns(ref.datasource, names, derived);
            const ds = env.dataStore(ref.datasource);
            const versions = names.map((f) => ds.columnVersion(f));
            const keyOf = (i: number) => `column:${stableJSON([ds.name, names[i], versions[i]])}`;
            if (ref.kind === "column") {
                return {
                    load: async () => ({ kind: "column", key: keyOf(0), column: await env.loadColumn(ds, names[0]) }),
                };
            }
            return {
                load: async () => {
                    const loaded = await Promise.all(names.map((f) => env.loadColumn(ds, f)));
                    return {
                        kind: "columns",
                        key: `columns:${stableJSON(names.map((_, i) => keyOf(i)))}`,
                        size: ds.size,
                        columns: loaded.map((c, i) => ({ field: names[i], values: columnValues(c) })),
                    };
                },
            };
        }
        case "rows":
            return bindRows(ref, env, spec);
        case "domain": {
            const source = resolveDomainSourceRef(ref.ref, env.domainEnv(env.dataStore(ref.datasource)));
            return { load: async () => ({ kind: "domain", key: `domain:${source.key}`, source }) };
        }
        case "frame": {
            const ds = env.dataStore(ref.datasource);
            return {
                load: async () => {
                    const resolved = await env.resolveFrame(ds, ref.region);
                    const um = ref.micrometresPerUnit;
                    const frame =
                        um && resolved.unit !== "µm" ? withPhysicalUnit(resolved, um, "chart setting") : resolved;
                    return { kind: "frame", key: frameKey(frame), frame };
                },
            };
        }
        case "raster": {
            if (!env.raster) throw new Error("Computed inputs: rasters are not available here");
            const source = env.raster(ref);
            return {
                load: async (signal) => ({ kind: "raster", key: source.key, ...(await source.load(signal)) }),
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

export function rasterInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "raster") throw wrongInput(inputs, port, "raster");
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

/**
 * One column's values, from a `column` input (a stored column, loaded) or a single-column
 * `columns` one (a column of a derived datasource), with the rows' keys when it has them.
 */
export function valuesInput(
    inputs: ResolvedInputs,
    port: string,
): { values: ArrayLike<number> | readonly string[]; rowKeys?: readonly string[] } {
    const i = inputs[port];
    if (i?.kind === "column") return { values: columnValues(i.column) };
    if (i?.kind === "columns" && i.columns.length === 1) return { values: i.columns[0].values, rowKeys: i.rowKeys };
    throw wrongInput(inputs, port, "column");
}
