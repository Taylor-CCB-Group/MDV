import { when } from "mobx";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, withPhysicalUnit } from "@/spatial_stats/analysisFrame";
import type { DomainSource } from "@/spatial_stats/domainSource";
import { type DomainSourceEnv, resolveDomainSourceRef } from "@/spatial_stats/domainSourceRef";
import type { ComputedNodeSpec, InputRef } from "./computedSpec";
import { stableJSON } from "./digest";
import type { RasterInput } from "./raster/spatialDataRaster";

/** An input read for a run, with the key that stands for its content. */
export type ResolvedInput =
    | { kind: "column"; key: string; column: LoadedDataColumn<DataType> }
    | { kind: "domain"; key: string; source: DomainSource }
    | { kind: "frame"; key: string; frame: AnalysisFrame }
    /** One channel of a SpatialData image or labels element, as a tiled pyramid. */
    | ({ kind: "raster"; key: string } & RasterInput)
    /** Another node's result; `port`, when the edge names one, is the output column it wants. */
    | { kind: "node"; key: string; node: string; port?: string; value: unknown };
export type ResolvedInputs = Record<string, ResolvedInput>;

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
     * The evaluation of another node, for `node` inputs. Only a graph runtime has one: a node a
     * chart evaluates on its own has no edges.
     */
    node?(id: string): UpstreamNode | undefined;
};

export type RasterRef = Extract<InputRef, { kind: "raster" }>;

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

export function bindInput(ref: InputRef, env: InputEnv): BoundInput {
    switch (ref.kind) {
        case "column": {
            const field = ref.field;
            if (typeof field !== "string") throw new Error("Computed inputs: column queries are not supported yet");
            const ds = env.dataStore(ref.datasource);
            const version = ds.columnVersion(field);
            return {
                load: async () => ({
                    kind: "column",
                    key: `column:${stableJSON([ds.name, field, version])}`,
                    column: await env.loadColumn(ds, field),
                }),
            };
        }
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
    return Object.entries(spec.inputs).map(([port, ref]) => [port, bindInput(ref, env)]);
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
