import type { DataType, LoadedDataColumn } from "@/charts/charts";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, withPhysicalUnit } from "@/spatial_stats/analysisFrame";
import type { DomainSource } from "@/spatial_stats/domainSource";
import { type DomainSourceEnv, resolveDomainSourceRef } from "@/spatial_stats/domainSourceRef";
import type { ComputedNodeSpec, InputRef } from "./computedSpec";
import { stableJSON } from "./digest";

/** An input read for a run, with the key that stands for its content. */
export type ResolvedInput =
    | { kind: "column"; key: string; column: LoadedDataColumn<DataType> }
    | { kind: "domain"; key: string; source: DomainSource }
    | { kind: "frame"; key: string; frame: AnalysisFrame };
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
};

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

export function frameInput(inputs: ResolvedInputs, port: string) {
    const i = inputs[port];
    if (i?.kind !== "frame") throw wrongInput(inputs, port, "frame");
    return i.frame;
}
