import { defineDescriptor, type OpDescriptor } from "intraspatial/graph/descriptor";
import type { z } from "zod";
import type { ResolvedInputs } from "./inputs";
import { ResultCache } from "./resultCache";

export type RunContext = {
    /** Aborted when a newer key supersedes this run, or nothing observes the node any more. */
    signal: AbortSignal;
    /** How far a long run has got, for the UI: `done` of `total` steps (tiles, say) of `phase`. */
    progress?(done: number, total: number, phase?: string): void;
    /** The sample a partitioned node's run is for: its inputs hold that sample's data only. */
    sample?: string;
};

export type RunProgress = { done: number; total: number; phase?: string };

/** Where an op can run: a CPU op in the compute worker, a GPU op on the main thread, or trivially on main. */
export type Runtime = "worker" | "gpu" | "main";

/**
 * Declared as a method, so it is bivariant in `P`: an op over specific params can be held as an
 * `AnyComputedOp` in the registry. Its params are parsed by its own schema before `run` is called.
 */
export type RunFn<P, R> = {
    run(ctx: RunContext, inputs: ResolvedInputs, params: P): Promise<R>;
}["run"];

/**
 * The kinds of data an op's ports take or give: MDV's host-ref kinds, a node's `table` or `shapes`
 * result, and a `value` that is neither. intraspatial ADR-0026 leaves the shared list open, so this
 * one is MDV's until the convergence map charts it.
 */
export type PortKind = "column" | "rows" | "domain" | "frame" | "image" | "table" | "shapes" | "value";

/** What MDV adds to an op descriptor to run it: where, how big a result is, and how many to keep. */
export type HostRuntime<P, R> = {
    readonly run: Partial<Record<Runtime, RunFn<P, R>>>;
    /**
     * One sample's result depends only on that sample's inputs, so a node running the op may be
     * partitioned by sample. A host runtime property until intraspatial's op descriptor has one
     * (docs/design/analyses-across-regions.md, Q1).
     */
    readonly perSample?: true;
    /** Bytes a result holds, for the cache's budget. The result type comes from `run`. */
    sizeOf?(result: NoInfer<R>): number;
    cacheEntries?: number;
};

/**
 * An op: what a node runs. It is an intraspatial op descriptor (name, version, label, category,
 * help, ports, params as a zod object) with MDV's host runtime, so intraspatial's descriptor
 * functions (`paramsJSONSchema`, `controlsOf`, `outputsOf`) take it as it is. Its params are
 * validated by its own schema, so each op's params need not live in a shared union. `version` is
 * bumped when its output changes for the same inputs and params, which changes every key that
 * names it.
 */
export type ComputedOp<P extends z.ZodObject = z.ZodObject, R = unknown> = OpDescriptor<P, PortKind> & {
    readonly run: Partial<Record<Runtime, RunFn<z.output<P>, R>>>;
    /** As in {@link HostRuntime}: kept apart from the descriptor until intraspatial's has one. */
    readonly perSample?: true;
    /** Bytes a result holds, for the cache's budget. */
    sizeOf?(result: R): number;
    /** Results by content key. */
    readonly cache: ResultCache<R>;
};

/** An op whose params and result types are not known statically: what the registry holds. */
export type AnyComputedOp = ComputedOp<z.ZodObject, unknown>;

/**
 * An op from its descriptor and MDV's runtime for it. The descriptor is checked as
 * `defineDescriptor` checks it (an integer version from 1, no repeated port names).
 */
export function defineOp<P extends z.ZodObject, R>(
    descriptor: OpDescriptor<P, PortKind>,
    runtime: HostRuntime<z.output<P>, R>,
): ComputedOp<P, R> {
    const { cacheEntries, ...host } = runtime;
    return { ...defineDescriptor(descriptor), ...host, cache: new ResultCache<R>(cacheEntries) };
}

/** The runtime the executor uses. GPU first, when an op has it; then the worker. */
export function pickRuntime<P extends z.ZodObject, R>(op: ComputedOp<P, R>): RunFn<z.output<P>, R> {
    const run = op.run.gpu ?? op.run.worker ?? op.run.main;
    if (!run) throw new Error(`Op "${op.name}" has no runtime`);
    return run;
}
