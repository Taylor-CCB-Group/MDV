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
 * An op: what a node runs. Its params are validated by its own schema, so each op's params need
 * not live in a shared union. `version` is bumped when its output changes for the same inputs and
 * params, which changes every key that names it.
 */
export type ComputedOp<P, R> = {
    readonly id: string;
    readonly version: number;
    readonly params: z.ZodType<P>;
    readonly run: Partial<Record<Runtime, RunFn<P, R>>>;
    /**
     * One sample's result depends only on that sample's inputs, so a node running the op may be
     * partitioned by sample. A host runtime property until intraspatial's op descriptor has one
     * (docs/design/analyses-across-regions.md, Q1).
     */
    readonly perSample?: true;
    /** Bytes a result holds, for the cache's budget. */
    sizeOf?(result: R): number;
    /** Results by content key. */
    readonly cache: ResultCache<R>;
};

/** An op whose params and result types are not known statically: what the registry holds. */
export type AnyComputedOp = ComputedOp<unknown, unknown>;

export function defineOp<P, R>(op: Omit<ComputedOp<P, R>, "cache"> & { cacheEntries?: number }): ComputedOp<P, R> {
    return { ...op, cache: new ResultCache<R>(op.cacheEntries) };
}

/** The runtime the executor uses. GPU first, when an op has it; then the worker. */
export function pickRuntime<P, R>(op: ComputedOp<P, R>): RunFn<P, R> {
    const run = op.run.gpu ?? op.run.worker ?? op.run.main;
    if (!run) throw new Error(`Op "${op.id}" has no runtime`);
    return run;
}
