import type { z } from "zod/v4";
import type { ResolvedInputs } from "./inputs";
import { ResultCache } from "./resultCache";

export type RunContext = {
    /** Aborted when a newer key supersedes this run, or nothing observes the node any more. */
    signal: AbortSignal;
};

/** Where an op can run: a CPU op in the compute worker, a GPU op on the main thread, or trivially on main. */
export type Runtime = "worker" | "gpu" | "main";

export type RunFn<P, R> = (ctx: RunContext, inputs: ResolvedInputs, params: P) => Promise<R>;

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
    /** Bytes a result holds, for the cache's budget. */
    sizeOf?(result: R): number;
    /** Results by content key. */
    readonly cache: ResultCache<R>;
};

export function defineOp<P, R>(op: Omit<ComputedOp<P, R>, "cache"> & { cacheEntries?: number }): ComputedOp<P, R> {
    return { ...op, cache: new ResultCache<R>(op.cacheEntries) };
}

/** The runtime the executor uses. GPU first, when an op has it; then the worker. */
export function pickRuntime<P, R>(op: ComputedOp<P, R>): RunFn<P, R> {
    const run = op.run.gpu ?? op.run.worker ?? op.run.main;
    if (!run) throw new Error(`Op "${op.id}" has no runtime`);
    return run;
}
