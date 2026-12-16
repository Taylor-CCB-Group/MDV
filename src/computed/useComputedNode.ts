import { type DependencyList, useEffect, useState } from "react";
import type { z } from "zod";
import { appInputEnv } from "./appInputEnv";
import type { ComputedNodeSpec } from "./computedSpec";
import { ComputedNodeRun } from "./executor";
import type { InputEnv } from "./inputs";
import type { ComputedOp } from "./ops";

/**
 * Evaluate a node for as long as the component is mounted. `getSpec` is read inside a MobX
 * reaction, so it should read the observable config it builds the spec from; `deps` are the
 * non-observable values it closes over. Read the returned run's fields from an `observer`.
 */
export function useComputedNode<P extends z.ZodObject, R>(
    op: ComputedOp<P, R>,
    getSpec: () => ComputedNodeSpec | undefined,
    deps: DependencyList,
    env: InputEnv = appInputEnv,
): ComputedNodeRun<P, R> {
    const [run] = useState(() => new ComputedNodeRun(op, env));
    // biome-ignore lint/correctness/useExhaustiveDependencies: `getSpec` is re-read through `deps`
    useEffect(() => run.track(getSpec), [run, ...deps]);
    return run;
}
