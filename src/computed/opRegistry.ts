import { z } from "zod/v4";
import { type AnyComputedOp, defineOp } from "./ops";

const registered = new Map<string, AnyComputedOp>();

/** Make ops available to project-level nodes, by id. Registering an id again replaces it. */
export function registerOps(...ops: AnyComputedOp[]) {
    for (const op of ops) registered.set(op.id, op);
}

/** The op `id` names, if this runtime has it. */
export function getOp(id: string): AnyComputedOp | undefined {
    return registered.get(id);
}

/**
 * Stands in for an op this runtime does not have (a newer MDV wrote the node), so the node is
 * reported unavailable rather than breaking the graph.
 */
export function missingOp(id: string): AnyComputedOp {
    return defineOp<unknown, unknown>({
        id,
        version: Number.MAX_SAFE_INTEGER,
        params: z.unknown(),
        cacheEntries: 0,
        run: {
            main: async () => {
                throw new Error(`"${id}" is not available in this version of MDV`);
            },
        },
    });
}
