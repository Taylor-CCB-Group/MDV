import { OTHER_CATEGORY } from "intraspatial/graph/descriptor";
import { z } from "zod";
import { type AnyComputedOp, defineOp } from "./ops";

const registered = new Map<string, AnyComputedOp>();

/** Make ops available to project-level nodes, by name. Registering a name again replaces it. */
export function registerOps(...ops: AnyComputedOp[]) {
    for (const op of ops) registered.set(op.name, op);
}

/** The op `name` names, if this runtime has it. */
export function getOp(name: string): AnyComputedOp | undefined {
    return registered.get(name);
}

/**
 * Stands in for an op this runtime does not have (a newer MDV wrote the node), so the node is
 * reported unavailable rather than breaking the graph.
 */
export function missingOp(name: string): AnyComputedOp {
    return defineOp(
        {
            name,
            version: Number.MAX_SAFE_INTEGER,
            label: name,
            describe: "An op this version of MDV does not have.",
            category: OTHER_CATEGORY,
            inputs: [],
            outputs: [],
            // Whatever was stored, so the node's params are still listed as they are.
            params: z.looseObject({}),
        },
        {
            cacheEntries: 0,
            run: {
                main: async () => {
                    throw new Error(`"${name}" is not available in this version of MDV`);
                },
            },
        },
    );
}
