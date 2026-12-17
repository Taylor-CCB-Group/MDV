import type { ComputedGraph, ComputedNodeSpec } from "./computedSpec";
import { upgradeZonalStatsNode } from "./ops/zonalStats";

/**
 * Saved nodes read as their op's current version, by op, where the newer version needs nothing
 * of them that the older did not record. A node with no upgrade keeps its version, and is
 * reported as made by an earlier MDV.
 */
const UPGRADES: Record<string, (spec: ComputedNodeSpec) => ComputedNodeSpec> = {
    zonalStats: upgradeZonalStatsNode,
};

/** The graph with each node its op can upgrade read as the op's current version. */
export function upgradeNodes(graph: ComputedGraph): ComputedGraph {
    let changed = false;
    const nodes = graph.nodes.map((n) => {
        const up = UPGRADES[n.op]?.(n) ?? n;
        if (up !== n) changed = true;
        return up;
    });
    return changed ? { ...graph, nodes } : graph;
}
