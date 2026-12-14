import type { ElkNode } from "elkjs/lib/elk-api";
import type { GraphViewModel } from "../graphView";

export type Size = { width: number; height: number };
export type Point = { x: number; y: number };

/** Edges between the same two items, drawn as one: the inspector lists each input. */
export function edgePairs(model: GraphViewModel): { from: string; to: string; labels: string[] }[] {
    const pairs = new Map<string, { from: string; to: string; labels: string[] }>();
    for (const e of model.edges) {
        const k = `${e.from}\0${e.to}`;
        const pair = pairs.get(k) ?? { from: e.from, to: e.to, labels: [] };
        pair.labels.push(e.label);
        pairs.set(k, pair);
    }
    return [...pairs.values()];
}

/**
 * Where each item goes, by ELK's layered layout: ranks left to right by depth in the graph, not
 * by kind, so a straight chain is drawn straight, a source sits just before its first reader, and
 * items line up with what they connect to. ELK is loaded on first use.
 */
export async function layoutGraph(model: GraphViewModel, sizes: Map<string, Size>): Promise<Map<string, Point>> {
    const { default: ELK } = await import("elkjs/lib/elk.bundled.js");
    const elk = new ELK();
    const items = [...model.sources, ...model.nodes, ...model.tables];
    const graph: ElkNode = {
        id: "root",
        layoutOptions: {
            "elk.algorithm": "layered",
            "elk.direction": "RIGHT",
            "elk.edgeRouting": "SPLINES",
            "elk.spacing.nodeNode": "16",
            "elk.layered.spacing.nodeNodeBetweenLayers": "72",
            "elk.layered.nodePlacement.strategy": "BRANDES_KOEPF",
            "elk.layered.considerModelOrder.strategy": "NODES_AND_EDGES",
        },
        children: items.map((i) => ({ id: i.key, ...(sizes.get(i.key) ?? { width: 200, height: 64 }) })),
        edges: edgePairs(model).map((e, n) => ({ id: `e${n}`, sources: [e.from], targets: [e.to] })),
    };
    const out = await elk.layout(graph);
    return new Map((out.children ?? []).map((c) => [c.id, { x: c.x ?? 0, y: c.y ?? 0 }]));
}
