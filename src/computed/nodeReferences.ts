import type { ComputedNodeSpec } from "./computedSpec";
import { outputTable } from "./computedSpec";

/** A saved or current view, as far as references go: its panes, and anything in its charts. */
export type ViewLike = { dataSources?: Record<string, unknown>; initialCharts?: Record<string, unknown> };

/** The tables a view shows as panes: a view from before panes were listed shows those its charts are under. */
export const viewPanes = (view: ViewLike) => Object.keys(view.dataSources ?? view.initialCharts ?? {});

const PREFIX = "computed:";

/**
 * Node ids a view's charts name. A layer's host id is `computed:<node>`, and a legacy computed
 * field is `computed:<node>:<output>` (each part URI-encoded): both are found wherever they are in
 * a chart's config, so render stacks of any shape, nested in groups or not, count.
 */
function namedNodes(value: unknown, into: Set<string>) {
    if (typeof value === "string") {
        if (!value.startsWith(PREFIX)) return;
        const rest = value.slice(PREFIX.length);
        into.add(rest);
        const head = rest.split(":")[0];
        try {
            into.add(decodeURIComponent(head));
        } catch {
            into.add(head);
        }
        return;
    }
    if (Array.isArray(value)) {
        for (const v of value) namedNodes(v, into);
        return;
    }
    if (value && typeof value === "object") for (const v of Object.values(value)) namedNodes(v, into);
}

/**
 * Every node something uses: those a view's charts name (a layer, a computed field), those whose
 * table is a view's pane, and everything those reach through `node` inputs.
 */
export function referencedNodes(nodes: readonly ComputedNodeSpec[], views: readonly ViewLike[]): Set<string> {
    const byId = new Map(nodes.map((n) => [n.id, n]));
    const writers = new Map<string, string[]>();
    for (const n of nodes) {
        const table = outputTable(n)?.name;
        if (table) writers.set(table, [...(writers.get(table) ?? []), n.id]);
    }
    const named = new Set<string>();
    for (const view of views) {
        namedNodes(view.initialCharts, named);
        for (const pane of Object.keys(view.dataSources ?? {})) for (const w of writers.get(pane) ?? []) named.add(w);
    }
    const used = new Set<string>();
    const visit = (id: string) => {
        const node = byId.get(id);
        if (!node || used.has(id)) return;
        used.add(id);
        for (const ref of Object.values(node.inputs)) if (ref.kind === "node") visit(ref.node);
    };
    for (const id of named) visit(id);
    return used;
}

/**
 * Of `candidates`, the nodes that read them (zonal stats over a patch grid, a screen over those),
 * and what all of these reach upstream, the nodes nothing uses any more, downstream first (the
 * order they can be removed in without leaving an edge to a missing node). Only these are offered
 * for removal: a node unrelated to the candidates that was never used by a view (one just made,
 * not yet placed) is not swept up because some other layer went.
 */
export function unusedNodes(
    nodes: readonly ComputedNodeSpec[],
    candidates: Iterable<string>,
    views: readonly ViewLike[],
): string[] {
    const byId = new Map(nodes.map((n) => [n.id, n]));
    const used = referencedNodes(nodes, views);
    const reach = new Set<string>();
    const visit = (id: string) => {
        const node = byId.get(id);
        if (!node || reach.has(id)) return;
        reach.add(id);
        for (const ref of Object.values(node.inputs)) if (ref.kind === "node") visit(ref.node);
    };
    const reads = (n: ComputedNodeSpec, id: string) =>
        Object.values(n.inputs).some((r) => r.kind === "node" && r.node === id);
    // what reads a candidate goes with it, unless something keeps it (and so the candidate)
    const affected = new Set(candidates);
    for (let grew = true; grew; ) {
        grew = false;
        for (const n of nodes) {
            if (affected.has(n.id) || ![...affected].some((id) => reads(n, id))) continue;
            affected.add(n.id);
            grew = true;
        }
    }
    for (const id of affected) visit(id);
    // a node read by one that stays stays too, and so on upstream
    const unused = new Set([...reach].filter((id) => !used.has(id)));
    for (let changed = true; changed; ) {
        changed = false;
        for (const id of unused) {
            if (nodes.some((n) => !unused.has(n.id) && reads(n, id))) {
                unused.delete(id);
                changed = true;
            }
        }
    }
    // downstream first: take a node once nothing left in the set reads it
    const order: string[] = [];
    const left = new Set(unused);
    while (left.size) {
        const readBy = (id: string, other: string) => {
            const n = byId.get(other);
            return other !== id && n !== undefined && reads(n, id);
        };
        const next = [...left].filter((id) => ![...left].some((other) => readBy(id, other)));
        if (next.length === 0) break; // a cycle, which parseComputedGraph refuses: leave the rest
        for (const id of next) {
            order.push(id);
            left.delete(id);
        }
    }
    return order;
}
