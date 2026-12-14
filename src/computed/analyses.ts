import { type ComputedNodeSpec, outputTable } from "./computedSpec";

/**
 * Analyses: the closed groups of computed nodes that the project's repository stores one per
 * group (GLOSSARY.md, #782). The runtime holds one flat graph; it is split into analyses when it
 * is saved, and assembled from them when it is loaded.
 */

/** Where the loaded nodes came from: each node's analysis, and when each analysis was created. */
export type AnalysisOrigins = {
    nodeAnalysis: ReadonlyMap<string, string>;
    /** ISO times, so they compare as strings. */
    created: ReadonlyMap<string, string>;
};

export type AnalysisSplit = {
    analyses: { id: string; nodes: ComputedNodeSpec[] }[];
    /** Stored analyses that no longer have nodes of their own: emptied, or joined into another. */
    deleted: string[];
};

/** The datasource a node writes rows or columns into, if any. */
function writesInto(spec: ComputedNodeSpec): string | undefined {
    const o = spec.output;
    return o.kind === "columns" ? o.datasource : outputTable(spec)?.name;
}

/** Datasources a node reads by name. */
function readsByName(spec: ComputedNodeSpec): string[] {
    const names: string[] = [];
    for (const ref of Object.values(spec.inputs)) {
        if (ref.kind === "column" || ref.kind === "columns" || ref.kind === "rows") names.push(ref.datasource);
    }
    return names;
}

/**
 * The connected components of `nodes`, each in the order the nodes were given. Two nodes are
 * connected by a `node` edge, by one reading a derived table the other writes, or by both writing
 * one derived table. Stored datasources connect nothing.
 */
export function analysisComponents(nodes: readonly ComputedNodeSpec[]): ComputedNodeSpec[][] {
    const parent = new Map<string, string>(nodes.map((n) => [n.id, n.id]));
    const find = (id: string): string => {
        let root = id;
        while (parent.get(root) !== root) root = parent.get(root) ?? root;
        parent.set(id, root);
        return root;
    };
    const join = (a: string, b: string) => {
        if (!parent.has(a) || !parent.has(b)) return;
        parent.set(find(a), find(b));
    };
    const tableWriters = new Map<string, string>();
    for (const n of nodes) {
        const table = outputTable(n)?.name;
        if (table !== undefined && !tableWriters.has(table)) tableWriters.set(table, n.id);
    }
    for (const n of nodes) {
        for (const ref of Object.values(n.inputs)) if (ref.kind === "node") join(n.id, ref.node);
        const into = writesInto(n);
        const writer = into === undefined ? undefined : tableWriters.get(into);
        if (writer) join(n.id, writer);
        for (const name of readsByName(n)) {
            const w = tableWriters.get(name);
            if (w) join(n.id, w);
        }
    }
    const components = new Map<string, ComputedNodeSpec[]>();
    for (const n of nodes) {
        const root = find(n.id);
        const list = components.get(root);
        if (list) list.push(n);
        else components.set(root, [n]);
    }
    return [...components.values()];
}

/**
 * Split the graph into analyses, keeping stored ids stable:
 * - each stored analysis is inherited by the component holding most of its nodes (the first such
 *   component on a tie); other components with some of its nodes split off under new ids;
 * - a component that inherits several analyses (they joined) keeps the oldest, and the others are
 *   deleted;
 * - a stored analysis with no nodes left is deleted;
 * - a component of new nodes only is a new analysis.
 */
export function splitAnalyses(
    nodes: readonly ComputedNodeSpec[],
    origins: AnalysisOrigins,
    newId: () => string,
): AnalysisSplit {
    const components = analysisComponents(nodes);
    const heirs = new Map<number, string[]>();
    const counts = new Map<string, number[]>();
    components.forEach((c, i) => {
        for (const n of c) {
            const from = origins.nodeAnalysis.get(n.id);
            if (from === undefined) continue;
            const perComponent = counts.get(from) ?? [];
            perComponent[i] = (perComponent[i] ?? 0) + 1;
            counts.set(from, perComponent);
        }
    });
    for (const [analysis, perComponent] of counts) {
        let best = -1;
        perComponent.forEach((count, i) => {
            if (count !== undefined && (best < 0 || count > (perComponent[best] ?? 0))) best = i;
        });
        heirs.set(best, [...(heirs.get(best) ?? []), analysis]);
    }
    const age = (id: string) => origins.created.get(id) ?? "";
    const deleted = [...new Set(origins.created.keys())].filter((id) => !counts.has(id));
    const analyses = components.map((c, i) => {
        const inherited = (heirs.get(i) ?? []).sort((a, b) => age(a).localeCompare(age(b)) || a.localeCompare(b));
        deleted.push(...inherited.slice(1));
        return { id: inherited[0] ?? newId(), nodes: c };
    });
    return { analyses, deleted };
}
