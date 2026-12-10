/**
 * PROTOTYPE (graph view, #784) — throwaway. The read-only graph view's model, read from the live
 * computed graph: sources → nodes → tables → charts, with the edges between them.
 */
import type ChartManager from "@/charts/ChartManager";
import { type ComputedNodeSpec, type InputRef, outputTable } from "@/computed/computedSpec";

export type ItemKind = "source" | "image" | "node" | "table" | "chart";
export type Column = "Sources" | "Nodes" | "Tables" | "Charts";

export type Item = {
    id: string;
    kind: ItemKind;
    column: Column;
    /** what it is, e.g. "Zonal stats", "Datasource" */
    type: string;
    title: string;
    subtitle?: string;
    spec?: ComputedNodeSpec;
    /** for a chart: the chart id */
    chartId?: string;
};

export type Edge = { from: string; to: string; label: string; style: "edge" | "writes" | "byName" | "draws" };

export type GraphModel = { items: Item[]; byId: Map<string, Item>; edges: Edge[] };

export const OP_NAMES: Record<string, string> = {
    patchGrid: "Patch grid",
    zonalStats: "Zonal stats",
    anchorScreen: "Anchor screen",
    crossPcf: "Cross-PCF",
};

export const OP_EXPLAIN: Record<string, string> = {
    patchGrid:
        "SIMBA's square patches over a datasource's cells, at half-size stride, kept when they hold enough cells. Its rows are a new table; its shapes can be drawn as a layer.",
    zonalStats:
        "Median, IQR and supported fraction of image channels in each patch, computed on the GPU. They become columns of the patch table.",
    anchorScreen:
        "Spearman ρ of every feature column against an anchor column, per sample, with a permutation p-value. One row per sample and feature.",
    crossPcf: "Cross pair-correlation between two cell types over a range of radii.",
};

export const nodeItemId = (id: string) => `node:${id}`;
export const tableItemId = (name: string) => `table:${name}`;

function refDatasource(ref: InputRef): string | undefined {
    if ("datasource" in ref && typeof ref.datasource === "string") return ref.datasource;
    return undefined;
}

/** Build the view model. Read from an observer: it reads the runtime's observable graph. */
export function buildGraphModel(cm: ChartManager): GraphModel {
    const items: Item[] = [];
    const byId = new Map<string, Item>();
    const edges: Edge[] = [];
    const add = (item: Item) => {
        if (byId.has(item.id)) return byId.get(item.id) as Item;
        items.push(item);
        byId.set(item.id, item);
        return item;
    };
    const edgeKeys = new Set<string>();
    const link = (e: Edge) => {
        const k = `${e.from}>${e.to}>${e.label}`;
        if (edgeKeys.has(k)) return;
        edgeKeys.add(k);
        edges.push(e);
    };
    const computed = cm.computed;
    if (!computed) return { items, byId, edges };
    const runtime = computed.runtime;
    const nodes = runtime.graph.nodes;
    const derived = runtime.derived;

    // tables first so a node reading one by name links to it, not to a "source"
    for (const ds of derived.values()) {
        const store = cm.dsIndex[ds.name]?.dataStore;
        add({
            id: tableItemId(ds.name),
            kind: "table",
            column: "Tables",
            type: "Derived table",
            title: ds.name,
            subtitle: `key ${ds.key}${store ? ` · ${store.size.toLocaleString()} rows` : " · not loaded"}`,
        });
    }

    for (const spec of nodes) {
        const id = nodeItemId(spec.id);
        add({
            id,
            kind: "node",
            column: "Nodes",
            type: OP_NAMES[spec.op] ?? spec.op,
            title: spec.label ?? spec.id,
            subtitle: spec.id,
            spec,
        });
        const table = outputTable(spec);
        if (table) link({ from: id, to: tableItemId(table.name), label: "writes", style: "writes" });
        if (spec.output.kind === "columns") {
            const t = tableItemId(spec.output.datasource);
            add({
                id: t,
                kind: "source",
                column: "Sources",
                type: "Datasource",
                title: spec.output.datasource,
            });
            link({ from: id, to: t, label: "adds columns", style: "writes" });
        }
        for (const [port, ref] of Object.entries(spec.inputs)) {
            if (ref.kind === "node") {
                link({ from: nodeItemId(ref.node), to: id, label: port, style: "edge" });
                continue;
            }
            if (ref.kind === "raster" || ref.kind === "regions") {
                const imgId = `image:${ref.region}/${ref.element}`;
                add({
                    id: imgId,
                    kind: "image",
                    column: "Sources",
                    type: ref.kind === "raster" ? "SpatialData image" : "SpatialData shapes",
                    title: ref.element,
                    subtitle: ref.region,
                });
                const label =
                    ref.kind === "raster"
                        ? `${port}${ref.level !== undefined ? ` @L${ref.level}` : ""}`
                        : port;
                link({ from: imgId, to: id, label, style: "edge" });
                continue;
            }
            const ds = refDatasource(ref);
            if (!ds) continue;
            if (derived.has(ds)) {
                // reads a table a node makes, by name
                link({ from: tableItemId(ds), to: id, label: port, style: "byName" });
                continue;
            }
            const srcId = tableItemId(ds);
            const store = cm.dsIndex[ds]?.dataStore;
            add({
                id: srcId,
                kind: "source",
                column: "Sources",
                type: "Datasource",
                title: ds,
                subtitle: store ? `${store.size.toLocaleString()} rows` : undefined,
            });
            link({ from: srcId, to: id, label: port, style: "edge" });
        }
    }

    // charts on derived tables, and charts whose config draws a node (a computed layer)
    const nodeIds = nodes.map((n) => n.id);
    for (const [chartId, entry] of Object.entries(cm.charts as Record<string, any>)) {
        const chart = entry?.chart;
        if (!chart) continue;
        const dsName: string | undefined = entry.dataSource?.name;
        const config = chart.config ?? {};
        const title = config.title || config.type || chartId;
        const onDerived = dsName && derived.has(dsName);
        let json = "";
        try {
            json = JSON.stringify(config);
        } catch {
            /* ignore */
        }
        const drawn = nodeIds.filter((n) => json.includes(n));
        if (!onDerived && drawn.length === 0) continue;
        const cId = `chart:${chartId}`;
        add({
            id: cId,
            kind: "chart",
            column: "Charts",
            type: drawn.length && !onDerived ? "Chart layer" : "Chart",
            title,
            subtitle: `${config.type}${dsName ? ` on ${dsName}` : ""}`,
            chartId,
        });
        if (onDerived) link({ from: tableItemId(dsName), to: cId, label: "rows", style: "draws" });
        for (const n of drawn) {
            const spec = runtime.spec(n);
            const t = spec && outputTable(spec);
            // a layer draws a node's shapes; colour by a table column
            link({ from: nodeItemId(n), to: cId, label: "layer", style: "draws" });
            if (t && !onDerived) link({ from: tableItemId(t.name), to: cId, label: "colour", style: "byName" });
        }
    }
    return { items, byId, edges };
}

export const upstream = (m: GraphModel, id: string) => m.edges.filter((e) => e.to === id);
export const downstream = (m: GraphModel, id: string) => m.edges.filter((e) => e.from === id);

/** Every item connected to `id`, transitively in both directions. */
export function lineage(m: GraphModel, id: string): Set<string> {
    const seen = new Set([id]);
    const walk = (cur: string, dir: "up" | "down") => {
        for (const e of dir === "up" ? upstream(m, cur) : downstream(m, cur)) {
            const next = dir === "up" ? e.from : e.to;
            if (seen.has(next)) continue;
            seen.add(next);
            walk(next, dir);
        }
    };
    walk(id, "up");
    walk(id, "down");
    return seen;
}

/** Items in a stable topological-ish order: sources, then nodes in evaluation order, tables, charts. */
export function ordered(m: GraphModel): Item[] {
    const rank: Record<Column, number> = { Sources: 0, Nodes: 1, Tables: 2, Charts: 3 };
    return [...m.items].sort((a, b) => rank[a.column] - rank[b.column]);
}

/** "Show in graph": prototype-only event, sent from a layer or table. */
export const SHOW_IN_GRAPH = "mdv-prototype:show-in-graph";
export function showInGraph(itemId: string) {
    window.dispatchEvent(new CustomEvent(SHOW_IN_GRAPH, { detail: { itemId } }));
}
