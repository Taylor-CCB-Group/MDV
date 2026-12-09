import {
    type ComputedNodeSpec,
    type DerivedDataSource,
    derivedDataSources,
    evaluationOrder,
    type InputRef,
} from "../../computedSpec";
import { opEntry } from "./opCatalog";

/**
 * The project's computed graph as the editor draws it: `docs/design/computed-columns.md`, and the
 * "Computed graph" design sketch. Four columns, left to right:
 *
 * - **sources**: the stored datasources and SpatialData elements nodes read;
 * - **nodes**: the computed nodes;
 * - **tables**: the derived datasources the nodes write, assembled on their key;
 * - **charts**: the charts in the view that show a derived table.
 *
 * Pure, so it is tested without React: the editor lays these items out and draws them.
 */

export type GraphColumn = "source" | "node" | "table" | "chart";

export type GraphItem =
    | { id: string; column: "source"; kind: "datasource"; title: string; datasource: string }
    | {
          id: string;
          column: "source";
          kind: "image" | "shapes";
          title: string;
          region: string;
          element: string;
          /** The channels nodes read, as their refs name them. */
          channels: (string | number)[];
      }
    | { id: string; column: "node"; kind: "node"; title: string; nodeId: string; op: string; opLabel: string }
    | { id: string; column: "table"; kind: "table"; title: string; table: DerivedDataSource }
    | {
          id: string;
          column: "chart";
          kind: "chart";
          title: string;
          chartId: string;
          chartType: string;
          datasource: string;
      };

/**
 * - `input`: a `node` input, the graph's own edges;
 * - `source`: a read of a stored datasource or a SpatialData element;
 * - `writes`: a node writing rows (`rows`) or columns (`+ cols`) of a derived table;
 * - `byName`: a node reading a derived table's columns by name (covered by a `node` input, which
 *   is not drawn as well);
 * - `shows`: a chart on a derived table.
 */
export type GraphLinkStyle = "input" | "source" | "writes" | "byName" | "shows";

export type GraphLink = { id: string; source: string; target: string; style: GraphLinkStyle; label?: string };

export type GraphModel = { items: GraphItem[]; links: GraphLink[] };

export type ChartRef = { id: string; title: string; type: string; datasource: string };

export const itemId = {
    datasource: (name: string) => `ds:${name}`,
    element: (region: string, element: string) => `sd:${region}/${element}`,
    node: (id: string) => `node:${id}`,
    table: (name: string) => `table:${name}`,
    chart: (id: string) => `chart:${id}`,
};

/** At most this many port names on one link's label; the rest are counted. */
const MAX_LABEL_PORTS = 3;

function joinPorts(ports: string[]): string {
    if (ports.length <= MAX_LABEL_PORTS) return ports.join(", ");
    return `${ports.slice(0, MAX_LABEL_PORTS).join(", ")} +${ports.length - MAX_LABEL_PORTS}`;
}

function readsDatasource(ref: InputRef): string | undefined {
    switch (ref.kind) {
        case "column":
        case "columns":
        case "rows":
        case "domain":
        case "frame":
            return ref.datasource;
        default:
            return undefined;
    }
}

export function graphModel(nodes: readonly ComputedNodeSpec[], charts: readonly ChartRef[] = []): GraphModel {
    let derived: Map<string, DerivedDataSource>;
    let ordered: ComputedNodeSpec[];
    try {
        derived = derivedDataSources(nodes);
        ordered = evaluationOrder(nodes);
    } catch {
        // a graph that does not check is still drawn, in the order it is stored
        derived = new Map();
        ordered = [...nodes];
    }
    const byId = new Map(nodes.map((n) => [n.id, n]));
    const items = new Map<string, GraphItem>();
    // links by source → target and style, gathering the ports that make each
    const links = new Map<string, { source: string; target: string; style: GraphLinkStyle; ports: string[] }>();
    const link = (source: string, target: string, style: GraphLinkStyle, port?: string) => {
        const k = `${source}\0${target}\0${style}`;
        const l = links.get(k) ?? { source, target, style, ports: [] };
        if (port && !l.ports.includes(port)) l.ports.push(port);
        links.set(k, l);
    };

    // which derived table each node writes
    const writes = new Map<string, string>();
    for (const ds of derived.values()) for (const n of ds.nodes) writes.set(n, ds.name);

    for (const spec of ordered) {
        const id = itemId.node(spec.id);
        const entry = opEntry(spec.op);
        items.set(id, {
            id,
            column: "node",
            kind: "node",
            title: spec.label ?? entry?.label ?? spec.op,
            nodeId: spec.id,
            op: spec.op,
            opLabel: entry?.label ?? spec.op,
        });

        // the derived tables this node reads by name: a `node` input on their writer is not drawn too
        const readTables = new Set<string>();
        for (const ref of Object.values(spec.inputs)) {
            const ds = readsDatasource(ref);
            if (ds && derived.has(ds)) readTables.add(ds);
        }

        for (const [port, ref] of Object.entries(spec.inputs)) {
            if (ref.kind === "node") {
                if (!byId.has(ref.node)) continue;
                const table = writes.get(ref.node);
                if (table && readTables.has(table)) continue;
                link(itemId.node(ref.node), id, "input", port);
                continue;
            }
            if (ref.kind === "raster" || ref.kind === "regions") {
                const sid = itemId.element(ref.region, ref.element);
                const existing = items.get(sid);
                const channel = ref.kind === "raster" ? ref.channel : undefined;
                if (existing?.kind === "image" || existing?.kind === "shapes") {
                    if (channel !== undefined && !existing.channels.includes(channel)) existing.channels.push(channel);
                } else {
                    items.set(sid, {
                        id: sid,
                        column: "source",
                        kind: ref.kind === "raster" ? "image" : "shapes",
                        title: ref.element,
                        region: ref.region,
                        element: ref.element,
                        channels: channel !== undefined ? [channel] : [],
                    });
                }
                link(sid, id, "source", port);
                continue;
            }
            const ds = readsDatasource(ref);
            if (!ds) continue;
            if (derived.has(ds)) {
                link(itemId.table(ds), id, "byName", port);
                continue;
            }
            const sid = itemId.datasource(ds);
            if (!items.has(sid))
                items.set(sid, { id: sid, column: "source", kind: "datasource", title: ds, datasource: ds });
            link(sid, id, "source", port);
        }
    }

    for (const ds of derived.values()) {
        const tid = itemId.table(ds.name);
        items.set(tid, { id: tid, column: "table", kind: "table", title: ds.name, table: ds });
        const writers = new Set(ds.nodes);
        for (const n of ds.nodes) {
            const spec = byId.get(n);
            // a writer that reads another writer of the table adds columns to its rows
            const addsColumns =
                spec !== undefined &&
                Object.values(spec.inputs).some((r) => r.kind === "node" && writers.has(r.node) && r.node !== n);
            link(itemId.node(n), tid, "writes", addsColumns ? "+ cols" : "rows");
        }
    }

    for (const c of charts) {
        if (!derived.has(c.datasource)) continue;
        const cid = itemId.chart(c.id);
        items.set(cid, {
            id: cid,
            column: "chart",
            kind: "chart",
            title: c.title || c.type,
            chartId: c.id,
            chartType: c.type,
            datasource: c.datasource,
        });
        link(itemId.table(c.datasource), cid, "shows");
    }

    return {
        items: [...items.values()],
        links: [...links.values()].map((l) => ({
            id: `${l.style}:${l.source}->${l.target}`,
            source: l.source,
            target: l.target,
            style: l.style,
            ...(l.ports.length ? { label: joinPorts(l.ports) } : {}),
        })),
    };
}

export const COLUMN_ORDER: readonly GraphColumn[] = ["source", "node", "table", "chart"];

export type LayoutOptions = { columnWidth: number; rowHeight: number; gap: number };

const DEFAULT_LAYOUT: LayoutOptions = { columnWidth: 300, rowHeight: 96, gap: 24 };

/**
 * Positions by column: items stack in the order the model lists them, which is evaluation order
 * for nodes and first use for the rest. No layout engine yet; positions are not saved.
 */
export function layoutModel(
    model: GraphModel,
    options: Partial<LayoutOptions> = {},
): Map<string, { x: number; y: number }> {
    const o = { ...DEFAULT_LAYOUT, ...options };
    const placed = new Map<string, { x: number; y: number }>();
    for (const [i, column] of COLUMN_ORDER.entries()) {
        let y = 0;
        for (const item of model.items) {
            if (item.column !== column) continue;
            placed.set(item.id, { x: i * o.columnWidth, y });
            y += o.rowHeight + o.gap;
        }
    }
    return placed;
}

/** Every item the selected one reaches through links, upstream and downstream, for highlighting. */
export function connected(model: GraphModel, id: string): Set<string> {
    const out = new Set([id]);
    const walk = (from: string, forward: boolean) => {
        for (const l of model.links) {
            const [a, b] = forward ? [l.source, l.target] : [l.target, l.source];
            if (a !== from || out.has(b)) continue;
            out.add(b);
            walk(b, forward);
        }
    };
    walk(id, true);
    walk(id, false);
    return out;
}
