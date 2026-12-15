import { type ComputedNodeSpec, evaluationOrder, type InputRef, outputTable } from "./computedSpec";
import type { ComputedGraphRuntime } from "./graphRuntime";

/** A layer's host id names the node it draws: `computed:<node id>` (see `host_overlay_ids.ts`). */
const LAYER_PREFIX = "computed:";

/** Every string in `value` that names a node a layer draws, as `computed:<id>` with the node in the graph. */
function drawnNodes(value: unknown, runtime: ComputedGraphRuntime, into = new Set<string>()): Set<string> {
    if (typeof value === "string") {
        const id = value.startsWith(LAYER_PREFIX) ? value.slice(LAYER_PREFIX.length) : undefined;
        if (id && runtime.spec(id)) into.add(id);
    } else if (Array.isArray(value)) {
        for (const v of value) drawnNodes(v, runtime, into);
    } else if (value && typeof value === "object") {
        for (const v of Object.values(value)) drawnNodes(v, runtime, into);
    }
    return into;
}

/** The datasource an input ref names, if it names one. */
function refDatasource(ref: InputRef): string | undefined {
    return "datasource" in ref && typeof ref.datasource === "string" ? ref.datasource : undefined;
}

/**
 * `roots` and everything that reads them, through an edge or a table one of them writes (the
 * statistics over a patch grid, a screen over those), in the order they can be added.
 */
function downstream(nodes: readonly ComputedNodeSpec[], roots: ReadonlySet<string>): ComputedNodeSpec[] {
    const ids = new Set(roots);
    const tables = new Set<string>();
    for (let grew = true; grew; ) {
        grew = false;
        for (const n of nodes) {
            const table = outputTable(n)?.name;
            if (ids.has(n.id) && table && !tables.has(table)) {
                tables.add(table);
                grew = true;
            }
            if (ids.has(n.id)) continue;
            const reads = Object.values(n.inputs).some((ref) =>
                ref.kind === "node" ? ids.has(ref.node) : tables.has(refDatasource(ref) ?? ""),
            );
            if (reads) {
                ids.add(n.id);
                grew = true;
            }
        }
    }
    return evaluationOrder(nodes).filter((n) => ids.has(n.id));
}

/**
 * A new name for `old`: after what it was named after, if that was renamed (a table's
 * `cells_patches_screen` after `cells_patches`), else after its base, a copy's number dropped, so
 * a copy of `cells_patches_2` is `cells_patches_3`. The way `addPatchGridNode` names a new grid.
 */
function rename(old: string, renamed: ReadonlyMap<string, string>, taken: (name: string) => boolean): string {
    let base = old.replace(/_\d+$/, "");
    let longest = "";
    for (const [from, to] of renamed) {
        if (from.length > longest.length && old.startsWith(`${from}_`)) {
            longest = from;
            base = to + old.slice(from.length);
        }
    }
    let name = base;
    for (let i = 2; taken(name); i++) name = `${base}_${i}`;
    return name;
}

/** `spec` under its new id, reading and writing the forks of what it read and wrote. */
function forkSpec(spec: ComputedNodeSpec, ids: ReadonlyMap<string, string>, tables: ReadonlyMap<string, string>) {
    const table = (name: string) => tables.get(name) ?? name;
    const inputs = Object.fromEntries(
        Object.entries(spec.inputs).map(([port, ref]): [string, InputRef] => {
            if (ref.kind === "node") return [port, { ...ref, node: ids.get(ref.node) ?? ref.node }];
            return [port, "datasource" in ref ? { ...ref, datasource: table(ref.datasource) } : ref];
        }),
    );
    const o = spec.output;
    const output: ComputedNodeSpec["output"] =
        o.kind === "datasource"
            ? { ...o, name: table(o.name) }
            : o.kind === "columns"
              ? { ...o, datasource: table(o.datasource) }
              : o.kind === "element"
                ? {
                      ...o,
                      name: table(o.name),
                      coordinates: { ...o.coordinates, datasource: table(o.coordinates.datasource) },
                      table: { ...o.table, name: table(o.table.name) },
                  }
                : o;
    // the fork has not been written to the project repository
    const { materialised: _, ...rest } = spec;
    return {
        ...rest,
        id: ids.get(spec.id) ?? spec.id,
        inputs,
        output,
        ...(spec.partition ? { partition: { ...spec.partition, datasource: table(spec.partition.datasource) } } : {}),
    };
}

/** A copy of `value` with each `computed:<id>` of a forked node naming its fork. */
function renameLayers<T>(value: T, ids: ReadonlyMap<string, string>): T {
    const rename = (v: unknown): unknown => {
        if (typeof v !== "string" || !v.startsWith(LAYER_PREFIX)) return v;
        const id = ids.get(v.slice(LAYER_PREFIX.length));
        return id ? `${LAYER_PREFIX}${id}` : v;
    };
    const walk = (v: unknown) => {
        if (!v || typeof v !== "object") return;
        for (const [k, x] of Object.entries(v)) {
            Reflect.set(v, k, rename(x));
            walk(x);
        }
    };
    const copy = structuredClone(value);
    walk(copy);
    return copy;
}

/**
 * For a copy of a chart: give each computed layer in `config` its own node, so editing one
 * chart's layer does not change the other's. The node each layer draws is forked with everything
 * that reads it (a patch grid's statistics, and a screen over those), each under a new id and
 * writing new tables, named the way `addPatchGridNode` names them; their params are kept, so the
 * copy draws what the original does. Columns the layer is coloured by are made by the forked
 * statistics, under the same names.
 *
 * What else names the original's tables (their own charts, a legacy computed field) is not
 * copied. `taken` says which table names other datasources have. Returns the config, copied,
 * naming the forks, and the ids of the nodes added.
 */
export function forkComputedLayers<T>(
    runtime: ComputedGraphRuntime,
    config: T,
    taken: (table: string) => boolean,
): { config: T; added: string[] } {
    const roots = drawnNodes(config, runtime);
    if (roots.size === 0) return { config, added: [] };
    const nodes = downstream(runtime.toJSON().nodes, roots);
    const tables = new Map<string, string>();
    const ids = new Map<string, string>();
    const renamed = () => new Map([...tables, ...ids]);
    const newTables = () => new Set(tables.values());
    for (const n of nodes) {
        const table = outputTable(n)?.name;
        if (table && !tables.has(table)) {
            const fresh = newTables();
            tables.set(
                table,
                rename(table, renamed(), (t) => taken(t) || runtime.derived.has(t) || fresh.has(t)),
            );
        }
        const fresh = new Set(ids.values());
        ids.set(
            n.id,
            rename(n.id, renamed(), (id) => runtime.spec(id) !== undefined || fresh.has(id)),
        );
    }
    const added: string[] = [];
    try {
        for (const n of nodes) {
            const spec = forkSpec(n, ids, tables);
            runtime.addNode(spec);
            added.push(spec.id);
        }
    } catch (e) {
        for (const id of added.reverse()) runtime.removeNode(id);
        throw e;
    }
    return { config: renameLayers(config, ids), added };
}

/** What forking a copy's layers needs of the app: its graph, if it has one, and its datasources. */
type ChartCopyHost = {
    computed?: { runtime: ComputedGraphRuntime };
    dsIndex: Record<string, unknown>;
};

/** A copy of a chart's config whose computed layers draw nodes of their own (`forkComputedLayers`). */
export function forkChartCopyLayers<T>(host: ChartCopyHost, config: T): T {
    if (!host.computed) return config;
    return forkComputedLayers(host.computed.runtime, config, (name) => name in host.dsIndex).config;
}
