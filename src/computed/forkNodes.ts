import { type ComputedNodeSpec, evaluationOrder, type InputRef, outputTable } from "./computedSpec";
import type { ComputedGraphRuntime } from "./graphRuntime";
import { freshName, nameBase, uniqueName } from "./names";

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
 * `cells_patches-3kf9q_screen` after `cells_patches-3kf9q`), which makes it unique already; else
 * a fresh name after its base (`freshName`), so a copy of `cells_patches-3kf9q` is
 * `cells_patches-<another random part>`, as `addPatchGridNode` names a new grid.
 */
function rename(old: string, renamed: ReadonlyMap<string, string>, taken: (name: string) => boolean): string {
    let longest = "";
    let followed: string | undefined;
    for (const [from, to] of renamed) {
        if (from.length > longest.length && old.startsWith(`${from}_`)) {
            longest = from;
            followed = to + old.slice(from.length);
        }
    }
    return followed !== undefined ? uniqueName(followed, taken) : freshName(nameBase(old), taken);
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
    // copied as it is saved: a view the app holds has observables, which cannot be cloned
    const copy: T = JSON.parse(JSON.stringify(value));
    walk(copy);
    return copy;
}

/** The forks of some nodes, planned: each one's new id and table name, and their specs. */
type Forks = { ids: Map<string, string>; tables: Map<string, string>; specs: ComputedNodeSpec[] };

/**
 * Plan forks of `roots` and everything that reads them (a patch grid's statistics, and a screen
 * over those), each under a new id and writing new tables, named the way `addPatchGridNode` names
 * them: with a random part, so forks made in two browsers before either saves don't clash. Their
 * params are kept, so a copy draws what the original does; the statistics' columns keep their
 * names, so a layer coloured by one still is. `taken` says which table names other
 * datasources have.
 */
function planForks(
    runtime: ComputedGraphRuntime,
    roots: ReadonlySet<string>,
    taken: (table: string) => boolean,
): Forks {
    const nodes = roots.size ? downstream(runtime.toJSON().nodes, roots) : [];
    const tables = new Map<string, string>();
    const ids = new Map<string, string>();
    const renamed = () => new Map([...tables, ...ids]);
    for (const n of nodes) {
        const table = outputTable(n)?.name;
        if (table && !tables.has(table)) {
            const fresh = new Set(tables.values());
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
    return { ids, tables, specs: nodes.map((n) => forkSpec(n, ids, tables)) };
}

/** Add planned forks, upstream first: all of them, or none. Returns their ids. */
function addForks(runtime: ComputedGraphRuntime, { specs }: Forks): string[] {
    const added: string[] = [];
    try {
        for (const spec of specs) {
            runtime.addNode(spec);
            added.push(spec.id);
        }
    } catch (e) {
        for (const id of added.reverse()) runtime.removeNode(id);
        throw e;
    }
    return added;
}

/**
 * For a copy of a chart: give each computed layer in `config` its own node (`planForks`), so
 * editing one chart's layer does not change the other's. What else names the original's tables
 * (their own charts, a legacy computed field) is not copied. Returns the config, copied, naming
 * the forks, and the ids of the nodes added.
 */
export function forkComputedLayers<T>(
    runtime: ComputedGraphRuntime,
    config: T,
    taken: (table: string) => boolean,
): { config: T; added: string[] } {
    const forks = planForks(runtime, drawnNodes(config, runtime), taken);
    if (!forks.specs.length) return { config, added: [] };
    // the copy is made first: a config that cannot be copied adds no node
    const copy = renameLayers(config, forks.ids);
    return { config: copy, added: addForks(runtime, forks) };
}

/** A view, as far as forking goes: its panes, and the charts in each. */
type ForkedView = { dataSources?: Record<string, unknown>; initialCharts?: Record<string, unknown> };

/** `record`'s keys renamed in place, in the order they were. */
function renameKeys(record: Record<string, unknown> | undefined, names: ReadonlyMap<string, string>) {
    if (!record) return;
    const entries = Object.entries(record);
    for (const [k] of entries) delete record[k];
    for (const [k, v] of entries) record[names.get(k) ?? k] = v;
}

/**
 * For a cloned view: give its computed layers, and the panes it has of computed tables, nodes of
 * their own (`planForks`), so editing the clone does not change the view it came from. Its
 * layers draw the forks, and its panes show the forks' tables, with the same charts (one titled
 * after the original's table titled after the fork's). Returns the
 * view, copied, and the ids of the nodes added.
 */
export function forkComputedView<V extends ForkedView>(
    runtime: ComputedGraphRuntime,
    view: V,
    taken: (table: string) => boolean,
): { view: V; added: string[] } {
    const roots = drawnNodes(view.initialCharts, runtime);
    const panes = new Set(Object.keys(view.dataSources ?? {}));
    for (const n of runtime.toJSON().nodes) {
        const table = outputTable(n)?.name;
        if (table && panes.has(table)) roots.add(n.id);
    }
    const forks = planForks(runtime, roots, taken);
    if (!forks.specs.length) return { view, added: [] };
    // the copy is made first: a view that cannot be copied adds no node
    const copy = renameLayers(view, forks.ids);
    renameKeys(copy.dataSources, forks.tables);
    renameKeys(copy.initialCharts, forks.tables);
    // a chart titled after its pane's table (a pane's charts are, unless retitled) is titled after the fork's
    for (const [from, to] of forks.tables) {
        const charts = copy.initialCharts?.[to];
        if (!Array.isArray(charts)) continue;
        for (const c of charts) {
            if (c && typeof c === "object" && "title" in c && c.title === from) Reflect.set(c, "title", to);
        }
    }
    return { view: copy, added: addForks(runtime, forks) };
}

/** What forking a copy's nodes needs of the app: its graph, if it has one, and its datasources. */
type CopyHost = {
    computed?: { runtime: ComputedGraphRuntime };
    dsIndex: Record<string, unknown>;
};

/** A copy of a chart's config whose computed layers draw nodes of their own (`forkComputedLayers`). */
export function forkChartCopyLayers<T>(host: CopyHost, config: T): T {
    if (!host.computed) return config;
    return forkComputedLayers(host.computed.runtime, config, (name) => name in host.dsIndex).config;
}

/** A cloned view whose computed layers and tables are its own (`forkComputedView`). */
export function forkViewCopyNodes<V extends ForkedView>(host: CopyHost, view: V): V {
    if (!host.computed) return view;
    return forkComputedView(host.computed.runtime, view, (name) => name in host.dsIndex).view;
}
