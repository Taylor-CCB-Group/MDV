import { z } from "zod";
import { DataTypeSchema, FieldSpecSchema } from "@/charts/schemas/ChartConfigSchema";
import { digest, stableJSON } from "./digest";

export { digest, stableJSON };

/**
 * Serialised form of computed columns and derived datasources: see
 * `docs/design/computed-columns.md`. Schemas only, with the two pure rules the design depends on
 * (evaluation order and content keys). `executor.ts` evaluates a node; nothing here is wired into
 * chart config yet.
 *
 * The node shape follows intraspatial's serialised `GraphNode` (`{ id, op, params, inputs }`), so
 * the two can share a composer.
 */

const DomainSourceRefSchema = z.discriminatedUnion("kind", [
    z.object({ kind: z.literal("selection"), chartId: z.string() }),
    z.object({ kind: z.literal("gate"), gateId: z.string() }),
    z.object({ kind: z.literal("region"), region: z.string().optional() }),
]);

/**
 * What a node reads. References only: a node never holds a copy of its inputs.
 *
 * A dependency on another node is always a `node` input; nothing else is an edge. A column that a
 * node made is read through a `node` input to it, with `port` naming the column. `column` and
 * `columns` take stored columns and queries over them (`FieldSpecSchema`), not a
 * `ComputedColumnsRef`, which belongs to chart config only; naming a derived datasource there is
 * refused when inputs are bound. A `rows` input may name one only if the node already reaches its
 * producers through `node` inputs: see `parseComputedGraph`.
 */
export const InputRefSchema = z.discriminatedUnion("kind", [
    /** One column: a name, or a query that must resolve to exactly one column. */
    z.object({ kind: z.literal("column"), datasource: z.string(), field: FieldSpecSchema }),
    z.object({ kind: z.literal("columns"), datasource: z.string(), fields: z.array(FieldSpecSchema) }),
    z.object({
        kind: z.literal("rows"),
        datasource: z.string(),
        rows: z.union([z.literal("all"), z.literal("filtered"), z.object({ gate: z.string() })]),
    }),
    /** An observation window. `datasource` is the table whose gates, charts and regions `ref` names. */
    z.object({ kind: z.literal("domain"), datasource: z.string(), ref: DomainSourceRefSchema }),
    /**
     * The frame statistics are computed in (µm), from a datasource's region: its SpatialData
     * transform, else `regions.scale`. Its key is the resolved matrix, so changing where the scale
     * comes from invalidates the result. `micrometresPerUnit` applies only when the store leaves
     * its unit unstated.
     */
    z.object({
        kind: z.literal("frame"),
        datasource: z.string(),
        region: z.string().optional(),
        micrometresPerUnit: z.number().positive().optional(),
    }),
    /**
     * An image source: one image or labels element of a region's SpatialData store. Its channels,
     * levels and placement are read from the store; which channels, at what level and where pixels
     * count are the reading node's params (read options), so two nodes can read one image differently.
     * With no `region`, a node partitioned by sample reads the element of each sample's store, as a
     * frame with no region is the sample's frame.
     */
    z.object({ kind: z.literal("image"), region: z.string().optional(), element: z.string() }),
    /** One channel of a raster, as earlier MDVs saved it. Kept so their graphs parse; not read. */
    z.object({
        kind: z.literal("raster"),
        region: z.string(),
        element: z.string(),
        channel: z.union([z.string(), z.number().int().nonnegative()]),
        level: z.number().int().nonnegative().optional(),
    }),
    z.object({ kind: z.literal("regions"), from: z.literal("shapes"), region: z.string(), element: z.string() }),
    /** Another node's output: the edges of the graph. `port` names one of its output columns. */
    z.object({ kind: z.literal("node"), node: z.string(), port: z.string().optional() }),
]);
export type InputRef = z.infer<typeof InputRefSchema>;

export const ColumnSpecSchema = z.object({
    field: z.string(),
    name: z.string().optional(),
    datatype: DataTypeSchema,
});
export type ColumnSpec = z.infer<typeof ColumnSpecSchema>;

/** Declared from params and input metadata, before running, so pickers can list the columns. */
export const OutputSpecSchema = z.discriminatedUnion("kind", [
    z.object({ kind: z.literal("columns"), datasource: z.string(), columns: z.array(ColumnSpecSchema) }),
    z.object({
        kind: z.literal("datasource"),
        name: z.string(),
        /** Column whose values identify a row across recomputes, e.g. `patch_id`. */
        key: z.string(),
        columns: z.array(ColumnSpecSchema),
    }),
    /** A value a chart draws (a cross-PCF tensor); not columns. */
    z.object({ kind: z.literal("value"), type: z.string() }),
    /**
     * New geometry and the table that annotates it: row i of the table is feature i. The table
     * is a derived datasource like any other. The geometry is in the analysis frame of
     * `coordinates.datasource`'s region (its SpatialData coordinate system, else `regions.scale`
     * µm), so a chart on any datasource in that frame can draw it.
     */
    z.object({
        kind: z.literal("element"),
        elementType: z.literal("shapes"),
        name: z.string(),
        coordinates: z.object({ datasource: z.string(), region: z.string().optional() }),
        table: z.object({ name: z.string(), key: z.string(), columns: z.array(ColumnSpecSchema) }),
    }),
]);

/**
 * How a node runs per sample: once for each sample, each run reading only that sample's inputs
 * (docs/design/analyses-across-regions.md, Q1). Until a samples table is declared, the samples
 * are the regions of `datasource`. A sample is computed only when something pulls it (a layer
 * drawing its region, say), never all at once.
 */
export const PartitionSchema = z.object({
    kind: z.literal("samples"),
    /** The datasource whose regions are the samples. */
    datasource: z.string(),
    /** Only these samples are in scope; absent, every sample is. */
    only: z.array(z.string()).optional(),
});
export type Partition = z.infer<typeof PartitionSchema>;

export const ComputedNodeSpecSchema = z.object({
    id: z.string().min(1),
    label: z.string().optional(),
    op: z.string().min(1),
    /** Bumped when the op's output changes for the same inputs and params. */
    opVersion: z.number().int().nonnegative(),
    inputs: z.record(z.string(), InputRefSchema),
    /** Validated by the op's own schema; plain JSON here. */
    params: z.record(z.string(), z.unknown()),
    output: OutputSpecSchema,
    /**
     * Run once per sample. Region-dependent inputs then resolve for the sample being run: a
     * `frame` with no `region` is that sample's, and `column` / `columns` on the partition's
     * datasource read that sample's rows only. A ref that names a `region` keeps it, as a fixed one.
     */
    partition: PartitionSchema.optional(),
    /** `snapshot` (default): the row selection is captured, not followed. */
    live: z.object({ filters: z.enum(["snapshot", "follow"]) }).optional(),
    /** Set when the result was written to the project repository (ADR-0023). */
    materialised: z
        .object({ key: z.string(), at: z.string(), snapshot: z.string().optional(), library: z.string() })
        .optional(),
});
export type ComputedNodeSpec = z.infer<typeof ComputedNodeSpecSchema>;

/** Newest computed-graph schema this runtime reads. Bump when the shape changes. */
export const COMPUTED_GRAPH_SCHEMA_VERSION = 2;

/**
 * Every computed node in a project, in one registry beside the datasources list rather than in
 * it: runtimes that predate schema versions read that list entry by entry and would misread a
 * derived datasource. Node ids are unique across the project, so any node can be an edge's end.
 * Derived datasources are not listed separately; they are the `datasource` outputs of these nodes.
 */
export const ComputedGraphSchema = z.object({
    schemaVersion: z.number().int().positive(),
    nodes: z.array(ComputedNodeSpecSchema),
});
export type ComputedGraph = z.infer<typeof ComputedGraphSchema>;

/** Whether two nodes run over the same samples (`only` aside, which narrows one node's scope). */
export function samePartition(a: Partition | undefined, b: Partition | undefined): boolean {
    if (!a || !b) return a === b;
    return a.kind === b.kind && a.datasource === b.datasource;
}

/**
 * Version 1 to 2: a patch grid over one region becomes a node partitioned by sample with only
 * that sample in scope, and what reads it takes the same partition (docs/design/
 * analyses-across-regions.md, Migrating single-region nodes). Its rows are unchanged. A node the
 * transform cannot map is left as it was, and the graph check reports it.
 */
function partitionSingleRegionGrids(graph: ComputedGraph): ComputedGraph {
    const nodes = graph.nodes.map((n): ComputedNodeSpec => {
        if (n.op !== "patchGrid") return n;
        const { regionColumn, ...inputs } = n.inputs;
        const { region, ...params } = n.params;
        const migrated: ComputedNodeSpec = { ...n, opVersion: Math.max(n.opVersion, 2), inputs, params };
        if (regionColumn?.kind !== "column" || typeof region !== "string") return migrated;
        const datasource = regionColumn.datasource;
        const frame = inputs.frame;
        if (frame?.kind === "frame" && frame.datasource === datasource && frame.region === region) {
            const { region: _, ...rest } = frame;
            migrated.inputs = { ...inputs, frame: rest };
        }
        if (migrated.output.kind === "element") {
            const { region: _, ...coordinates } = migrated.output.coordinates;
            migrated.output = { ...migrated.output, coordinates };
        }
        migrated.partition = { kind: "samples", datasource, only: [region] };
        return migrated;
    });
    // downstream takes its upstream's partition, in evaluation order so it reaches every level
    const byId = new Map(nodes.map((n) => [n.id, n]));
    let order: ComputedNodeSpec[];
    try {
        order = evaluationOrder(nodes);
    } catch {
        return { schemaVersion: 2, nodes };
    }
    for (const n of order) {
        const node = byId.get(n.id);
        if (!node || node.partition) continue;
        const partitions = nodeInputs(node).flatMap((id) => {
            const p = byId.get(id)?.partition;
            return p ? [p] : [];
        });
        if (partitions.length === 0) continue;
        byId.set(n.id, { ...node, partition: partitions[0] });
    }
    return { schemaVersion: 2, nodes: nodes.map((n) => byId.get(n.id) ?? n) };
}

/** A stored graph as read: the current schema, or an older one transformed to it. */
const StoredComputedGraphSchema = z.union([
    ComputedGraphSchema.extend({ schemaVersion: z.literal(COMPUTED_GRAPH_SCHEMA_VERSION) }),
    ComputedGraphSchema.extend({ schemaVersion: z.literal(1) }).transform(partitionSingleRegionGrids),
]);

/**
 * Every `node` edge joins nodes with the same partition: a run for one sample reads its upstream's
 * run for the same sample. A node with no partition reading a partitioned one would gather every
 * sample, which is not supported yet; nor is a partitioned node reading an unpartitioned one.
 */
function checkPartitions(nodes: readonly ComputedNodeSpec[]) {
    const byId = new Map(nodes.map((n) => [n.id, n]));
    // the writers of one table join row by row, so sample by sample
    const tables = new Map<string, ComputedNodeSpec>();
    for (const n of nodes) {
        const name = outputTable(n)?.name;
        if (name === undefined) continue;
        const first = tables.get(name);
        if (!first) tables.set(name, n);
        else if (!samePartition(first.partition, n.partition)) {
            throw new Error(`Computed nodes "${first.id}" and "${n.id}" write "${name}" over different samples`);
        }
    }
    for (const n of nodes) {
        for (const dep of nodeInputs(n)) {
            const up = byId.get(dep);
            if (!up) continue;
            if (!samePartition(n.partition, up.partition)) {
                const per = (s: ComputedNodeSpec) =>
                    s.partition ? `runs per sample of "${s.partition.datasource}"` : "runs once";
                throw new Error(
                    `Computed node "${n.id}" ${per(n)} but reads "${dep}", which ${per(up)}: nodes joined by an edge must run over the same samples`,
                );
            }
            // a sample's run reads its upstream's for the same sample, which must be in its scope
            const covered = up.partition?.only;
            if (!covered) continue;
            const only = n.partition?.only;
            const outside = only?.filter((s) => !covered.includes(s));
            if (!outside || outside.length) {
                throw new Error(
                    `Computed node "${n.id}" runs for ${outside ? outside.join(", ") : "every sample"}, but "${dep}" covers only ${covered.join(", ")}`,
                );
            }
        }
    }
}

/** A derived datasource (or an element's table), assembled from the nodes that write it, joined on `key`. */
export type DerivedDataSource = {
    name: string;
    key: string;
    /** Each column with the node that makes it. */
    columns: (z.infer<typeof ColumnSpecSchema> & { node: string })[];
    nodes: string[];
};

export type ComputedGraphParse =
    /** `graph` is at the current schema version, transformed from an older one if need be. */
    | { ok: true; graph: ComputedGraph; derived: Map<string, DerivedDataSource> }
    | { ok: false; reason: "newer"; schemaVersion: number }
    | { ok: false; reason: "invalid"; error: Error };

/** The rows a node's output adds to or makes: a derived datasource's, or an element's table. */
export function outputTable(spec: ComputedNodeSpec): { name: string; key: string; columns: ColumnSpec[] } | undefined {
    const o = spec.output;
    if (o.kind === "datasource") return o;
    if (o.kind === "element") return o.table;
    return undefined;
}

function outputDatasource(spec: ComputedNodeSpec) {
    const o = spec.output;
    return o.kind === "columns" ? o.datasource : outputTable(spec)?.name;
}

function outputColumns(spec: ComputedNodeSpec) {
    const o = spec.output;
    return o.kind === "columns" ? o.columns : (outputTable(spec)?.columns ?? []);
}

/** Derived datasources by name. Throws if the nodes writing one disagree on its key or a column. */
export function derivedDataSources(nodes: readonly ComputedNodeSpec[]): Map<string, DerivedDataSource> {
    const derived = new Map<string, DerivedDataSource>();
    for (const node of nodes) {
        const table = outputTable(node);
        if (!table) continue;
        const { name, key } = table;
        const ds = derived.get(name) ?? { name, key, columns: [], nodes: [] };
        if (ds.key !== key) {
            throw new Error(`Derived datasource "${name}": node "${node.id}" keys on "${key}", not "${ds.key}"`);
        }
        ds.nodes.push(node.id);
        ds.columns.push(...table.columns.map((c) => ({ ...c, node: node.id })));
        derived.set(name, ds);
    }
    return derived;
}

/** Every node `id` reaches through `node` inputs, not counting itself. */
function upstream(id: string, byId: Map<string, ComputedNodeSpec>, seen = new Set<string>()) {
    const node = byId.get(id);
    if (!node) return seen;
    for (const dep of nodeInputs(node)) {
        if (seen.has(dep)) continue;
        seen.add(dep);
        upstream(dep, byId, seen);
    }
    return seen;
}

/**
 * Names are addresses, not edges. A node may read the rows of a derived datasource, or name a
 * column that another node made, only if it already reaches the producer through `node` inputs.
 * Otherwise the dependency would be invisible to evaluation order and content keys. (Binding
 * refuses `column` and `columns` reads of a derived datasource anyway; this keeps graphs saved
 * before that loading, with only those nodes failing.)
 */
function checkReads(nodes: readonly ComputedNodeSpec[]) {
    const byId = new Map(nodes.map((n) => [n.id, n]));
    const producer = new Map<string, string>(); // "datasource\0field" -> node id
    const writers = new Map<string, string[]>(); // derived datasource -> node ids
    const keys = new Map<string, string>(); // derived datasource -> its key column
    for (const n of nodes) {
        const ds = outputDatasource(n);
        if (ds === undefined) continue;
        const table = outputTable(n);
        if (table) {
            writers.set(ds, [...(writers.get(ds) ?? []), n.id]);
            keys.set(ds, table.key);
        }
        for (const c of outputColumns(n)) {
            const k = `${ds}\0${c.field}`;
            const other = producer.get(k);
            if (other) throw new Error(`Column "${ds}.${c.field}" is made by both "${other}" and "${n.id}"`);
            producer.set(k, n.id);
        }
    }
    for (const n of nodes) {
        const reach = upstream(n.id, byId);
        for (const [port, ref] of Object.entries(n.inputs)) {
            if (ref.kind === "node") {
                const target = byId.get(ref.node);
                if (ref.port && target && !outputColumns(target).some((c) => c.field === ref.port)) {
                    throw new Error(
                        `Computed node "${n.id}" reads port "${ref.port}", which "${ref.node}" does not output`,
                    );
                }
                continue;
            }
            if (ref.kind !== "column" && ref.kind !== "columns" && ref.kind !== "rows") continue;
            const ds = ref.datasource;
            const ws = writers.get(ds);
            // the node that makes the key column makes the rows: every read of the table needs them
            const key = keys.get(ds);
            const base = key === undefined ? undefined : producer.get(`${ds}\0${key}`);
            if (base && !reach.has(base)) {
                throw new Error(
                    `Computed node "${n.id}" reads derived datasource "${ds}" (input "${port}") without a node input from "${base}", which makes its rows`,
                );
            }
            if (ws && !ws.some((w) => reach.has(w))) {
                throw new Error(
                    `Computed node "${n.id}" reads derived datasource "${ds}" (input "${port}") without a node input from ${ws.map((w) => `"${w}"`).join(" or ")}`,
                );
            }
            const fields = ref.kind === "column" ? [ref.field] : ref.kind === "columns" ? ref.fields : [];
            for (const f of fields) {
                if (typeof f !== "string") continue;
                const made = producer.get(`${ds}\0${f}`);
                if (made && !reach.has(made)) {
                    throw new Error(
                        `Computed node "${n.id}" reads "${ds}.${f}" (input "${port}"), made by "${made}", without a node input from it`,
                    );
                }
            }
        }
    }
}

/**
 * Read a project's computed graph, refusing one written by a newer MDV rather than misreading it.
 * The version is checked before the shape, so a newer graph is reported as newer, not invalid.
 */
export function parseComputedGraph(json: unknown): ComputedGraphParse {
    const head = z.object({ schemaVersion: z.number().int() }).safeParse(json);
    if (head.success && head.data.schemaVersion > COMPUTED_GRAPH_SCHEMA_VERSION) {
        return { ok: false, reason: "newer", schemaVersion: head.data.schemaVersion };
    }
    const parsed = StoredComputedGraphSchema.safeParse(json);
    if (!parsed.success) return { ok: false, reason: "invalid", error: parsed.error };
    try {
        evaluationOrder(parsed.data.nodes); // missing nodes and cycles
        const derived = derivedDataSources(parsed.data.nodes);
        checkReads(parsed.data.nodes);
        checkPartitions(parsed.data.nodes);
        return { ok: true, graph: parsed.data, derived };
    } catch (e) {
        return { ok: false, reason: "invalid", error: e instanceof Error ? e : new Error(String(e)) };
    }
}

/** A chart's reference to computed columns on a stored datasource: a binding, not a copy. */
export const ComputedColumnsRefSchema = z.object({
    type: z.literal("ComputedColumns"),
    node: z.string(),
    outputs: z.array(z.string()).optional(),
});

/** The field-spec union once computed columns join it (not yet wired into `FieldSpecSchema`). */
export const FieldSpecWithComputedSchema = z.union([FieldSpecSchema, ComputedColumnsRefSchema]);

/**
 * Field name of a computed column, for legacy charts that still take strings. Legacy-only: new
 * code receives column objects from the data context and should not build or parse these names.
 */
export function computedFieldName(node: string, output: string) {
    // Encoded, so `("a:b", "c")` and `("a", "b:c")` stay distinct.
    return `computed:${encodeURIComponent(node)}:${encodeURIComponent(output)}`;
}

function nodeInputs(spec: ComputedNodeSpec) {
    return Object.values(spec.inputs).flatMap((ref) => (ref.kind === "node" ? [ref.node] : []));
}

/** Nodes in evaluation order (inputs first). Throws on a missing node or a cycle. */
export function evaluationOrder(nodes: readonly ComputedNodeSpec[]): ComputedNodeSpec[] {
    const byId = new Map(nodes.map((n) => [n.id, n]));
    if (byId.size !== nodes.length) throw new Error("Computed nodes: duplicate id");
    const order: ComputedNodeSpec[] = [];
    const state = new Map<string, "visiting" | "done">();
    const visit = (id: string, from: string) => {
        const node = byId.get(id);
        if (!node) throw new Error(`Computed node "${from}" reads missing node "${id}"`);
        const s = state.get(id);
        if (s === "done") return;
        if (s === "visiting") throw new Error(`Computed nodes: cycle through "${id}"`);
        state.set(id, "visiting");
        for (const dep of nodeInputs(node)) visit(dep, id);
        state.set(id, "done");
        order.push(node);
    };
    for (const n of nodes) visit(n.id, n.id);
    return order;
}

export type NodeKey = {
    /** Fixed-size digest of `recipe`: what caches and materialised results compare. */
    key: string;
    /** Readable: op, params and input keys, with upstream nodes by their `key`. For the provenance panel. */
    recipe: string;
};

/**
 * Content key of every node: op, version, params and its inputs' keys — intraspatial's memo rule.
 * `sourceKey` gives the key of a non-node input (a column's version, a filter's generation, a
 * source-store path); a node input's key is that node's key, so a change propagates downstream.
 * A recipe embeds upstream nodes by digest, not by their whole recipe, so its size does not grow
 * with the depth of the graph.
 */
export function contentKeys(
    nodes: readonly ComputedNodeSpec[],
    sourceKey: (ref: Exclude<InputRef, { kind: "node" }>, node: ComputedNodeSpec) => string,
): Map<string, NodeKey> {
    const keys = new Map<string, NodeKey>();
    for (const node of evaluationOrder(nodes)) {
        const inputs: Record<string, string> = {};
        for (const [port, ref] of Object.entries(node.inputs)) {
            if (ref.kind === "node") {
                const k = keys.get(ref.node)?.key;
                if (k === undefined) throw new Error(`Computed node "${node.id}": "${ref.node}" has no key`);
                inputs[port] = ref.port ? `${k}#${ref.port}` : k;
            } else {
                inputs[port] = sourceKey(ref, node);
            }
        }
        keys.set(node.id, nodeKey(node, inputs));
    }
    return keys;
}

/**
 * One node's key from its inputs' keys, by port. A partitioned node's run for one sample names
 * the sample, which its op may read (`RunContext.sample`) beyond what its inputs hold.
 */
export function nodeKey(
    node: Pick<ComputedNodeSpec, "op" | "opVersion"> & { params: unknown },
    inputs: Record<string, string>,
    sample?: string,
): NodeKey {
    const recipe = stableJSON({
        op: `${node.op}@${node.opVersion}`,
        params: node.params,
        inputs,
        ...(sample !== undefined ? { sample } : {}),
    });
    return { key: digest(recipe), recipe };
}
