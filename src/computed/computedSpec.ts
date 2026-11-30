import { z } from "zod/v4";
import { DataTypeSchema, FieldSpecSchema } from "@/charts/schemas/ChartConfigSchema";

/**
 * Serialised form of computed columns and derived datasources: see
 * `docs/design/computed-columns.md`. Schemas only, with the two pure rules the design depends on
 * (evaluation order and content keys). Nothing here runs an op or is wired into chart config yet.
 *
 * The node shape follows intraspatial's serialised `GraphNode` (`{ id, op, params, inputs }`), so
 * the two can share a composer.
 */

const DomainSourceRefSchema = z.discriminatedUnion("kind", [
    z.object({ kind: z.literal("selection"), chartId: z.string() }),
    z.object({ kind: z.literal("gate"), gateId: z.string() }),
    z.object({ kind: z.literal("region"), region: z.string().optional() }),
]);

/** What a node reads. References only: a node never holds a copy of its inputs. */
export const InputRefSchema = z.discriminatedUnion("kind", [
    /** One column: a name, or a query that must resolve to exactly one column. */
    z.object({ kind: z.literal("column"), datasource: z.string(), field: FieldSpecSchema }),
    z.object({ kind: z.literal("columns"), datasource: z.string(), fields: z.array(FieldSpecSchema) }),
    z.object({
        kind: z.literal("rows"),
        datasource: z.string(),
        rows: z.union([z.literal("all"), z.literal("filtered"), z.object({ gate: z.string() })]),
    }),
    z.object({ kind: z.literal("domain"), ref: DomainSourceRefSchema }),
    z.object({
        kind: z.literal("raster"),
        region: z.string(),
        element: z.string(),
        channel: z.union([z.string(), z.number().int().nonnegative()]),
        level: z.number().int().nonnegative().optional(),
    }),
    z.object({ kind: z.literal("regions"), from: z.literal("shapes"), region: z.string(), element: z.string() }),
    /** Another node's output: the edges of the graph. */
    z.object({ kind: z.literal("node"), node: z.string(), port: z.string().optional() }),
]);
export type InputRef = z.infer<typeof InputRefSchema>;

export const ColumnSpecSchema = z.object({
    field: z.string(),
    name: z.string().optional(),
    datatype: DataTypeSchema,
});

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
]);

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
    /** `snapshot` (default): the row selection is captured, not followed. */
    live: z.object({ filters: z.enum(["snapshot", "follow"]) }).optional(),
    /** Set when the result was written to the project repository (ADR-0023). */
    materialised: z
        .object({ key: z.string(), at: z.string(), snapshot: z.string().optional(), library: z.string() })
        .optional(),
});
export type ComputedNodeSpec = z.infer<typeof ComputedNodeSpecSchema>;

/** Newest derived-datasource schema this runtime reads. Bump when the shape changes. */
export const DERIVED_DATASOURCE_SCHEMA_VERSION = 1;

/**
 * A derived datasource: kept in its own list beside the datasources list, which runtimes that
 * predate schema versions read entry by entry and would misread.
 */
export const DerivedDataSourceSchema = z.object({
    schemaVersion: z.number().int().positive(),
    name: z.string().min(1),
    /** This datasource's own node(s) and the upstream nodes they read. */
    nodes: z.array(ComputedNodeSpecSchema).min(1),
});
export type DerivedDataSource = z.infer<typeof DerivedDataSourceSchema>;

export type DerivedDataSourceParse =
    | { ok: true; value: DerivedDataSource }
    | { ok: false; reason: "newer"; name?: string; schemaVersion: number }
    | { ok: false; reason: "invalid"; name?: string; error: Error };

/**
 * Read a derived datasource entry, refusing one written by a newer MDV rather than misreading it.
 * The version is checked before the shape, so a newer entry is reported as newer, not invalid.
 */
export function parseDerivedDataSource(json: unknown): DerivedDataSourceParse {
    const head = z.object({ schemaVersion: z.number().int(), name: z.string().optional() }).safeParse(json);
    const name = head.success ? head.data.name : undefined;
    if (head.success && head.data.schemaVersion > DERIVED_DATASOURCE_SCHEMA_VERSION) {
        return { ok: false, reason: "newer", name, schemaVersion: head.data.schemaVersion };
    }
    const parsed = DerivedDataSourceSchema.safeParse(json);
    if (!parsed.success) return { ok: false, reason: "invalid", name, error: parsed.error };
    try {
        evaluationOrder(parsed.data.nodes); // missing nodes and cycles are invalid too
    } catch (e) {
        return { ok: false, reason: "invalid", name, error: e instanceof Error ? e : new Error(String(e)) };
    }
    return { ok: true, value: parsed.data };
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

/** JSON with object keys sorted, so equal values serialise equally. */
export function stableJSON(value: unknown): string {
    if (Array.isArray(value)) return `[${value.map(stableJSON).join(",")}]`;
    if (value && typeof value === "object") {
        const entries = Object.entries(value)
            .filter(([, v]) => v !== undefined)
            .sort(([a], [b]) => (a < b ? -1 : a > b ? 1 : 0));
        return `{${entries.map(([k, v]) => `${JSON.stringify(k)}:${stableJSON(v)}`).join(",")}}`;
    }
    return JSON.stringify(value);
}

/**
 * A short digest of a string: two seeded 53-bit hashes (cyrb53), so ~106 bits. Synchronous, unlike
 * WebCrypto, because keys are MobX-computed. A cache key, not a security boundary.
 */
export function digest(str: string): string {
    const h = (seed: number) => {
        let h1 = 0xdeadbeef ^ seed;
        let h2 = 0x41c6ce57 ^ seed;
        for (let i = 0; i < str.length; i++) {
            const c = str.charCodeAt(i);
            h1 = Math.imul(h1 ^ c, 2654435761);
            h2 = Math.imul(h2 ^ c, 1597334677);
        }
        h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
        h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
        return (4294967296 * (2097151 & h2) + (h1 >>> 0)).toString(16).padStart(14, "0");
    };
    return h(0) + h(0x9e3779b9);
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
        const recipe = stableJSON({ op: `${node.op}@${node.opVersion}`, params: node.params, inputs });
        keys.set(node.id, { key: digest(recipe), recipe });
    }
    return keys;
}
