import type { z } from "zod";
import { type ComputedNodeSpec, outputTable } from "./computedSpec";
import type { ComputedGraphRuntime } from "./graphRuntime";
import { AnchorScreenParamsSchema } from "./ops/anchorScreen";
import { ZonalStatsParamsSchema, zonalStatsOutput } from "./ops/zonalStats";

/**
 * How a node's output (and default label) follows its params, by the node's `op`: only ops whose
 * outputs depend on their params have one. Each function sits beside its op; the op descriptor's
 * `deriveOutputs` replaces them (D2).
 */
type OutputFn = (spec: ComputedNodeSpec, params: unknown) => Pick<ComputedNodeSpec, "output" | "label">;

/** An output function over params its op's schema has already accepted. */
const over =
    <P>(schema: z.ZodType<P>, fn: (spec: ComputedNodeSpec, params: P) => Pick<ComputedNodeSpec, "output" | "label">) =>
    (spec: ComputedNodeSpec, params: unknown) =>
        fn(spec, schema.parse(params));

const OUTPUT_FNS: Record<string, OutputFn> = {
    zonalStats: over(ZonalStatsParamsSchema, zonalStatsOutput),
};

/**
 * The columns a node's params name in the result of one of its node edges, by the node's `op`:
 * the graph checks the columns port edges read, but not these. (MDV's until port groups make
 * them ports, xinaesthete/intraspatial#98.)
 */
const PARAM_COLUMN_READS: Record<string, (spec: ComputedNodeSpec) => { input: string; fields: readonly string[] }> = {
    anchorScreen: (spec) => ({
        input: "table",
        fields: AnchorScreenParamsSchema.safeParse(spec.params).data?.features ?? [],
    }),
};

const fieldsOf = (spec: ComputedNodeSpec) => new Set(outputTable(spec)?.columns.map((c) => c.field));

/** Why replacing node `before` by `after` breaks a node whose params name a column it drops. */
function droppedParamColumns(
    runtime: ComputedGraphRuntime,
    before: ComputedNodeSpec,
    after: ComputedNodeSpec,
): string | undefined {
    const kept = fieldsOf(after);
    const dropped = [...fieldsOf(before)].filter((f) => !kept.has(f));
    if (!dropped.length) return undefined;
    for (const n of runtime.graph.nodes) {
        const reads = PARAM_COLUMN_READS[n.op]?.(n);
        const edge = reads && n.inputs[reads.input];
        if (edge?.kind !== "node" || edge.node !== before.id) continue;
        const used = reads.fields.filter((f) => dropped.includes(f));
        if (used.length) return `${n.label ?? n.id} reads ${used.join(", ")}: change it first`;
    }
    return undefined;
}

export type NodeEditResult = { ok: true } | { ok: false; error: string };

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/**
 * Why node `id` can't have its params edited here, or undefined if it can: its op must be one
 * this MDV has, at the version the node was saved with.
 */
export function nodeEditRefusal(runtime: ComputedGraphRuntime, id: string): string | undefined {
    const spec = runtime.spec(id);
    if (!spec) return `No computed node "${id}"`;
    const op = runtime.opOf(id);
    if (!op) return `This MDV has no op "${spec.op}"`;
    if (op.version !== spec.opVersion) {
        return `Saved with version ${spec.opVersion} of ${spec.op}; this MDV runs version ${op.version}`;
    }
    return undefined;
}

/**
 * Merge `params` into node `id`'s params, as the graph view's inspector edits them. The op's
 * schema checks them, its output function (if it has one) rewrites the node's output, and the
 * graph checks the result, refusing, say, to drop a column another node reads through a port
 * edge or names in its params. A refused edit changes nothing and says why. Edits are saved with the view.
 */
export function editNodeParams(
    runtime: ComputedGraphRuntime,
    id: string,
    params: Record<string, unknown>,
): NodeEditResult {
    const refusal = nodeEditRefusal(runtime, id);
    const spec = runtime.spec(id);
    const op = runtime.opOf(id);
    if (refusal || !spec || !op) return { ok: false, error: refusal ?? `No computed node "${id}"` };
    // a param edited to undefined is left out again, so the op's default or its own rule applies
    const next = Object.fromEntries(Object.entries({ ...spec.params, ...params }).filter(([, v]) => v !== undefined));
    const parsed = op.params.safeParse(next);
    if (!parsed.success) {
        const issues = parsed.error.issues.map((i) =>
            i.path.length ? `${i.path.join(".")}: ${i.message}` : i.message,
        );
        return { ok: false, error: issues.join("; ") };
    }
    try {
        const output = OUTPUT_FNS[spec.op];
        // stored as edited, not as parsed: defaults the node left out stay out
        const edited: ComputedNodeSpec = { ...spec, params: next };
        const replacement = output ? { ...edited, ...output(spec, next) } : edited;
        const broken = droppedParamColumns(runtime, spec, replacement);
        if (broken) return { ok: false, error: broken };
        runtime.replaceNode(replacement);
        return { ok: true };
    } catch (e) {
        return { ok: false, error: message(e) };
    }
}
