import { z } from "zod/v4";
import type { ColumnSpec, ComputedNodeSpec } from "@/computed/computedSpec";
import { columnsInput, type ResolvedInputs, rowsInput, valuesInput } from "@/computed/inputs";
import { defineOp, type RunContext } from "@/computed/ops";
import { typedArrayBytes } from "@/computed/resultCache";
import { runInWorker } from "@/computed/runInWorker";
import type { AnchorScreenRequest, AnchorScreenResponse } from "./anchorScreenCompute";

export const AnchorScreenParamsSchema = z.object({
    /** Anchor shuffles per sample; 0 gives ρ only. SIMBA's default is 999. */
    permutations: z.number().int().nonnegative().max(100_000).default(999),
    /** Fewest regions with both values finite for a ρ. */
    minFinite: z.number().int().min(2).default(3),
    seed: z.number().int().default(0),
});
export type AnchorScreenParams = z.infer<typeof AnchorScreenParamsSchema>;

/** The screen table's columns, in order. `row` (`<sample>|<feature>`, see `screenRowKey`) is its key. */
export const SCREEN_COLUMNS: ColumnSpec[] = [
    { field: "row", datatype: "unique" },
    { field: "sample", datatype: "text" },
    { field: "feature", datatype: "text" },
    { field: "rho", datatype: "double" },
    { field: "abs_rho", datatype: "double" },
    { field: "p", datatype: "double" },
    { field: "n_finite", datatype: "integer" },
    { field: "skip", datatype: "text" },
];

/** A text value as a number: a blank (a missing value) is NaN, not 0. */
const toNumber = (x: number | string) => (typeof x === "string" && x.trim() === "" ? Number.NaN : Number(x));
const numbers = (v: ArrayLike<number> | readonly string[]) => Float64Array.from(v, toNumber);

/**
 * The regions to screen: those `rows` selects (by key on a derived table, by index on a stored
 * one), or every region.
 */
function selectedRegions(inputs: ResolvedInputs, size: number, rowKeys: readonly string[] | undefined): number[] {
    const all = Array.from({ length: size }, (_, i) => i);
    if (!inputs.rows) return all;
    const rows = rowsInput(inputs, "rows");
    if (rows.all) return all;
    if (rows.keys) {
        if (!rowKeys) throw new Error("Anchor screen: rows are selected by key, but the table has no keys");
        const keys = rows.keys;
        return all.filter((i) => keys.has(rowKeys[i]));
    }
    const indices = rows.indices ?? new Uint32Array(0);
    return Array.from(indices).filter((i) => i < size);
}

/** The worker request from the resolved inputs: every column restricted to the selected regions. */
export function anchorScreenRequest(inputs: ResolvedInputs, params: AnchorScreenParams): AnchorScreenRequest {
    const anchor = valuesInput(inputs, "anchor");
    const features = columnsInput(inputs, "features");
    const samples = inputs.samples ? valuesInput(inputs, "samples").values : undefined;
    const size = anchor.values.length;
    for (const [what, n] of [
        ["features", features.size],
        ["samples", samples?.length ?? size],
    ] as const) {
        if (n !== size) throw new Error(`Anchor screen: the ${what} have ${n} rows, the anchor ${size}`);
    }
    const regions = selectedRegions(inputs, size, anchor.rowKeys);
    const pick = (v: Float64Array) => Float64Array.from(regions, (i) => v[i]);
    return {
        anchor: pick(numbers(anchor.values)),
        features: features.columns.map((c) => ({ name: c.field, values: pick(numbers(c.values)) })),
        samples: samples ? regions.map((i) => String(samples[i])) : undefined,
        permutations: params.permutations,
        minFinite: params.minFinite,
        seed: params.seed,
    };
}

/**
 * SIMBA's continuous-anchor screen as a node: per sample, Spearman ρ of an anchor column against
 * each feature column over the regions, with a within-sample permutation null. Output: a long
 * table, one row per (sample, feature). CPU, in the compute worker; abort terminates it.
 *
 * Inputs: `anchor` (a column), `features` (columns), optionally `samples` (a column) and `rows`
 * (which regions; `"filtered"` follows the table's filter), and the edge to what makes them.
 */
export const anchorScreenOp = defineOp<AnchorScreenParams, AnchorScreenResponse>({
    id: "anchorScreen",
    version: 1,
    params: AnchorScreenParamsSchema,
    sizeOf: (r) => typedArrayBytes(r.columns) + r.size * 96,
    run: {
        worker: (ctx: RunContext, inputs, params) =>
            runInWorker("anchorScreen", anchorScreenRequest(inputs, params), ctx.signal),
    },
});

export type AnchorScreenNodeOptions = {
    id: string;
    /** The derived table screened, the node whose columns it reads, and the screen table's name. */
    table: string;
    tableNode: string;
    name: string;
    anchor: string;
    features: string[];
    samples?: string;
    /** Screen the regions the table's filter passes, following it. Default: every region. */
    filtered?: boolean;
    permutations?: number;
    seed?: number;
    minFinite?: number;
};

/** An anchor-screen node over a derived table's columns. */
export function anchorScreenNodeSpec(o: AnchorScreenNodeOptions): ComputedNodeSpec {
    return {
        id: o.id,
        label: `Anchor screen of ${o.anchor}`,
        op: anchorScreenOp.id,
        opVersion: anchorScreenOp.version,
        inputs: {
            table: { kind: "node", node: o.tableNode },
            anchor: { kind: "column", datasource: o.table, field: o.anchor },
            features: { kind: "columns", datasource: o.table, fields: o.features },
            ...(o.samples ? { samples: { kind: "column", datasource: o.table, field: o.samples } } : {}),
            ...(o.filtered ? { rows: { kind: "rows", datasource: o.table, rows: "filtered" } } : {}),
        },
        params: { permutations: o.permutations ?? 999, minFinite: o.minFinite ?? 3, seed: o.seed ?? 0 },
        output: { kind: "datasource", name: o.name, key: "row", columns: SCREEN_COLUMNS },
        ...(o.filtered ? { live: { filters: "follow" } } : {}),
    };
}
