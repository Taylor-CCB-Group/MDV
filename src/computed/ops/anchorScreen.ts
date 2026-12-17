import { z } from "zod";
import type { ColumnSpec, ComputedNodeSpec, Partition } from "@/computed/computedSpec";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { nodeInput, type ResolvedInputs, rowsInput } from "@/computed/inputs";
import { defineOp, type RunContext } from "@/computed/ops";
import { typedArrayBytes } from "@/computed/resultCache";
import { runInWorker } from "@/computed/runInWorker";
import type { AnchorScreenRequest, AnchorScreenResponse } from "./anchorScreenCompute";

export const AnchorScreenParamsSchema = z.object({
    /**
     * The feature columns, read from the `table` edge's result. A column group as a param until
     * port groups land (xinaesthete/intraspatial#98), when it becomes a port of the edge.
     */
    features: z.array(z.string()).meta({ label: "Features", widget: "columns" }),
    /** The table's key column, which every edge's result carries: rows are matched on it. */
    regionKey: z
        .string()
        .default("patch_id")
        .meta({ label: "Region key", tags: ["wiring"] }),
    /** Anchor shuffles per sample; 0 gives ρ only. SIMBA's default is 999. */
    permutations: z
        .number()
        .int()
        .nonnegative()
        .max(100_000)
        .default(999)
        .meta({ label: "Shuffles per sample", help: "0 gives ρ only; SIMBA uses 999" }),
    /** Fewest regions with both values finite for a ρ. */
    minFinite: z
        .number()
        .int()
        .min(2)
        .default(3)
        .meta({ label: "Fewest finite pairs", help: "Patches with both values finite, for a ρ" }),
    seed: z.number().int().default(0).meta({ label: "Shuffle seed" }),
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
const numbers = (v: ArrayLike<number | string>) => Float64Array.from(v, toNumber);

type Values = ArrayLike<number> | readonly string[];

/** The table an edge's node returned. */
function edgeTable(inputs: ResolvedInputs, port: string): { table: DerivedTable; column?: string } {
    const input = nodeInput(inputs, port);
    if (!isDerivedTable(input.value)) throw new Error(`Anchor screen: the ${port} input's node did not return a table`);
    return { table: input.value, column: input.port };
}

function columnOf(table: DerivedTable, field: string, what: string): Values {
    const values = table.columns[field];
    if (!values) throw new Error(`Anchor screen: the ${what} column "${field}" is not in its node's result`);
    return values;
}

/**
 * The column a port edge names, one value per row of the screened table (whose keys are `keys`),
 * matched on `key`: a row the edge's node has no value for is blank, which reads as missing.
 */
function portValues(inputs: ResolvedInputs, port: string, key: string, keys: Values): ArrayLike<number | string> {
    const { table, column } = edgeTable(inputs, port);
    if (!column) throw new Error(`Anchor screen: the ${port} input names no column`);
    const values = columnOf(table, column, port);
    const theirs = columnOf(table, key, `${port} key`);
    // the usual case: the same rows in the same order (writers of one derived table)
    let aligned = theirs.length === keys.length;
    for (let i = 0; aligned && i < keys.length; i++) aligned = theirs[i] === keys[i];
    if (aligned) return values;
    const rowOf = new Map<number | string, number>();
    for (let i = 0; i < theirs.length; i++) rowOf.set(theirs[i], i);
    return Array.from({ length: keys.length }, (_, i) => {
        const row = rowOf.get(keys[i]);
        return row === undefined ? "" : values[row];
    });
}

/**
 * The regions to screen: those `rows` selects (by key, or by index for a selection made by
 * position), or every region.
 */
function selectedRegions(inputs: ResolvedInputs, keys: Values): number[] {
    const all = Array.from({ length: keys.length }, (_, i) => i);
    if (!inputs.rows) return all;
    const rows = rowsInput(inputs, "rows");
    if (rows.all) return all;
    if (rows.keys) {
        const selected = rows.keys;
        return all.filter((i) => selected.has(String(keys[i])));
    }
    const indices = rows.indices ?? new Uint32Array(0);
    return Array.from(indices).filter((i) => i < keys.length);
}

/**
 * The worker request from the resolved inputs: the `table` edge's rows, with the features read
 * from it and the anchor and samples from their port edges, restricted to the selected regions.
 */
export function anchorScreenRequest(inputs: ResolvedInputs, params: AnchorScreenParams): AnchorScreenRequest {
    const { table } = edgeTable(inputs, "table");
    const key = params.regionKey;
    const keys = table.columns[key];
    if (!keys) throw new Error(`Anchor screen: the table has no key "${key}"`);
    const anchor = portValues(inputs, "anchor", key, keys);
    const samples = inputs.samples ? portValues(inputs, "samples", key, keys) : undefined;
    const features = params.features.map((f) => ({ name: f, values: columnOf(table, f, "feature") }));
    const regions = selectedRegions(inputs, keys);
    const pick = (v: Float64Array) => Float64Array.from(regions, (i) => v[i]);
    return {
        anchor: pick(numbers(anchor)),
        features: features.map((c) => ({ name: c.name, values: pick(numbers(c.values)) })),
        samples: samples ? regions.map((i) => String(samples[i] ?? "")) : undefined,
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
 * Inputs are edges to the nodes that make what it reads: `table` (its result holds the `features`
 * param's columns and gives the regions), `anchor` and optionally `samples` (each a port naming
 * a column of its node's result), and optionally `rows`, a host ref (`"filtered"` follows the
 * derived table's filter). Rows are matched across edges on `regionKey`.
 */
export const anchorScreenOp = defineOp<typeof AnchorScreenParamsSchema, AnchorScreenResponse>(
    {
        name: "anchorScreen",
        version: 2,
        label: "Anchor screen",
        describe:
            "Spearman correlation of an anchor column with each feature column, per sample, with a permutation test.",
        category: "Statistics",
        help: {
            detail: "SIMBA's continuous-anchor screen. Within each sample, ranks the regions by the anchor and by each feature, and gives Spearman's ρ over the regions where both are finite (at least `minFinite` of them). The p-value is two-sided, from shuffling the anchor within the sample `permutations` times (seeded, so a run repeats); 0 permutations gives ρ only. The result is a long table, one row per sample and feature, with ρ, |ρ|, p, the number of regions used, and why a row was skipped.",
            math: "p = \\frac{1 + \\#\\{\\,b : |\\rho_b| \\ge |\\rho|\\,\\}}{B + 1}",
        },
        inputs: [
            {
                name: "table",
                kind: "table",
                label: "Table",
                describe: "The node whose table holds the feature columns, and gives the regions.",
            },
            {
                name: "anchor",
                kind: "column",
                label: "Anchor",
                describe: "The column every feature is correlated with.",
            },
            {
                name: "samples",
                kind: "column",
                label: "Samples",
                describe: "Each region's sample; without it, all regions are one sample.",
                optional: true,
            },
            {
                name: "rows",
                kind: "rows",
                label: "Rows",
                describe: "Which regions to screen; following the table's filter rescreens as it changes.",
                optional: true,
            },
        ],
        outputs: [{ name: "screen", kind: "table", label: "Screen", describe: "One row per sample and feature." }],
        params: AnchorScreenParamsSchema,
    },
    {
        // within one sample's patches (pooling samples is a node with no partition: not yet)
        perSample: true,
        sizeOf: (r) => typedArrayBytes(r.columns) + r.size * 96,
        run: {
            worker: (ctx: RunContext, inputs, params) =>
                runInWorker("anchorScreen", anchorScreenRequest(inputs, params), ctx.signal),
        },
    },
);

/** A column of a node's result: what a port edge reads. */
export type NodeColumn = { node: string; field: string };

export type AnchorScreenNodeOptions = {
    id: string;
    /** The derived table screened, and its key. */
    table: string;
    key: string;
    /** The node whose result holds the features (and gives the regions). */
    tableNode: string;
    /** The screen table's name. */
    name: string;
    anchor: NodeColumn;
    features: string[];
    samples?: NodeColumn;
    /** Screen the regions the table's filter passes, following it. Default: every region. */
    filtered?: boolean;
    permutations?: number;
    seed?: number;
    minFinite?: number;
    /** The table node's partition: each sample's patches are screened on their own. */
    partition?: Partition;
};

const portEdge = (c: NodeColumn) => ({ kind: "node" as const, node: c.node, port: c.field });

/** An anchor-screen node over a derived table, reading its columns through edges. */
export function anchorScreenNodeSpec(o: AnchorScreenNodeOptions): ComputedNodeSpec {
    return {
        id: o.id,
        label: `Anchor screen of ${o.anchor.field}`,
        op: anchorScreenOp.name,
        opVersion: anchorScreenOp.version,
        inputs: {
            table: { kind: "node", node: o.tableNode },
            anchor: portEdge(o.anchor),
            ...(o.samples ? { samples: portEdge(o.samples) } : {}),
            ...(o.filtered ? { rows: { kind: "rows", datasource: o.table, rows: "filtered" } } : {}),
        },
        params: {
            features: o.features,
            regionKey: o.key,
            permutations: o.permutations ?? 999,
            minFinite: o.minFinite ?? 3,
            seed: o.seed ?? 0,
        },
        output: { kind: "datasource", name: o.name, key: "row", columns: SCREEN_COLUMNS },
        ...(o.filtered ? { live: { filters: "follow" } } : {}),
        ...(o.partition ? { partition: o.partition } : {}),
    };
}
