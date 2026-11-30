import { describe, expect, it } from "vitest";
import {
    type ComputedNodeSpec,
    ComputedNodeSpecSchema,
    computedFieldName,
    contentKeys,
    DERIVED_DATASOURCE_SCHEMA_VERSION,
    evaluationOrder,
    FieldSpecWithComputedSchema,
    type InputRef,
    parseDerivedDataSource,
} from "@/computed/computedSpec";

/** The worked example in docs/design/computed-columns.md, abridged to two channels. */
const raster = (element: string, channel: string | number): InputRef => ({
    kind: "raster",
    region: "Leap034",
    element,
    channel,
});
const workedExample: unknown[] = [
    {
        id: "screen",
        op: "anchorScreen",
        opVersion: 1,
        inputs: {
            table: { kind: "node", node: "patch_stats" },
            anchor: { kind: "column", datasource: "collagen_patches", field: "imc_collagen_median" },
            features: { kind: "columns", datasource: "collagen_patches", fields: ["laicpmsi_cu_median"] },
            samples: { kind: "column", datasource: "collagen_patches", field: "sample" },
            patchRows: { kind: "rows", datasource: "collagen_patches", rows: "filtered" },
        },
        params: { permutations: 999, minFinite: 3, seed: 0 },
        output: {
            kind: "datasource",
            name: "collagen_screen",
            key: "row",
            columns: [
                { field: "sample", datatype: "text" },
                { field: "feature", datatype: "text" },
                { field: "rho", datatype: "double" },
                { field: "p", datatype: "double" },
            ],
        },
    },
    {
        id: "patch_stats",
        op: "zonalStats",
        opVersion: 1,
        inputs: {
            regions: { kind: "node", node: "patches" },
            imc_collagen: raster("imc", "Collagen I"),
            laicpmsi_cu: raster("laicpms", "Cu"),
            imc_roi_labels: raster("imc_roi_labels", 0),
        },
        params: { stats: ["median", "iqr"], exact: true, support: { imc_collagen: ["imc_roi_labels"] } },
        output: {
            kind: "datasource",
            name: "collagen_patches",
            key: "patch_id",
            columns: [
                { field: "imc_collagen_median", datatype: "double" },
                { field: "laicpmsi_cu_median", datatype: "double" },
            ],
        },
    },
    {
        id: "patches",
        op: "patchGrid",
        opVersion: 1,
        inputs: {
            footprint: raster("imc_roi_labels", 0),
            cells: { kind: "columns", datasource: "cells", fields: ["x", "y"] },
            cellRows: { kind: "rows", datasource: "cells", rows: "filtered" },
        },
        params: { size: 300, stride: 150, units: "um" },
        output: {
            kind: "datasource",
            name: "collagen_patches",
            key: "patch_id",
            columns: [
                { field: "patch_id", datatype: "unique" },
                { field: "sample", datatype: "text" },
            ],
        },
    },
];

const parse = (nodes: unknown[]) => nodes.map((n) => ComputedNodeSpecSchema.parse(n));

/** Sources key by identity; a filtered row set keys by its generation only when the node follows filters. */
function keysWith(nodes: ComputedNodeSpec[], generations: Record<string, number> = {}) {
    const keys = contentKeys(nodes, (ref, node) => {
        if (ref.kind === "rows" && ref.rows === "filtered")
            return node.live?.filters === "follow"
                ? `rows:${ref.datasource}:gen${generations[ref.datasource] ?? 1}`
                : "rows:snapshot";
        return JSON.stringify(ref);
    });
    return new Map([...keys].map(([id, k]) => [id, k.key]));
}

const following = (nodes: ComputedNodeSpec[], id: string) =>
    nodes.map((n) => (n.id === id ? { ...n, live: { filters: "follow" as const } } : n));

const withParams = (nodes: ComputedNodeSpec[], id: string, params: Record<string, unknown>) =>
    nodes.map((n) => (n.id === id ? { ...n, params: { ...n.params, ...params } } : n));

describe("computed node specs", () => {
    it("parse, and survive a JSON round trip unchanged", () => {
        const nodes = parse(workedExample);
        expect(parse(JSON.parse(JSON.stringify(nodes)))).toEqual(nodes);
    });

    it("reject an unknown input kind", () => {
        const bad = { ...parse(workedExample)[2], inputs: { footprint: { kind: "url", href: "x" } } };
        expect(ComputedNodeSpecSchema.safeParse(bad).success).toBe(false);
    });

    it("evaluate inputs first, and refuse missing nodes and cycles", () => {
        const nodes = parse(workedExample);
        expect(evaluationOrder(nodes).map((n) => n.id)).toEqual(["patches", "patch_stats", "screen"]);
        expect(() => evaluationOrder(nodes.filter((n) => n.id !== "patches"))).toThrow(/missing node "patches"/);
        const cyclic = nodes.map((n) =>
            n.id === "patches" ? { ...n, inputs: { ...n.inputs, loop: { kind: "node" as const, node: "screen" } } } : n,
        );
        expect(() => evaluationOrder(cyclic)).toThrow(/cycle/);
    });

    it("invalidate exactly the downstream nodes when a param changes", () => {
        const nodes = parse(workedExample);
        const before = keysWith(nodes);

        const resized = keysWith(withParams(nodes, "patches", { size: 150, stride: 75 }));
        for (const id of ["patches", "patch_stats", "screen"]) expect(resized.get(id)).not.toBe(before.get(id));

        const reshuffled = keysWith(withParams(nodes, "screen", { permutations: 99 }));
        expect(reshuffled.get("patches")).toBe(before.get("patches"));
        expect(reshuffled.get("patch_stats")).toBe(before.get("patch_stats"));
        expect(reshuffled.get("screen")).not.toBe(before.get("screen"));
    });

    it("key on param values, not their order", () => {
        const nodes = parse(workedExample);
        const reordered = nodes.map((n) => ({ ...n, params: Object.fromEntries(Object.entries(n.params).reverse()) }));
        expect(keysWith(reordered)).toEqual(keysWith(nodes));
    });

    it("follow a filter only when asked to", () => {
        const nodes = parse(workedExample);
        expect(keysWith(nodes, { cells: 2, collagen_patches: 2 })).toEqual(keysWith(nodes));
        const cellsFollowed = following(nodes, "patches");
        expect(keysWith(cellsFollowed, { cells: 2 }).get("screen")).not.toBe(keysWith(cellsFollowed).get("screen"));
    });

    it("rerun only the screen when brushed patches are followed", () => {
        const screenFollows = following(parse(workedExample), "screen");
        const before = keysWith(screenFollows);
        const brushed = keysWith(screenFollows, { collagen_patches: 2 });
        expect(brushed.get("patches")).toBe(before.get("patches"));
        expect(brushed.get("patch_stats")).toBe(before.get("patch_stats"));
        expect(brushed.get("screen")).not.toBe(before.get("screen"));
    });

    it("keep keys and recipes bounded along a deep chain", () => {
        const chain = Array.from({ length: 40 }, (_, i) =>
            ComputedNodeSpecSchema.parse({
                id: `n${i}`,
                op: "step",
                opVersion: 1,
                inputs: i === 0 ? {} : { prev: { kind: "node", node: `n${i - 1}` } },
                params: { i },
                output: { kind: "value", type: "x" },
            }),
        );
        const keys = contentKeys(chain, () => "");
        const last = keys.get("n39");
        expect(last?.key).toHaveLength(28);
        expect(last?.recipe.length).toBeLessThan(200);
        expect(last?.recipe).toContain(keys.get("n38")?.key);
    });
});

describe("derived datasources", () => {
    const entry = { schemaVersion: 1, name: "collagen_screen", nodes: workedExample };

    it("parse at the current schema version", () => {
        const r = parseDerivedDataSource(entry);
        expect(r.ok && r.value.nodes.map((n) => n.id)).toEqual(["screen", "patch_stats", "patches"]);
    });

    it("refuse a newer schema version without reading its shape", () => {
        const newer = { schemaVersion: DERIVED_DATASOURCE_SCHEMA_VERSION + 1, name: "x", nodes: "not yet invented" };
        expect(parseDerivedDataSource(newer)).toEqual({
            ok: false,
            reason: "newer",
            name: "x",
            schemaVersion: DERIVED_DATASOURCE_SCHEMA_VERSION + 1,
        });
    });

    it("report a broken graph as invalid rather than throwing", () => {
        const r = parseDerivedDataSource({ ...entry, nodes: workedExample.slice(0, 2) });
        expect(r.ok === false && r.reason === "invalid" && r.error.message).toMatch(/missing node "patches"/);
        expect(parseDerivedDataSource({ name: "no version", nodes: workedExample })).toMatchObject({
            ok: false,
            reason: "invalid",
        });
    });

    it("accept a query where a single column is expected", () => {
        const node = parse(workedExample)[0];
        const rowsAsCols = { type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 1 };
        const withQuery = {
            ...node,
            inputs: { ...node.inputs, anchor: { kind: "column", datasource: "cells", field: rowsAsCols } },
        };
        expect(ComputedNodeSpecSchema.parse(withQuery).inputs.anchor).toEqual({
            kind: "column",
            datasource: "cells",
            field: rowsAsCols,
        });
    });
});

describe("computed columns in chart config", () => {
    it("sit in the field-spec union beside names and rows-as-columns queries", () => {
        const specs = [
            "gene_count",
            { type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 5 },
            { type: "ComputedColumns", node: "fibre_distance", outputs: ["distance"] },
        ];
        for (const s of specs) expect(FieldSpecWithComputedSchema.parse(s)).toEqual(s);
        expect(FieldSpecWithComputedSchema.safeParse({ type: "ComputedColumns" }).success).toBe(false);
        expect(computedFieldName("fibre_distance", "distance")).toBe("computed:fibre_distance:distance");
        expect(computedFieldName("a:b", "c")).not.toBe(computedFieldName("a", "b:c"));
    });
});
