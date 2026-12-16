import { describe, expect, it } from "vitest";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedNodeSpec,
    ComputedNodeSpecSchema,
    computedFieldName,
    contentKeys,
    evaluationOrder,
    FieldSpecWithComputedSchema,
    type InputRef,
    parseComputedGraph,
} from "@/computed/computedSpec";

/** A raster ref as earlier MDVs saved them: still parsed. */
const raster = (element: string, channel: string | number): InputRef => ({
    kind: "raster",
    region: "Leap034",
    element,
    channel,
});
/** The worked example in docs/design/computed-columns.md, abridged to one image and two channels. */
const workedExample: unknown[] = [
    {
        id: "screen",
        op: "anchorScreen",
        opVersion: 1,
        inputs: {
            table: { kind: "node", node: "patch_stats" },
            anchor: { kind: "column", datasource: "collagen_patches", field: "imc_collagen_i_median" },
            features: { kind: "columns", datasource: "collagen_patches", fields: ["imc_sma_median"] },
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
        opVersion: 2,
        inputs: {
            regions: { kind: "node", node: "patches" },
            imc: { kind: "image", region: "Leap034", element: "imc" },
            imc_roi_labels: { kind: "image", region: "Leap034", element: "imc_roi_labels" },
        },
        params: {
            images: { imc: { channels: ["Collagen I", "SMA"], acquiredArea: true, mask: "imc_roi_labels" } },
            level: 0,
            stats: ["median"],
            exact: true,
        },
        output: {
            kind: "datasource",
            name: "collagen_patches",
            key: "patch_id",
            columns: [
                { field: "imc_collagen_i_median", datatype: "double" },
                { field: "imc_sma_median", datatype: "double" },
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

describe("the project's computed graph", () => {
    const graph = { schemaVersion: 1, nodes: workedExample };
    const invalid = (nodes: unknown[]) => {
        const r = parseComputedGraph({ schemaVersion: 1, nodes });
        return r.ok ? "" : r.reason === "invalid" ? r.error.message : r.reason;
    };
    const edit = (id: string, change: (n: ComputedNodeSpec) => ComputedNodeSpec) =>
        parse(workedExample).map((n) => (n.id === id ? change(n) : n));

    it("parse at the current schema version, and assemble derived datasources from their nodes", () => {
        const r = parseComputedGraph(graph);
        if (!r.ok) throw new Error(r.reason);
        expect([...r.derived.keys()]).toEqual(["collagen_screen", "collagen_patches"]);
        const patches = r.derived.get("collagen_patches");
        expect(patches?.key).toBe("patch_id");
        expect(patches?.nodes).toEqual(["patch_stats", "patches"]);
        expect(patches?.columns.find((c) => c.field === "sample")?.node).toBe("patches");
    });

    it("treat an element's table as a derived datasource, joined with others on its key", () => {
        const asElement = edit("patches", (n) => {
            if (n.output.kind !== "datasource") throw new Error("expected a datasource output");
            const { name, key, columns } = n.output;
            return {
                ...n,
                output: {
                    kind: "element",
                    elementType: "shapes",
                    name: "collagen_patch_grid",
                    coordinates: { datasource: "cells" },
                    table: { name, key, columns },
                },
            };
        });
        const r = parseComputedGraph({ schemaVersion: 1, nodes: asElement });
        if (!r.ok) throw new Error(r.reason === "invalid" ? r.error.message : r.reason);
        expect(r.derived.get("collagen_patches")?.nodes).toEqual(["patch_stats", "patches"]);
        expect(r.derived.get("collagen_patches")?.columns.find((c) => c.field === "sample")?.node).toBe("patches");
    });

    it("refuse a newer schema version without reading its shape", () => {
        const newer = { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION + 1, nodes: "not yet invented" };
        expect(parseComputedGraph(newer)).toEqual({
            ok: false,
            reason: "newer",
            schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION + 1,
        });
    });

    it("report a broken graph as invalid rather than throwing", () => {
        expect(invalid(workedExample.slice(0, 2))).toMatch(/missing node "patches"/);
        expect(parseComputedGraph({ nodes: workedExample })).toMatchObject({ ok: false, reason: "invalid" });
    });

    it("refuse a computed column named without a node input from its producer", () => {
        const { table, ...withoutEdge } = parse(workedExample)[0].inputs;
        const nodes = edit("screen", (n) => ({ ...n, inputs: withoutEdge }));
        expect(table).toBeDefined();
        expect(invalid(nodes)).toMatch(/derived datasource "collagen_patches"/);
    });

    it("refuse a read of a derived table without an edge to the node that makes its rows", () => {
        const tags = {
            id: "tags",
            op: "tagPatches",
            opVersion: 1,
            inputs: {},
            params: {},
            output: {
                kind: "datasource",
                name: "collagen_patches",
                key: "patch_id",
                columns: [{ field: "tag", datatype: "text" }],
            },
        };
        const reader = {
            id: "use_tag",
            op: "count",
            opVersion: 1,
            inputs: {
                from: { kind: "node", node: "tags" },
                tag: { kind: "column", datasource: "collagen_patches", field: "tag" },
            },
            params: {},
            output: { kind: "columns", datasource: "cells", columns: [{ field: "tagged", datatype: "integer" }] },
        };
        expect(invalid([...workedExample, tags, reader])).toMatch(
            /without a node input from "patches", which makes its rows/,
        );
        const viaBase = { ...reader, inputs: { ...reader.inputs, rows: { kind: "node", node: "patches" } } };
        expect(invalid([...workedExample, tags, viaBase])).toBe("");
    });

    it("refuse a computed column on a stored datasource named without an edge", () => {
        const distance = {
            id: "fibre_distance",
            op: "distanceTo",
            opVersion: 1,
            inputs: { cells: { kind: "columns", datasource: "cells", fields: ["x", "y"] } },
            params: {},
            output: { kind: "columns", datasource: "cells", columns: [{ field: "distance", datatype: "double" }] },
        };
        const reader = {
            ...distance,
            id: "near",
            op: "threshold",
            inputs: { d: { kind: "column", datasource: "cells", field: "distance" } },
            output: { kind: "columns", datasource: "cells", columns: [{ field: "near", datatype: "integer" }] },
        };
        expect(invalid([distance, reader])).toMatch(/"cells.distance".*made by "fibre_distance"/);
        const viaPort = { ...reader, inputs: { d: { kind: "node", node: "fibre_distance", port: "distance" } } };
        expect(invalid([distance, viaPort])).toBe("");
        expect(invalid([distance, { ...viaPort, inputs: { d: { ...viaPort.inputs.d, port: "nope" } } }])).toMatch(
            /port "nope"/,
        );
    });

    it("refuse nodes that disagree on a derived datasource's key or both make a column", () => {
        const rekeyed = edit("patch_stats", (n) =>
            n.output.kind === "datasource" ? { ...n, output: { ...n.output, key: "row" } } : n,
        );
        expect(invalid(rekeyed)).toMatch(/keys on/);
        const clash = edit("patch_stats", (n) =>
            n.output.kind === "datasource"
                ? { ...n, output: { ...n.output, columns: [{ field: "sample", datatype: "text" as const }] } }
                : n,
        );
        expect(invalid(clash)).toMatch(/made by both/);
    });

    it("keep computed-column refs out of node inputs", () => {
        const node = parse(workedExample)[0];
        const ref = { type: "ComputedColumns", node: "patch_stats" };
        const bad = { ...node, inputs: { ...node.inputs, anchor: { kind: "column", datasource: "x", field: ref } } };
        expect(ComputedNodeSpecSchema.safeParse(bad).success).toBe(false);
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
