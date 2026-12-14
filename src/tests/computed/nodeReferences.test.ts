import { describe, expect, test } from "vitest";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { computedFieldName } from "@/computed/computedSpec";
import { referencedNodes, unusedNodes, type ViewLike } from "@/computed/nodeReferences";

/** `id` reads `from` (if given) and, with `table`, writes that derived table. */
const node = (id: string, from?: string, table?: string): ComputedNodeSpec => ({
    id,
    op: "x",
    opVersion: 1,
    inputs: from ? { in: { kind: "node", node: from } } : {},
    params: {},
    output: table
        ? { kind: "datasource", name: table, key: "k", columns: [{ field: "k", datatype: "unique" }] }
        : { kind: "value", type: "x" },
});

/** A view with one spatial chart whose stack holds a computed layer for each of `layers`. */
const view = (layers: string[], panes: string[] = ["cells"]): ViewLike => ({
    dataSources: Object.fromEntries(panes.map((p) => [p, {}])),
    initialCharts: {
        cells: [
            {
                id: "c1",
                renderStack: {
                    entries: [
                        {
                            kind: "group",
                            id: "g",
                            children: layers.map((n) => ({
                                kind: "host",
                                id: `computed:${n}`,
                                source: { hostLayerId: `computed:${n}` },
                            })),
                        },
                    ],
                },
            },
        ],
    },
});

describe("which computed nodes are in use", () => {
    test("a layer in any view, nested in a group, keeps its node and what it reads", () => {
        const nodes = [node("grid"), node("stats", "grid"), node("other")];
        expect(referencedNodes(nodes, [view([]), view(["stats"])])).toEqual(new Set(["stats", "grid"]));
    });

    test("a pane showing a node's table keeps it", () => {
        const nodes = [node("grid", undefined, "patches")];
        expect(referencedNodes(nodes, [view([], ["cells", "patches"])])).toEqual(new Set(["grid"]));
    });

    test("a legacy computed field name keeps its node", () => {
        const nodes = [node("a:b")];
        const v: ViewLike = { initialCharts: { cells: [{ param: [computedFieldName("a:b", "out")] }] } };
        expect(referencedNodes(nodes, [v])).toEqual(new Set(["a:b"]));
    });
});

describe("unused nodes, after a layer goes", () => {
    test("the layer's node and what only it read, downstream first", () => {
        const nodes = [node("grid"), node("stats", "grid"), node("screen", "stats")];
        expect(unusedNodes(nodes, ["screen"], [view([])])).toEqual(["screen", "stats", "grid"]);
    });

    test("a node another view still draws stays, with what it reads", () => {
        const nodes = [node("grid"), node("stats", "grid")];
        expect(unusedNodes(nodes, ["stats"], [view([]), view(["stats"])])).toEqual([]);
    });

    test("an upstream node another node still reads stays", () => {
        const nodes = [node("grid"), node("a", "grid"), node("b", "grid")];
        expect(unusedNodes(nodes, ["a"], [view(["b"])])).toEqual(["a"]);
    });

    test("what a kept node reads stays, all the way upstream", () => {
        // a → b → c, and x (drawn elsewhere) also reads b
        const nodes = [node("c"), node("b", "c"), node("a", "b"), node("x", "b")];
        expect(unusedNodes(nodes, ["a"], [view(["x"])])).toEqual(["a"]);
    });

    test("only what the removal reaches is offered: other unused nodes are left alone", () => {
        const nodes = [node("grid"), node("fresh")];
        expect(unusedNodes(nodes, ["grid"], [view([])])).toEqual(["grid"]);
    });

    test("what reads the layer's node goes with it, unless a view keeps it", () => {
        const nodes = [
            node("grid", undefined, "patches"),
            node("stats", "grid", "patches"),
            node("screen", "stats", "screen"),
        ];
        expect(unusedNodes(nodes, ["grid"], [view([])])).toEqual(["screen", "stats", "grid"]);
        // a pane showing the screen's table keeps the screen, and so what it reads
        expect(unusedNodes(nodes, ["grid"], [view([], ["cells", "screen"])])).toEqual([]);
    });
});
