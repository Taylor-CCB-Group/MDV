import { describe, expect, test } from "vitest";
import { type AnalysisOrigins, splitAnalyses } from "@/computed/analyses";
import type { ComputedNodeSpec, InputRef } from "@/computed/computedSpec";

/** A node that makes derived table `table` (or no table), reading `from` through `node` edges. */
function node(
    id: string,
    opts: { from?: string[]; table?: string; reads?: string; addsTo?: string } = {},
): ComputedNodeSpec {
    const inputs: Record<string, InputRef> = {};
    for (const [i, dep] of (opts.from ?? []).entries()) inputs[`in${i}`] = { kind: "node", node: dep };
    if (opts.reads) inputs.rows = { kind: "rows", datasource: opts.reads, rows: "all" };
    const output: ComputedNodeSpec["output"] = opts.addsTo
        ? { kind: "columns", datasource: opts.addsTo, columns: [{ field: `${id}_v`, datatype: "double" }] }
        : opts.table
          ? { kind: "datasource", name: opts.table, key: "k", columns: [{ field: "k", datatype: "integer" }] }
          : { kind: "value", type: "number" };
    return { id, op: "test", opVersion: 1, inputs, params: {}, output };
}

const none: AnalysisOrigins = { nodeAnalysis: new Map(), created: new Map() };

function origins(analyses: Record<string, { nodes: string[]; created: string }>): AnalysisOrigins {
    const nodeAnalysis = new Map<string, string>();
    const created = new Map<string, string>();
    for (const [id, a] of Object.entries(analyses)) {
        created.set(id, a.created);
        for (const n of a.nodes) nodeAnalysis.set(n, id);
    }
    return { nodeAnalysis, created };
}

function ids() {
    let n = 0;
    return () => `new${++n}`;
}

/** The split as `{ id: node ids }`, plus the deleted ids, for literal comparison. */
function split(nodes: ComputedNodeSpec[], from: AnalysisOrigins) {
    const result = splitAnalyses(nodes, from, ids());
    return {
        analyses: Object.fromEntries(result.analyses.map((a) => [a.id, a.nodes.map((n) => n.id).sort()])),
        deleted: [...result.deleted].sort(),
    };
}

describe("splitting the graph into analyses", () => {
    test("unconnected new nodes are separate new analyses", () => {
        expect(split([node("a"), node("b")], none)).toEqual({
            analyses: { new1: ["a"], new2: ["b"] },
            deleted: [],
        });
    });

    test("a node edge joins two nodes into one analysis", () => {
        expect(split([node("grid", { table: "patches" }), node("stats", { from: ["grid"] })], none)).toEqual({
            analyses: { new1: ["grid", "stats"] },
            deleted: [],
        });
    });

    test("nodes that write the same derived table are one analysis", () => {
        expect(split([node("grid", { table: "patches" }), node("extra", { addsTo: "patches" })], none)).toEqual({
            analyses: { new1: ["extra", "grid"] },
            deleted: [],
        });
    });

    test("a node that reads a derived table by name is in its writer's analysis", () => {
        expect(split([node("grid", { table: "patches" }), node("count", { reads: "patches" })], none)).toEqual({
            analyses: { new1: ["count", "grid"] },
            deleted: [],
        });
    });

    test("reading or adding columns to a stored datasource joins nothing", () => {
        expect(split([node("a", { reads: "cells" }), node("b", { addsTo: "cells" })], none)).toEqual({
            analyses: { new1: ["a"], new2: ["b"] },
            deleted: [],
        });
    });

    test("loaded analyses keep their ids, and a new node joins the analysis it reads", () => {
        const from = origins({ A: { nodes: ["grid"], created: "2026-01-01" } });
        expect(split([node("grid", { table: "patches" }), node("stats", { from: ["grid"] })], from)).toEqual({
            analyses: { A: ["grid", "stats"] },
            deleted: [],
        });
    });

    test("when analyses join, the oldest keeps its id and the other is deleted", () => {
        const from = origins({
            A: { nodes: ["a"], created: "2026-02-01" },
            B: { nodes: ["b"], created: "2026-01-01" },
        });
        expect(split([node("a", { table: "t" }), node("b", { from: ["a"] })], from)).toEqual({
            analyses: { B: ["a", "b"] },
            deleted: ["A"],
        });
    });

    test("when an analysis splits, the part with most of its nodes keeps the id", () => {
        const from = origins({ A: { nodes: ["a", "b", "c"], created: "2026-01-01" } });
        expect(split([node("a", { table: "t" }), node("b", { from: ["a"] }), node("c")], from)).toEqual({
            analyses: { A: ["a", "b"], new1: ["c"] },
            deleted: [],
        });
    });

    test("an analysis left with no nodes is deleted", () => {
        const from = origins({
            A: { nodes: ["a"], created: "2026-01-01" },
            B: { nodes: ["b"], created: "2026-01-01" },
        });
        expect(split([node("b")], from)).toEqual({ analyses: { B: ["b"] }, deleted: ["A"] });
    });
});
