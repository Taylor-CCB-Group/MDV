import { when } from "mobx";
import { afterEach, describe, expect, test, vi } from "vitest";
import { z } from "zod";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec } from "@/computed/computedSpec";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import { columnInput, type InputEnv, nodeInput } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import type DataStore from "@/datastore/DataStore";
import { identityFrame } from "@/spatial_stats/analysisFrame";
import { createStore } from "../datastore/dimensionHarness";
import { testOp } from "./testOp";

/**
 * `ComputedGraphRuntime`: one evaluation per node shared by its observers, ref-counted
 * observation, `node` inputs resolved from upstream results, and checked edits.
 */

type Call = { op: string; signal: AbortSignal };

function testOps() {
    const calls: Call[] = [];
    /** Sum of column `x`, times `scale`. */
    const sum = testOp({
        name: "sum",
        version: 1,
        params: z.object({ scale: z.number() }),
        run: {
            main: async (ctx, inputs, { scale }) => {
                calls.push({ op: "sum", signal: ctx.signal });
                return Array.from(columnInput(inputs, "x").data, Number).reduce((a, b) => a + b, 0) * scale;
            },
        },
    });
    /** Its `in` node input, plus `add`. */
    const add = testOp({
        name: "add",
        version: 1,
        params: z.object({ add: z.number() }),
        run: {
            main: async (ctx, inputs, { add }) => {
                calls.push({ op: "add", signal: ctx.signal });
                const v = nodeInput(inputs, "in").value;
                if (typeof v !== "number") throw new Error("not a number");
                return v + add;
            },
        },
    });
    /** Never finishes unless aborted: for abort. */
    const hang = testOp({
        name: "hang",
        version: 1,
        params: z.object({}),
        run: {
            main: (ctx) => {
                calls.push({ op: "hang", signal: ctx.signal });
                return new Promise<number>((_, reject) =>
                    ctx.signal.addEventListener("abort", () => reject(ctx.signal.reason)),
                );
            },
        },
    });
    const byId = new Map<string, AnyComputedOp>([sum, add, hang].map((op) => [op.name, op]));
    return { calls, ops: (id: string) => byId.get(id) };
}

function env(ds: DataStore): InputEnv {
    return {
        dataStore: () => ds,
        domainEnv: () => {
            throw new Error("not used");
        },
        loadColumn: async (store, field): Promise<LoadedDataColumn<DataType>> => {
            const c = store.columnIndex[field];
            if (!c?.data) throw new Error(`no ${field}`);
            return { ...c, data: c.data };
        },
        resolveFrame: async () => identityFrame("µm"),
    };
}

const sumNode = (id = "s", scale = 1): ComputedNodeSpec => ({
    id,
    op: "sum",
    opVersion: 1,
    inputs: { x: { kind: "column", datasource: "test", field: "x" } },
    params: { scale },
    output: { kind: "value", type: "number" },
});

const addNode = (id: string, from: string, add = 1): ComputedNodeSpec => ({
    id,
    op: "add",
    opVersion: 1,
    inputs: { in: { kind: "node", node: from } },
    params: { add },
    output: { kind: "value", type: "number" },
});

const graph = (...nodes: ComputedNodeSpec[]) => ({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });

const releases: (() => void)[] = [];
afterEach(() => {
    for (const r of releases.splice(0)) r();
});

function setup(...nodes: ComputedNodeSpec[]) {
    const ds = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
    const { calls, ops } = testOps();
    const rt = new ComputedGraphRuntime(env(ds), ops);
    expect(rt.load(graph(...nodes)).ok).toBe(true);
    const observe = (id: string) => {
        const release = rt.observe(id);
        releases.push(release);
        return release;
    };
    const done = (id: string) => when(() => rt.run(id)?.status === "done");
    return { ds, rt, calls, observe, done };
}

const settle = () => new Promise((r) => setTimeout(r, 0));

describe("ComputedGraphRuntime", () => {
    test("nothing computes until observed", async () => {
        const { rt, calls } = setup(sumNode());
        await settle();
        expect(calls).toHaveLength(0);
        expect(rt.isObserved("s")).toBe(false);
    });

    test("observers of one node share its evaluation", async () => {
        const { rt, calls, observe, done } = setup(sumNode("s", 2));
        observe("s");
        observe("s");
        await done("s");
        expect(rt.run("s")?.result).toBe(12);
        expect(calls).toHaveLength(1);
    });

    test("observing a node computes what it reads through node inputs", async () => {
        const { rt, calls, observe, done } = setup(sumNode(), addNode("a", "s", 10));
        observe("a");
        await done("a");
        expect(rt.run("a")?.result).toBe(16);
        expect(rt.isObserved("s")).toBe(true);
        expect(calls.map((c) => c.op)).toEqual(["sum", "add"]);
    });

    test("an upstream param change recomputes downstream, which is keyed by it", async () => {
        const { rt, observe, done } = setup(sumNode(), addNode("a", "s", 10));
        observe("a");
        await done("a");
        const before = rt.run("a")?.key?.key;
        rt.setParams("s", { scale: 3 });
        await when(() => rt.run("a")?.result === 28);
        await done("a");
        expect(rt.run("a")?.key?.key).not.toBe(before);
        // the downstream key names the upstream one
        expect(rt.run("a")?.key?.recipe).toContain(rt.run("s")?.key?.key);
    });

    test("a column change propagates through the edge", async () => {
        const { ds, rt, observe, done } = setup(sumNode(), addNode("a", "s"));
        observe("a");
        await done("a");
        ds.columnIndex.x?.data?.set([10, 20, 30]);
        ds.dataChanged(["x"]);
        await when(() => rt.run("a")?.result === 61);
    });

    test("the last release stops the node and what it alone kept running", async () => {
        const { rt, calls, observe } = setup({ ...sumNode("h"), op: "hang", inputs: {}, params: {} });
        const release = observe("h");
        await vi.waitFor(() => expect(calls).toHaveLength(1));
        release();
        expect(calls[0].signal.aborted).toBe(true);
        expect(rt.isObserved("h")).toBe(false);
    });

    test("a node still observed directly survives its downstream's release", async () => {
        const { rt, observe, done } = setup(sumNode(), addNode("a", "s"));
        observe("s");
        const releaseA = observe("a");
        await done("a");
        releaseA();
        expect(rt.isObserved("s")).toBe(true);
        expect(rt.isObserved("a")).toBe(false);
    });

    test("editing an edge moves the upstream observation", async () => {
        const { rt, observe, done } = setup(sumNode("s1", 1), sumNode("s2", 100), addNode("a", "s1"));
        observe("a");
        await done("a");
        expect(rt.isObserved("s1")).toBe(true);
        rt.replaceNode(addNode("a", "s2"));
        await when(() => rt.run("a")?.result === 601);
        expect(rt.isObserved("s1")).toBe(false);
        expect(rt.isObserved("s2")).toBe(true);
    });

    test("a node removed and re-added with another op computes with the new op", async () => {
        const { rt, observe, done } = setup(sumNode("n", 2));
        const release = observe("n");
        await done("n");
        release();
        rt.removeNode("n");
        rt.addNode(sumNode("s", 1));
        rt.addNode(addNode("n", "s"));
        observe("n");
        await done("n");
        expect(rt.run("n")?.result).toBe(7);
    });

    test("an invalid edit throws and leaves the graph as it was", () => {
        const { rt } = setup(sumNode(), addNode("a", "s"));
        const before = rt.graph;
        expect(() => rt.replaceNode({ ...sumNode(), inputs: { in: { kind: "node", node: "a" } } })).toThrow(/cycle/);
        expect(() => rt.addNode(addNode("b", "missing"))).toThrow(/missing/);
        expect(() => rt.addNode(sumNode())).toThrow(/already exists/);
        expect(rt.graph).toBe(before);
    });

    test("a node whose op this runtime lacks is unavailable, not broken", async () => {
        const { rt, observe } = setup({ ...sumNode("u"), op: "fromTheFuture" });
        observe("u");
        await when(() => rt.run("u")?.status === "error");
        expect(rt.run("u")?.error).toMatch(/not available/);
    });

    test("a graph from a newer MDV is not used", () => {
        const { rt } = setup(sumNode());
        const parsed = rt.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION + 1, nodes: [] });
        expect(parsed.ok).toBe(false);
        expect(rt.loadError).toMatch(/newer MDV/);
        expect(rt.graph.nodes).toHaveLength(0);
    });

    test("derived datasources are assembled from the graph", () => {
        const { rt } = setup({
            ...sumNode("p"),
            output: {
                kind: "datasource",
                name: "patches",
                key: "id",
                columns: [{ field: "id", datatype: "unique" }],
            },
        });
        expect([...rt.derived.keys()]).toEqual(["patches"]);
    });
});
