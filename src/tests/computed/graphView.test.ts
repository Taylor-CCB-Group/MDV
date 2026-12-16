import { autorun } from "mobx";
import { afterEach, describe, expect, test } from "vitest";
import { z } from "zod";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec, type InputRef } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import { chainView, graphViewModel } from "@/computed/graphView";
import type { InputEnv } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import type DataStore from "@/datastore/DataStore";
import { identityFrame } from "@/spatial_stats/analysisFrame";
import { createStore } from "../datastore/dimensionHarness";
import { testOp } from "./testOp";

/**
 * The graph view's model (`graphViewModel`): the sources, nodes and tables of a project's computed
 * graph, with the edges between them, each node's params read through its op's schema, and its
 * state. It reads the runtime; it never pulls a node.
 */

const tiles = testOp({
    name: "tiles",
    version: 2,
    label: "Tiles",
    category: "Image & grid",
    inputs: [{ name: "x", kind: "column", label: "x position", describe: "The cells' x." }],
    params: z.object({
        size: z.number().positive(),
        minCells: z.number().int().nonnegative().default(1),
        region: z.string().optional(),
    }),
    run: { main: async () => ({ size: 0, columns: {} }) },
});

/** Runs until `gate.open()`, reporting progress first; fails when `fail` is set. */
const gate = {
    fail: false,
    open: () => {},
};
const slow = testOp({
    name: "slow",
    version: 1,
    params: z.object({ n: z.number() }),
    run: {
        main: async (ctx, _inputs, { n }) => {
            await Promise.resolve(); // as a real op, it reports progress once it has started
            ctx.progress?.(1, 4, "tiles");
            await new Promise<void>((resolve) => {
                gate.open = resolve;
            });
            if (gate.fail) throw new Error("out of tiles");
            return n;
        },
    },
});

/** A two-row table, with no inputs. */
const made = testOp({
    name: "made",
    version: 1,
    params: z.object({}),
    run: { main: async () => ({ size: 2, columns: { id: ["a", "b"] } }) },
});

const madeNode: ComputedNodeSpec = {
    id: "made",
    op: "made",
    opVersion: 1,
    inputs: {},
    params: {},
    output: { kind: "datasource", name: "made", key: "id", columns: [{ field: "id", datatype: "unique" }] },
};

/** Registers derived datasources in a map, as ChartManager does. */
class FakeHost implements DerivedDataSourceHost {
    stores = new Map<string, DataStore>();
    derivedDataStore(name: string) {
        return this.stores.get(name);
    }
    addDerivedDataSource(store: DataStore) {
        this.stores.set(store.name, store);
    }
    removeDerivedDataSource(name: string) {
        this.stores.delete(name);
    }
    async replaceDataStore(name: string, store: DataStore) {
        this.stores.set(name, store);
    }
}

/** Ops for a chain's shape only: they're never run. */
const shapeOnly = (id: string) =>
    testOp({ name: id, version: 1, params: z.object({}), run: { main: async () => ({ size: 0, columns: {} }) } });

/** Run per sample: one row named for it, except in sample B, which fails. */
const sampled = testOp({
    name: "sampled",
    version: 1,
    perSample: true,
    params: z.object({}),
    run: {
        main: async (ctx) => {
            if (ctx.sample === "B") throw new Error("no cells in B");
            return { size: 1, columns: { id: [ctx.sample ?? ""] } };
        },
    },
});

const ops = new Map<string, AnyComputedOp>(
    [tiles, slow, shapeOnly("stats"), shapeOnly("screen"), made, sampled].map((op) => [op.name, op]),
);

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

const tilesNode = (
    id = "grid",
    params: Record<string, unknown> = { size: 300 },
    table = "patches",
): ComputedNodeSpec => ({
    id,
    op: "tiles",
    opVersion: 2,
    inputs: {
        cells: { kind: "rows", datasource: "cells", rows: "all" },
        x: { kind: "column", datasource: "cells", field: "x" },
    },
    params,
    output: {
        kind: "datasource",
        name: table,
        key: "patch_id",
        columns: [{ field: "patch_id", datatype: "unique" }],
    },
});

const sampledNode = (only?: string[]): ComputedNodeSpec => ({
    id: "sampled",
    op: "sampled",
    opVersion: 1,
    inputs: {},
    params: {},
    partition: { kind: "samples", datasource: "cells", ...(only ? { only } : {}) },
    output: { kind: "datasource", name: "per_sample", key: "id", columns: [{ field: "id", datatype: "unique" }] },
});

/** A new `n` each time, so a test's run is never served from an earlier test's cached result. */
let fresh = 0;
const slowNode = (id = "slow", n = ++fresh): ComputedNodeSpec => ({
    id,
    op: "slow",
    opVersion: 1,
    inputs: {},
    params: { n },
    output: { kind: "value", type: "number" },
});

/** Zonal statistics' shape: columns added to the grid's table, read from an image. */
const statsNode: ComputedNodeSpec = {
    id: "stats",
    op: "stats",
    opVersion: 1,
    inputs: {
        regions: { kind: "node", node: "grid" },
        imc: { kind: "image", region: "r1", element: "imc" },
        old: { kind: "raster", region: "r1", element: "imc", channel: 0 },
    },
    params: {},
    output: {
        kind: "datasource",
        name: "patches",
        key: "patch_id",
        columns: [{ field: "imc_cu_median", datatype: "double" }],
    },
};

/** Anchor screen's shape: a table edge, a port edge, and host refs to a derived table and shapes. */
const screenNode: ComputedNodeSpec = {
    id: "screen",
    op: "screen",
    opVersion: 1,
    inputs: {
        table: { kind: "node", node: "stats" },
        anchor: { kind: "node", node: "stats", port: "imc_cu_median" },
        rows: { kind: "rows", datasource: "patches", rows: "all" },
        shapes: { kind: "regions", from: "shapes", region: "r1", element: "cells_shapes" },
    },
    params: {},
    output: {
        kind: "datasource",
        name: "screen",
        key: "feature",
        columns: [
            { field: "feature", datatype: "unique" },
            { field: "rho", datatype: "double" },
        ],
    },
};

const releases: (() => void)[] = [];
afterEach(() => {
    for (const r of releases.splice(0)) r();
    gate.fail = false;
});

const settle = () => new Promise((r) => setTimeout(r, 0));

function setup(...nodes: ComputedNodeSpec[]) {
    const ds = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
    const runtime = new ComputedGraphRuntime(env(ds), (id) => ops.get(id));
    expect(runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes }).ok).toBe(true);
    const model = () => graphViewModel({ runtime, binding: () => undefined });
    const observe = (id: string, sample?: string) => {
        const release = runtime.observe(id, sample);
        releases.push(release);
        return release;
    };
    return { runtime, model, observe };
}

describe("graphViewModel", () => {
    test("a node's params are listed in its op's schema order, with defaults filled and marked", () => {
        const { model } = setup(tilesNode("grid", { region: "r1", size: 300 }));
        const node = model().nodes[0];
        expect(node.spec.op).toBe("tiles");
        expect(node.params.map((f) => [f.key, f.kind, f.value, f.fromDefault])).toEqual([
            ["size", "number", 300, false],
            ["minCells", "integer", 1, true],
            ["region", "string", "r1", false],
        ]);
    });

    test("a stored key the op's schema doesn't name is listed after the schema's fields", () => {
        const { model } = setup(tilesNode("grid", { size: 300, legacy: [1, 2] }));
        const node = model().nodes[0];
        expect(node.params.map((f) => [f.key, f.kind, f.value])).toEqual([
            ["size", "number", 300],
            ["minCells", "integer", 1],
            ["region", "string", undefined],
            ["legacy", "array", [1, 2]],
        ]);
        expect(node.params.at(-1)?.schema).toBeUndefined();
        expect(node.params.filter((f) => f.unknown).map((f) => f.key)).toEqual(["legacy"]);
    });

    test("params the op's schema refuses are listed as stored, and the node can't run", () => {
        const { model } = setup(tilesNode("grid", { size: -5 }));
        const node = model().nodes[0];
        expect(node.params.map((f) => [f.key, f.value, f.fromDefault])).toEqual([["size", -5, false]]);
        // still a field the schema names, though its value is refused
        expect([node.params[0].kind, node.params[0].unknown]).toEqual(["number", undefined]);
        expect(node.params[0].schema).toBeDefined();
        expect(node.state).toMatchObject({ kind: "cantRun", reason: "invalidParams" });
        expect(node.state.kind === "cantRun" && node.state.message).toMatch(/size/);
    });

    test("an older version's params that the op's schema refuses say to make the node again", () => {
        const { model } = setup({ ...tilesNode("grid", { size: -5 }), opVersion: 1 });
        expect(model().nodes[0].state).toEqual({
            kind: "cantRun",
            reason: "olderVersion",
            message: '"tiles" version 1 was made by an earlier MDV: remove it and add it again',
        });
    });

    test("a node whose op this MDV doesn't have lists its stored params and can't run", () => {
        const { model } = setup({ ...tilesNode("grid", { size: 1, extra: "x" }), op: "fromTheFuture" });
        const node = model().nodes[0];
        expect(node.op).toBeUndefined();
        expect(node.params.map((f) => [f.key, f.kind, f.value])).toEqual([
            ["size", "integer", 1],
            ["extra", "string", "x"],
        ]);
        expect(node.state).toMatchObject({ kind: "cantRun", reason: "missingOp" });
    });

    test("each node's category is its op's, and Other when its op has none or is missing", () => {
        const { model } = setup(tilesNode(), slowNode(), {
            ...tilesNode("lost", { size: 1 }, "lost"),
            op: "fromTheFuture",
        });
        const category = (id: string) => model().nodes.find((n) => n.spec.id === id)?.category;
        expect(category("grid")).toBe("Image & grid");
        expect(category("slow")).toBe("Other");
        expect(category("lost")).toBe("Other");
    });

    test("an input its op declares carries the port's label and description; others carry none", () => {
        const { model } = setup(tilesNode());
        const inputs = model().nodes[0].inputs;
        expect(inputs.map((i) => [i.name, i.port?.label, i.port?.describe])).toEqual([
            ["cells", undefined, undefined],
            ["x", "x position", "The cells' x."],
        ]);
    });

    test("a node saved by a newer version of its op can't run", () => {
        const { model } = setup({ ...tilesNode(), opVersion: 3 });
        expect(model().nodes[0].state).toMatchObject({ kind: "cantRun", reason: "newerVersion" });
    });

    test("a node saved by an older version of its op says so, and is otherwise read as usual", () => {
        const { model } = setup({ ...tilesNode(), opVersion: 1 });
        const node = model().nodes[0];
        expect(node.olderVersion).toBe(1);
        expect(node.state).toMatchObject({ kind: "notPulled" });
    });

    test("a node nothing pulls says so, and building the model doesn't pull it", async () => {
        const { runtime, model } = setup(slowNode());
        expect(model().nodes[0].state).toEqual({ kind: "notPulled", kept: false });
        await settle();
        expect(runtime.isObserved("slow")).toBe(false);
        expect(runtime.run("slow")).toBeUndefined();
    });

    test("a pulled node shows its progress while running, then done", async () => {
        const { model, observe } = setup(slowNode());
        observe("slow");
        await settle();
        expect(model().nodes[0].state).toEqual({
            kind: "running",
            progress: { done: 1, total: 4, phase: "tiles" },
            stale: false,
        });
        gate.open();
        await settle();
        expect(model().nodes[0].state).toEqual({ kind: "done" });
    });

    test("a node recomputing after an edit is marked stale until its new result arrives", async () => {
        const { runtime, model, observe } = setup(slowNode());
        observe("slow");
        await settle();
        gate.open();
        await settle();
        runtime.setParams("slow", { n: ++fresh });
        await settle();
        expect(model().nodes[0].state).toMatchObject({ kind: "running", stale: true });
    });

    test("a failed node shows its error", async () => {
        const { model, observe } = setup(slowNode());
        observe("slow");
        await settle();
        gate.fail = true;
        gate.open();
        await settle();
        expect(model().nodes[0].state).toEqual({ kind: "failed", error: "out of tiles", stale: false });
    });

    test("a node no longer pulled says it kept its last result", async () => {
        const { model, observe } = setup(slowNode());
        const release = observe("slow");
        await settle();
        gate.open();
        await settle();
        release();
        expect(model().nodes[0].state).toEqual({ kind: "notPulled", kept: true });
    });

    test("an observer of the model sees a node's last pull released", async () => {
        const { model, observe } = setup(slowNode());
        const seen: string[] = [];
        const stop = autorun(() => {
            const state = model().nodes[0].state;
            seen.push(state.kind === "notPulled" ? `notPulled kept=${state.kept}` : state.kind);
        });
        try {
            const release = observe("slow");
            await settle();
            gate.open();
            await settle();
            release();
            expect(seen.at(-1)).toBe("notPulled kept=true");
            expect(seen).toContain("done");
        } finally {
            stop();
        }
    });

    test("a node run per sample lists each sample pulled, with its own state", async () => {
        const { model, observe } = setup(sampledNode());
        expect(model().nodes[0].state).toEqual({ kind: "perSample", samples: [] });
        observe("sampled", "A");
        observe("sampled", "B");
        await settle();
        await settle();
        expect(model().nodes[0].state).toEqual({
            kind: "perSample",
            samples: [
                { sample: "A", state: { kind: "done" } },
                { sample: "B", state: { kind: "failed", error: "no cells in B", stale: false } },
            ],
        });
    });

    test("a sample no longer pulled says it kept its last result", async () => {
        const { model, observe } = setup(sampledNode());
        const release = observe("sampled", "A");
        await settle();
        await settle();
        release();
        expect(model().nodes[0].state).toEqual({
            kind: "perSample",
            samples: [{ sample: "A", state: { kind: "notPulled", kept: true } }],
        });
    });

    test("a chain's edges join sources, nodes and tables, labelled by the input they feed", () => {
        const { model } = setup(tilesNode(), statsNode, screenNode);
        const m = model();
        expect(m.nodes.map((n) => n.spec.id)).toEqual(["grid", "stats", "screen"]);
        expect(m.edges.map((e) => `${e.from} -> ${e.to} : ${e.label}`).sort()).toEqual(
            [
                "source:datasource:cells -> node:grid : cells",
                "source:datasource:cells -> node:grid : x",
                "node:grid -> table:patches : writes",
                "node:grid -> node:stats : regions",
                "source:image:r1/imc -> node:stats : imc",
                "source:image:r1/imc -> node:stats : old",
                "node:stats -> table:patches : writes",
                "node:stats -> node:screen : table",
                "node:stats -> node:screen : anchor#imc_cu_median",
                // a derived table read by name links the table, not a source
                "table:patches -> node:screen : rows",
                "source:shapes:r1/cells_shapes -> node:screen : shapes",
                "node:screen -> table:screen : writes",
            ].sort(),
        );
    });

    test("host refs become one source per thing read, listing who reads it and how", () => {
        const { model } = setup(tilesNode(), statsNode, screenNode);
        const sources = model().sources;
        expect(sources.map((s) => [s.key, s.source, s.title])).toEqual([
            ["source:datasource:cells", "datasource", "cells"],
            ["source:image:r1/imc", "image", "imc"],
            ["source:shapes:r1/cells_shapes", "shapes", "cells_shapes"],
        ]);
        expect(sources[1].reads.map((r) => [r.node, r.input, r.ref.kind])).toEqual([
            ["stats", "imc", "image"],
            ["stats", "old", "raster"],
        ]);
    });

    test("an image read with no region is one source per element, each sample's own", () => {
        const reads = (id: string, imc: InputRef): ComputedNodeSpec => ({
            ...sampledNode(),
            id,
            inputs: { imc },
            output: { kind: "value", type: "number" },
        });
        const { model } = setup(
            reads("a", { kind: "image", element: "imc" }),
            reads("b", { kind: "image", element: "imc" }),
            reads("c", { kind: "image", region: "r1", element: "imc" }),
        );
        const sources = model().sources;
        expect(sources.map((s) => [s.source, s.title, s.region, s.eachSample])).toEqual([
            ["image", "imc", undefined, true],
            ["image", "imc", "r1", undefined],
        ]);
        expect(sources[0].reads.map((r) => r.node)).toEqual(["a", "b"]);
    });

    test("an image read with no region is a source for each datasource whose samples read it", () => {
        const reads = (id: string, datasource: string): ComputedNodeSpec => ({
            ...sampledNode(),
            id,
            partition: { kind: "samples", datasource },
            inputs: { imc: { kind: "image", element: "imc" } },
            output: { kind: "value", type: "number" },
        });
        const { model } = setup(reads("a", "cells"), reads("b", "cells"), reads("c", "nuclei"));
        expect(model().sources.map((s) => s.reads.map((r) => r.node))).toEqual([["a", "b"], ["c"]]);
    });

    test("each derived table lists its key and which node makes each column", () => {
        const { model } = setup(tilesNode(), statsNode, screenNode);
        const patches = model().tables.find((t) => t.name === "patches");
        expect(patches).toMatchObject({ key: "table:patches", keyColumn: "patch_id", writers: ["grid", "stats"] });
        expect(patches?.columns.map((c) => [c.field, c.node])).toEqual([
            ["patch_id", "grid"],
            ["imc_cu_median", "stats"],
        ]);
        expect(patches?.binding).toBeUndefined();
    });

    test("a node's inputs say which item each comes from", () => {
        const { model } = setup(tilesNode(), statsNode, screenNode);
        const screen = model().nodes.find((n) => n.spec.id === "screen");
        expect(screen?.inputs.map((i) => [i.name, i.from])).toEqual([
            ["table", "node:stats"],
            ["anchor", "node:stats"],
            ["rows", "table:patches"],
            ["shapes", "source:shapes:r1/cells_shapes"],
        ]);
    });

    test("a table something holds shows whether it's ready, and its rows once it is", async () => {
        const { runtime } = setup(madeNode);
        const project = new ProjectComputed(runtime, new FakeHost());
        try {
            expect(graphViewModel(project).tables[0].binding).toBeUndefined();
            const { binding, release } = project.acquire("made");
            releases.push(release);
            expect(graphViewModel(project).tables[0].binding).toEqual({ status: "computing", rows: undefined });
            await binding.ready;
            expect(graphViewModel(project).tables[0].binding).toEqual({ status: "ready", rows: 2 });
        } finally {
            project.dispose();
        }
    });

    test("a graph that couldn't be loaded is reported, with nothing to draw", () => {
        const runtime = new ComputedGraphRuntime(env(createStore(1, [])), (id) => ops.get(id));
        runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION + 1, nodes: [] });
        const m = graphViewModel({ runtime, binding: () => undefined });
        expect(m.loadError).toMatch(/newer MDV/);
        expect(m.nodes).toEqual([]);
    });

    test("nodes joined by edges or by the tables they write form one chain, named by its tables", () => {
        const { model } = setup(tilesNode(), statsNode, screenNode, tilesNode("grid2", { size: 100 }, "patches_2"));
        expect(model().chains.map((c) => [c.title, c.nodes, c.tables])).toEqual([
            ["patches, screen", ["grid", "stats", "screen"], ["patches", "screen"]],
            ["patches_2", ["grid2"], ["patches_2"]],
        ]);
    });

    test("reading the same source doesn't join chains", () => {
        const { model } = setup(tilesNode(), tilesNode("grid2", { size: 100 }, "patches_2"));
        expect(model().chains).toHaveLength(2);
    });

    test("one chain's view keeps its nodes, tables and sources, and the edges between them", () => {
        const { model } = setup(tilesNode(), statsNode, tilesNode("grid2", { size: 100 }, "patches_2"));
        const m = model();
        const second = chainView(m, m.chains[1].key);
        expect(second.nodes.map((n) => n.spec.id)).toEqual(["grid2"]);
        expect(second.tables.map((t) => t.name)).toEqual(["patches_2"]);
        expect(second.sources.map((s) => s.key)).toEqual(["source:datasource:cells"]);
        expect(second.edges.map((e) => `${e.from} -> ${e.to}`).sort()).toEqual([
            "node:grid2 -> table:patches_2",
            "source:datasource:cells -> node:grid2",
            "source:datasource:cells -> node:grid2",
        ]);
        // a shared source still lists every node that reads it, in any chain
        expect(second.sources[0].reads.map((r) => r.node)).toEqual(["grid", "grid", "grid2", "grid2"]);
    });

    test("a chain that is no longer in the graph draws nothing", () => {
        const { model } = setup(tilesNode());
        const view = chainView(model(), "chain:gone");
        expect([view.sources, view.nodes, view.tables, view.edges]).toEqual([[], [], [], []]);
    });

    test("each node and table knows its chain; a source read by several chains has none", () => {
        const { model } = setup(tilesNode(), statsNode, tilesNode("grid2", { size: 100 }, "patches_2"));
        const m = model();
        expect(m.chainOf.get("node:stats")).toBe(m.chains[0].key);
        expect(m.chainOf.get("table:patches_2")).toBe(m.chains[1].key);
        expect(m.chainOf.get("source:datasource:cells")).toBeUndefined();
        expect(m.chainOf.get("source:image:r1/imc")).toBe(m.chains[0].key);
    });
});
