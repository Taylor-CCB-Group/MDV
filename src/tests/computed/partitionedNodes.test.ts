import { runInAction, when } from "mobx";
import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { z } from "zod";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec, parseComputedGraph } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import { bindInput, columnInput, frameInput, type InputEnv, nodeInput } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import { type PullAsk, ViewPulls, type WantedSamples } from "@/computed/samplePulls";
import type DataStore from "@/datastore/DataStore";
import { identityFrame } from "@/spatial_stats/analysisFrame";
import { createStore, stubWorker } from "../datastore/dimensionHarness";
import { testOp } from "./testOp";

/**
 * Nodes partitioned by sample (docs/design/analyses-across-regions.md): one run per sample
 * pulled, each reading that sample's rows and frame; a table of the samples computed so far;
 * a view's budget for pulling them; and version 1 graphs moved onto partitions.
 */

/** Cells in samples A (rows 0, 1, 2), B (3, 4) and C (5), with `x` = 1 … 6. */
function cells(): DataStore {
    const ds = createStore(6, [
        { field: "x", datatype: "double", data: [1, 2, 3, 4, 5, 6] },
        { field: "sample", datatype: "text", data: ["A", "A", "A", "B", "B", "C"] },
    ]);
    ds.regions = { region_field: "sample", all_regions: { A: {}, B: {}, C: {} } };
    // its own name: column keys name the store
    ds.name = "cells";
    return ds;
}

/** Other cells, in samples D (x = 10) and E (x = 20, 30): what a grid's cells can be switched to. */
function otherCells(): DataStore {
    const ds = createStore(3, [
        { field: "x", datatype: "double", data: [10, 20, 30] },
        { field: "sample", datatype: "text", data: ["D", "E", "E"] },
    ]);
    ds.regions = { region_field: "sample", all_regions: { D: {}, E: {} } };
    // its own name: column keys name the store
    ds.name = "other";
    return ds;
}

/** Cells with a sample of the same name as one of `cells()`: A, with `x` = 100. */
function twinCells(): DataStore {
    const ds = createStore(1, [
        { field: "x", datatype: "double", data: [100] },
        { field: "sample", datatype: "text", data: ["A"] },
    ]);
    ds.regions = { region_field: "sample", all_regions: { A: {} } };
    // its own name: column keys name the store
    ds.name = "twin";
    return ds;
}

const calls: { op: string; sample?: string }[] = [];

function table(v: unknown): DerivedTable {
    if (!isDerivedTable(v)) throw new Error("not a table");
    return v;
}

/** One row per sample: its `sample`, the sum of its `x`, and the frame's scale it was run in. */
const sumOp = testOp({
    name: "sampleSum",
    version: 1,
    perSample: true,
    params: z.object({ scale: z.number() }),
    run: {
        main: async (ctx, inputs, { scale }): Promise<DerivedTable> => {
            calls.push({ op: "sampleSum", sample: ctx.sample });
            const x = Array.from(columnInput(inputs, "x").data, Number);
            const frame = frameInput(inputs, "frame");
            return {
                size: 1,
                columns: {
                    id: [`${ctx.sample}:0`],
                    sample: [ctx.sample ?? ""],
                    sum: [x.reduce((a, b) => a + b, 0) * scale],
                    unit: [frame.toAnalysis[0]],
                },
            };
        },
    },
});

/** Adds `double` = sum × 2, joined on `id`: a second writer, as zonal statistics are. */
const doubleOp = testOp({
    name: "sampleDouble",
    version: 1,
    perSample: true,
    params: z.object({}),
    run: {
        main: async (ctx, inputs): Promise<DerivedTable> => {
            calls.push({ op: "sampleDouble", sample: ctx.sample });
            const t = table(nodeInput(inputs, "rows").value);
            return { size: 1, columns: { id: [String(t.columns.id[0])], double: [Number(t.columns.sum[0]) * 2] } };
        },
    },
});

/** Waits for the test to let it finish: for what computes at once. */
const gate = { open: Promise.withResolvers<void>(), running: 0, most: 0 };
const slowOp = testOp({
    name: "slow",
    version: 1,
    perSample: true,
    params: z.object({}),
    run: {
        main: async (ctx): Promise<DerivedTable> => {
            gate.running++;
            gate.most = Math.max(gate.most, gate.running);
            await gate.open.promise;
            gate.running--;
            return { size: 1, columns: { id: [`${ctx.sample}:0`] } };
        },
    },
});

/** Not separable by sample. */
const pooledOp = testOp({
    name: "pooled",
    version: 1,
    params: z.object({}),
    run: { main: async () => 0 },
});

const partition = (only?: string[]) => ({ kind: "samples" as const, datasource: "cells", ...(only ? { only } : {}) });

const sumNode = (scale = 1, only?: string[]): ComputedNodeSpec => ({
    id: "sum",
    op: "sampleSum",
    opVersion: 1,
    inputs: {
        x: { kind: "column", datasource: "cells", field: "x" },
        frame: { kind: "frame", datasource: "cells" },
    },
    params: { scale },
    partition: partition(only),
    output: {
        kind: "datasource",
        name: "sums",
        key: "id",
        columns: [
            { field: "id", datatype: "unique" },
            { field: "sample", datatype: "text" },
            { field: "sum", datatype: "double" },
            { field: "unit", datatype: "double" },
        ],
    },
});

/** `node` over other cells: its inputs and partition switched to them, as a grid's cells are. */
const onOtherCells = (node: ComputedNodeSpec, datasource = "other"): ComputedNodeSpec => ({
    ...node,
    inputs: Object.fromEntries(
        Object.entries(node.inputs).map(([port, ref]) => [
            port,
            "datasource" in ref && ref.datasource === "cells" ? { ...ref, datasource } : ref,
        ]),
    ),
    partition: { kind: "samples", datasource },
});

const doubleNode = (only?: string[]): ComputedNodeSpec => ({
    id: "double",
    op: "sampleDouble",
    opVersion: 1,
    inputs: { rows: { kind: "node", node: "sum" } },
    params: {},
    partition: partition(only),
    output: { kind: "datasource", name: "sums", key: "id", columns: [{ field: "double", datatype: "double" }] },
});

class FakeHost implements DerivedDataSourceHost {
    readonly stores = new Map<string, DataStore>();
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

function setup(...nodes: ComputedNodeSpec[]) {
    const stores = new Map([
        ["cells", cells()],
        ["other", otherCells()],
        ["twin", twinCells()],
    ]);
    const env: InputEnv = {
        dataStore: (name) => {
            const ds = stores.get(name);
            if (!ds) throw new Error(`no datasource "${name}"`);
            return ds;
        },
        domainEnv: () => {
            throw new Error("not used");
        },
        loadColumn: async (store, field): Promise<LoadedDataColumn<DataType>> => {
            const c = store.columnIndex[field];
            if (!c?.data) throw new Error(`no ${field}`);
            return { ...c, data: c.data };
        },
        // each sample's frame scales by its position in the alphabet, so a run shows whose it read
        resolveFrame: async (_store, region) => {
            const f = identityFrame("µm");
            const s = region ? region.charCodeAt(0) - 64 : 0;
            return { ...f, toAnalysis: [s, 0, 0, 0, 0, s, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1] };
        },
    };
    const ops = new Map<string, AnyComputedOp>([sumOp, doubleOp, pooledOp, slowOp].map((op) => [op.name, op]));
    for (const op of ops.values()) op.cache.clear();
    calls.length = 0;
    const runtime = new ComputedGraphRuntime(env, (id) => ops.get(id));
    const parsed = runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
    if (!parsed.ok) throw new Error(runtime.loadError);
    const host = new FakeHost();
    project = new ProjectComputed(runtime, host);
    return { runtime, host, project };
}

let project: ProjectComputed | undefined;
beforeEach(() => stubWorker());
afterEach(() => {
    project?.dispose();
    project = undefined;
    vi.unstubAllGlobals();
});

const settled = (runtime: ComputedGraphRuntime, id: string, sample: string) =>
    when(() => {
        const s = runtime.run(id, sample)?.status;
        return s === "done" || s === "error";
    });

const until = (fn: () => boolean) =>
    vi.waitFor(() => {
        if (!fn()) throw new Error("not yet");
    });

const column = (store: DataStore | undefined, field: string) => {
    const c = store?.columnIndex[field];
    if (!c?.data) return [];
    return Array.from({ length: store?.size ?? 0 }, (_, i) => c.getValue(i));
};

describe("a node partitioned by sample", () => {
    test("runs once per sample pulled, on that sample's rows and frame", async () => {
        const { runtime } = setup(sumNode());
        const releaseA = runtime.observe("sum", "A");
        const releaseB = runtime.observe("sum", "B");
        await settled(runtime, "sum", "A");
        await settled(runtime, "sum", "B");
        const a = table(runtime.run("sum", "A")?.result);
        const b = table(runtime.run("sum", "B")?.result);
        expect(a.columns).toMatchObject({ sample: ["A"], sum: [6], unit: [1] });
        expect(b.columns).toMatchObject({ sample: ["B"], sum: [9], unit: [2] });
        // C was never pulled
        expect(calls.map((c) => c.sample).sort()).toEqual(["A", "B"]);
        expect(runtime.run("sum", "C")).toBeUndefined();
        expect(runtime.run("sum", "A")?.key?.key).not.toBe(runtime.run("sum", "B")?.key?.key);
        releaseA();
        releaseB();
    });

    test("reads its upstream's run for the same sample", async () => {
        const { runtime } = setup(sumNode(), doubleNode());
        const release = runtime.observe("double", "B");
        await settled(runtime, "double", "B");
        expect(table(runtime.run("double", "B")?.result).columns.double).toEqual([18]);
        expect(runtime.run("sum", "A")).toBeUndefined();
        release();
    });

    test("must be pulled for a sample, and only one in scope", async () => {
        const { runtime } = setup(sumNode(1, ["A"]));
        const whole = runtime.observe("sum");
        await when(() => runtime.run("sum")?.status === "error");
        expect(runtime.run("sum")?.error).toMatch(/pull it for a sample/);
        whole();
        const outside = runtime.observe("sum", "B");
        await settled(runtime, "sum", "B");
        expect(runtime.run("sum", "B")?.error).toMatch(/does not cover sample "B"/);
        outside();
    });

    test("an op that is not separable by sample refuses a partition", async () => {
        const { runtime } = setup({
            id: "p",
            op: "pooled",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: partition(),
            output: { kind: "value", type: "number" },
        });
        const release = runtime.observe("p", "A");
        await settled(runtime, "p", "A");
        expect(runtime.run("p", "A")?.error).toMatch(/cannot run per sample/);
        release();
    });

    test("estimates a sample's cost from the samples it has computed", async () => {
        const { runtime } = setup(sumNode());
        expect(runtime.estimateMs("sum")).toBeUndefined();
        const release = runtime.observe("sum", "A");
        await settled(runtime, "sum", "A");
        expect(runtime.estimateMs("sum")).toBeGreaterThanOrEqual(0);
        release();
    });
});

describe("the graph check", () => {
    test("refuses an edge between nodes over different samples", () => {
        const unpartitioned: ComputedNodeSpec = {
            ...doubleNode(),
            partition: undefined,
            output: { kind: "value", type: "table" },
        };
        const r = parseComputedGraph({
            schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
            nodes: [sumNode(), unpartitioned],
        });
        expect(r.ok).toBe(false);
        if (!r.ok && r.reason === "invalid") expect(r.error.message).toMatch(/must run over the same samples/);
    });

    test("refuses an edge reading samples its upstream does not cover", () => {
        for (const [upstream, downstream] of [
            [["A"], ["B"]],
            [["A"], undefined],
        ] as const) {
            const r = parseComputedGraph({
                schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
                nodes: [
                    sumNode(1, upstream ? [...upstream] : undefined),
                    doubleNode(downstream ? [...downstream] : undefined),
                ],
            });
            expect(r.ok).toBe(false);
            if (!r.ok && r.reason === "invalid") expect(r.error.message).toMatch(/"sum" covers only A/);
        }
    });

    test("allows writers of one table to differ in the samples in scope", () => {
        const r = parseComputedGraph({
            schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
            nodes: [sumNode(), doubleNode(["A"])],
        });
        expect(r.ok).toBe(true);
    });
});

describe("a version 1 graph", () => {
    const grid = {
        id: "grid",
        op: "patchGrid",
        opVersion: 1,
        inputs: {
            x: { kind: "column", datasource: "cells", field: "x" },
            y: { kind: "column", datasource: "cells", field: "y" },
            regionColumn: { kind: "column", datasource: "cells", field: "sample" },
            frame: { kind: "frame", datasource: "cells", region: "R" },
        },
        params: { size: 300, minCells: 10, region: "R" },
        output: {
            kind: "element",
            elementType: "shapes",
            name: "patches",
            coordinates: { datasource: "cells", region: "R" },
            table: { name: "patches", key: "patch_id", columns: [{ field: "patch_id", datatype: "unique" }] },
        },
    };
    const zonal = {
        id: "stats",
        op: "zonalStats",
        opVersion: 1,
        inputs: {
            regions: { kind: "node", node: "grid" },
            frame: { kind: "frame", datasource: "cells", region: "R" },
            dapi: { kind: "raster", region: "R", element: "img", channel: "DAPI" },
        },
        params: { channels: ["dapi"] },
        output: {
            kind: "datasource",
            name: "patches",
            key: "patch_id",
            columns: [{ field: "dapi_median", datatype: "double" }],
        },
    };

    test("becomes a grid over its one sample, and what reads it takes that partition", () => {
        const r = parseComputedGraph({ schemaVersion: 1, nodes: [grid, zonal] });
        if (!r.ok) throw r.reason === "invalid" ? r.error : new Error(r.reason);
        expect(r.graph.schemaVersion).toBe(2);
        const [g, z] = r.graph.nodes;
        expect(g.partition).toEqual({ kind: "samples", datasource: "cells", only: ["R"] });
        expect(g.opVersion).toBe(2);
        expect(g.params).toEqual({ size: 300, minCells: 10 });
        expect(g.inputs).not.toHaveProperty("regionColumn");
        expect(g.inputs.frame).toEqual({ kind: "frame", datasource: "cells" });
        expect(g.output).toMatchObject({ coordinates: { datasource: "cells" } });
        expect(g.output.kind === "element" && g.output.coordinates).not.toHaveProperty("region");
        expect(z.partition).toEqual(g.partition);
        // the images it reads stay those of the region it was made for
        expect(z.inputs.dapi).toEqual(zonal.inputs.dapi);
    });

    test("a grid over every cell stays unpartitioned", () => {
        const { regionColumn: _, ...inputs } = grid.inputs;
        const { region: __, ...params } = grid.params;
        const r = parseComputedGraph({ schemaVersion: 1, nodes: [{ ...grid, inputs, params }] });
        if (!r.ok) throw new Error("not ok");
        expect(r.graph.nodes[0].partition).toBeUndefined();
        expect(r.graph.nodes[0].opVersion).toBe(2);
    });
});

describe("a partitioned table", () => {
    test("holds the samples computed so far, all their writers' columns joined", async () => {
        const { project, host } = setup(sumNode(), doubleNode());
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        // nothing pulled: registered, with no rows
        expect(host.stores.get("sums")?.size).toBe(0);
        const pullB = project.pull("sums", "B");
        await until(() => binding.appliedSamples.has("B"));
        const pullA = project.pull("sums", "A");
        await until(() => binding.appliedSamples.has("A"));
        const store = host.stores.get("sums");
        expect(column(store, "sample")).toEqual(["A", "B"]);
        expect(column(store, "sum")).toEqual([6, 9]);
        expect(column(store, "double")).toEqual([12, 18]);
        expect(binding.appliedSamples.get("B")).toMatchObject({ offset: 1, size: 1 });
        // released, a sample keeps its rows
        pullA();
        pullB();
        expect(host.stores.get("sums")?.size).toBe(2);
        release();
    });

    test("a sample's offsets index the store they were made for, while a replaced store's charts rebuild", async () => {
        const { project, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        const pullB = project.pull("sums", "B");
        await until(() => binding.appliedSamples.has("B"));
        const before = binding.appliedStore;
        expect(before).toBe(host.stores.get("sums"));
        // the next store's charts take a while to rebuild
        const rebuilt = Promise.withResolvers<void>();
        let rebuilding = false;
        host.replaceDataStore = async (name, store) => {
            host.stores.set(name, store);
            rebuilding = true;
            await rebuilt.promise;
        };
        // A sorts before B: B's rows move once A is in, but its offset is still for the old store
        const pullA = project.pull("sums", "A");
        await until(() => rebuilding);
        expect(host.stores.get("sums")).not.toBe(before);
        expect(binding.appliedStore).toBe(before);
        expect(binding.appliedSamples.get("B")).toMatchObject({ offset: 0, size: 1 });
        rebuilt.resolve();
        await until(() => binding.appliedSamples.has("A"));
        expect(binding.appliedStore).toBe(host.stores.get("sums"));
        expect(binding.appliedSamples.get("B")).toMatchObject({ offset: 1, size: 1 });
        pullA();
        pullB();
        release();
    });

    test("a binding made after an edit takes the rows computed before it, marked out of date", async () => {
        const { project, runtime, host } = setup(sumNode());
        const first = project.acquire("sums");
        await first.binding.ready;
        const pullA = project.pull("sums", "A");
        await until(() => first.binding.appliedSamples.has("A"));
        pullA();
        first.release();
        runtime.setParams("sum", { scale: 2 });
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        await until(() => binding.appliedSamples.has("A"));
        expect(column(host.stores.get("sums"), "sum")).toEqual([6]);
        expect(binding.staleSamples.has("A")).toBe(true);
        release();
    });

    test("a sample that fails is reported, even when no sample has rows yet", async () => {
        const { project } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        const pullZ = project.pull("sums", "Z");
        await until(() => binding.status === "error");
        expect(binding.error).toContain("Z");
        pullZ();
        release();
    });

    test("a writer added while a sample is held computes for it", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        const pullA = project.pull("sums", "A");
        await until(() => binding.appliedSamples.has("A"));
        runtime.addNode(doubleNode());
        await until(() => column(host.stores.get("sums"), "double")[0] === 12);
        pullA();
        release();
    });

    test("keeps the old rows of a sample nothing pulls after an edit, marked out of date", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const pullA = project.pull("sums", "A");
        await until(() => binding.appliedSamples.has("A"));
        pullA();
        runtime.setParams("sum", { scale: 10 });
        await until(() => binding.staleSamples.has("A"));
        expect(column(host.stores.get("sums"), "sum")).toEqual([6]);
        // pulled again, it recomputes and is current
        const again = project.pull("sums", "A");
        await until(() => !binding.staleSamples.has("A") && column(host.stores.get("sums"), "sum")[0] === 60);
        again();
        release();
    });

    test("switched to other cells, holds only their samples", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const pulls = ["A", "B"].map((s) => project.pull("sums", s));
        await until(() => binding.appliedSamples.size === 2);
        for (const p of pulls) p();
        runtime.replaceNode(onOtherCells(sumNode()));
        const pullD = project.pull("sums", "D");
        await until(() => binding.appliedSamples.has("D"));
        expect(column(host.stores.get("sums"), "sample")).toEqual(["D"]);
        expect([...binding.appliedSamples.keys()]).toEqual(["D"]);
        expect(binding.staleSamples.size).toBe(0);
        pullD();
        release();
    });

    test("a binding made after a switch of cells takes none of the old cells' samples", async () => {
        const { project, runtime, host } = setup(sumNode());
        const first = project.acquire("sums");
        const pullA = project.pull("sums", "A");
        await until(() => first.binding.appliedSamples.has("A"));
        pullA();
        first.release();
        runtime.replaceNode(onOtherCells(sumNode()));
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        expect(host.stores.get("sums")?.size).toBe(0);
        const pullE = project.pull("sums", "E");
        await until(() => binding.appliedSamples.has("E"));
        expect(column(host.stores.get("sums"), "sum")).toEqual([50]);
        pullE();
        release();
    });

    test("a sample still pulled when the cells switch leaves the table", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const pullA = project.pull("sums", "A");
        await until(() => binding.appliedSamples.has("A"));
        runtime.replaceNode(onOtherCells(sumNode()));
        const pullD = project.pull("sums", "D");
        await until(() => binding.appliedSamples.has("D"));
        expect(column(host.stores.get("sums"), "sample")).toEqual(["D"]);
        // nor is it reported as a sample the other cells lack
        expect(binding.error).toBeUndefined();
        pullA();
        expect(column(host.stores.get("sums"), "sample")).toEqual(["D"]);
        pullD();
        release();
    });

    test("a sample of the same name in the new cells, pulled again while still held, is theirs", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const held = project.pull("sums", "A");
        await until(() => binding.appliedSamples.has("A"));
        expect(column(host.stores.get("sums"), "sum")).toEqual([6]);
        runtime.replaceNode(onOtherCells(sumNode(), "twin"));
        const again = project.pull("sums", "A");
        await until(() => column(host.stores.get("sums"), "sum")[0] === 100);
        expect(binding.staleSamples.size).toBe(0);
        // the first holder letting go leaves the new pull's rows
        held();
        expect(column(host.stores.get("sums"), "sum")).toEqual([100]);
        again();
        release();
    });

    test("a sample taken out of scope leaves the table", async () => {
        const { project, runtime, host } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const pulls = ["A", "B"].map((s) => project.pull("sums", s));
        await until(() => binding.appliedSamples.size === 2);
        for (const p of pulls) p();
        runtime.replaceNode(sumNode(1, ["B"]));
        await until(() => binding.appliedSamples.size === 1);
        expect(column(host.stores.get("sums"), "sample")).toEqual(["B"]);
        release();
    });

    test("a writer over some samples leaves the others' columns empty", async () => {
        const { project, host } = setup(sumNode(), doubleNode(["A"]));
        const { binding, release } = project.acquire("sums");
        const pulls = ["A", "B"].map((s) => project.pull("sums", s));
        await until(() => binding.appliedSamples.size === 2);
        expect(Array.from(host.stores.get("sums")?.columnIndex.double?.data ?? [])).toEqual([12, Number.NaN]);
        for (const p of pulls) p();
        release();
    });
});

/** A view with one puller in it, as one chart would be: its pulls, answered through the puller. */
function onePuller(project: ProjectComputed, limitMs?: number, concurrency?: number) {
    const view = new ViewPulls(project, limitMs, concurrency);
    const puller = view.puller();
    return {
        set: (wanted: readonly WantedSamples[], visibilityKnown?: boolean) => puller.set(wanted, visibilityKnown),
        get ask(): PullAsk | undefined {
            return puller.ask;
        },
        confirm: () => puller.confirm(),
        dismiss: () => puller.dismiss(),
        resetApprovals: () => view.resetApprovals(),
        dispose: () => {
            puller.dispose();
            view.dispose();
        },
    };
}

describe("a view's pulls", () => {
    test("measure on one sample, then pull what fits the budget, and ask above it", async () => {
        const { project, runtime } = setup(sumNode());
        const { binding, release } = project.acquire("sums");
        const pulls = onePuller(project, 10_000);
        pulls.set([{ table: "sums", samples: ["A", "B", "C"] }]);
        // nothing known of the cost: the first sample alone
        await until(() => binding.appliedSamples.has("A"));
        // fast samples: the rest fit
        await until(() => binding.appliedSamples.size === 3);
        expect(pulls.ask).toBeUndefined();

        // an edit that the estimate says is slow asks, and recomputes nothing until it is answered
        const tight = onePuller(project, 0);
        pulls.dispose();
        calls.length = 0;
        // a measured cost: every sample estimated above the zero budget
        runInAction(() => {
            for (const [, run] of runtime.sampleRuns("sum")) run.lastRunMs = 5;
        });
        tight.set([{ table: "sums", samples: ["A", "B"] }]);
        runtime.setParams("sum", { scale: 2 });
        await until(() => tight.ask !== undefined);
        expect(tight.ask).toMatchObject({ samples: 2, tables: ["sums"], declined: false });
        expect(calls).toEqual([]);
        // the go-ahead holds while the view scrolls
        tight.confirm();
        tight.set([{ table: "sums", samples: ["A", "B", "C"] }]);
        await until(() => calls.length === 3);
        expect(tight.ask).toBeUndefined();
        tight.dispose();
        release();
    });

    test("compute a few samples at a time, and never withdraw one granted as the estimate rises", async () => {
        gate.open = Promise.withResolvers<void>();
        gate.running = 0;
        gate.most = 0;
        const { project, runtime } = setup({
            id: "slow",
            op: "slow",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: partition(),
            output: { kind: "datasource", name: "slow", key: "id", columns: [{ field: "id", datatype: "unique" }] },
        });
        const pulls = onePuller(project, 10_000, 2);
        pulls.set([{ table: "slow", samples: ["A", "B", "C"] }]);
        // the first, alone, to measure
        await until(() => gate.running === 1);
        // B and C start as soon as A is in: they wait on the next gate
        const first = gate.open;
        gate.open = Promise.withResolvers<void>();
        first.resolve();
        await settled(runtime, "slow", "A");
        // fits: B and C are granted, two at a time; then the estimate rises past the budget
        await until(() => gate.running === 2);
        runInAction(() => {
            const a = runtime.run("slow", "A");
            if (a) a.lastRunMs = 60_000;
        });
        await new Promise((r) => setTimeout(r, 20));
        expect(runtime.isObserved("slow", "B") && runtime.isObserved("slow", "C")).toBe(true);
        gate.open.resolve();
        await settled(runtime, "slow", "B");
        await settled(runtime, "slow", "C");
        expect(gate.most).toBe(2);
        expect(pulls.ask).toBeUndefined();
        pulls.dispose();
    });

    test("a failed measurement leaves another sample to measure", async () => {
        const { project, runtime } = setup(sumNode());
        const pulls = onePuller(project);
        pulls.set([{ table: "sums", samples: ["Z", "A", "B"] }]);
        await settled(runtime, "sum", "Z");
        expect(runtime.run("sum", "Z")?.status).toBe("error");
        await until(() => runtime.run("sum", "A")?.status === "done" && runtime.run("sum", "B")?.status === "done");
        pulls.dispose();
    });

    test("pull nothing that costs until the view knows what is in it", async () => {
        const { project } = setup(sumNode());
        const pulls = onePuller(project);
        pulls.set([{ table: "sums", samples: ["A", "B", "C"] }], false);
        await new Promise((r) => setTimeout(r, 20));
        expect(calls).toEqual([]);
        pulls.dispose();
    });

    test("'not now' keeps asking, quietly, until the params change", async () => {
        const { project, runtime } = setup(sumNode());
        const pullA = project.pull("sums", "A");
        await settled(runtime, "sum", "A");
        pullA();
        runInAction(() => {
            const run = runtime.run("sum", "A");
            if (run) run.lastRunMs = 5;
        });
        const pulls = onePuller(project, 0);
        pulls.set([{ table: "sums", samples: ["B", "C"] }]);
        await until(() => pulls.ask !== undefined);
        pulls.dismiss();
        await until(() => pulls.ask?.declined === true);
        runtime.setParams("sum", { scale: 3 });
        await until(() => pulls.ask?.declined === false);
        pulls.dispose();
    });
});

describe("pullers in one view", () => {
    test("share its budget: two that each fit alone ask together, and the ask waits for its answer", async () => {
        const { project, runtime } = setup(sumNode());
        const pullA = project.pull("sums", "A");
        await settled(runtime, "sum", "A");
        pullA();
        // 6 s a sample, one at a time: one sample fits the 10 s budget, two don't
        runInAction(() => {
            const run = runtime.run("sum", "A");
            if (run) run.lastRunMs = 6000;
        });
        const view = new ViewPulls(project, 10_000, 1);
        const one = view.puller();
        const two = view.puller();
        const idle = view.puller();
        one.set([{ table: "sums", samples: ["B"] }]);
        two.set([{ table: "sums", samples: ["C"] }]);
        expect(runtime.isObserved("sum", "B")).toBe(true);
        expect(runtime.isObserved("sum", "C")).toBe(false);
        expect(view.ask).toMatchObject({ samples: 1, tables: ["sums"], declined: false });
        // once B is in, C alone would fit: it still waits for the answer
        await settled(runtime, "sum", "B");
        await new Promise((r) => setTimeout(r, 20));
        expect(runtime.isObserved("sum", "C")).toBe(false);
        // one ask: each puller of the table shows it, none if the view shows it for all of them
        expect(one.ask).toEqual(view.ask);
        expect(two.ask).toEqual(view.ask);
        expect(idle.ask).toBeUndefined();
        const hide = view.showAsk();
        expect(one.ask).toBeUndefined();
        hide();
        expect(one.ask).toEqual(view.ask);
        // answered from either
        one.confirm();
        await settled(runtime, "sum", "C");
        expect(view.ask).toBeUndefined();
        view.dispose();
    });

    test("share its limit on what computes at once, and measure once", async () => {
        gate.open = Promise.withResolvers<void>();
        gate.running = 0;
        gate.most = 0;
        const { project, runtime } = setup({
            id: "slow",
            op: "slow",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: partition(),
            output: { kind: "datasource", name: "slow", key: "id", columns: [{ field: "id", datatype: "unique" }] },
        });
        const view = new ViewPulls(project, 10_000, 1);
        const one = view.puller();
        const two = view.puller();
        one.set([{ table: "slow", samples: ["A", "B"] }]);
        two.set([{ table: "slow", samples: ["C"] }]);
        // the first sample alone, to measure: not one per puller
        await until(() => gate.running === 1);
        expect(runtime.isObserved("slow", "C")).toBe(false);
        const first = gate.open;
        gate.open = Promise.withResolvers<void>();
        first.resolve();
        await settled(runtime, "slow", "A");
        // B and C both fit, but one at a time across the view
        await until(() => gate.running === 1);
        await new Promise((r) => setTimeout(r, 20));
        expect(gate.running).toBe(1);
        gate.open.resolve();
        await settled(runtime, "slow", "B");
        await settled(runtime, "slow", "C");
        expect(gate.most).toBe(1);
        view.dispose();
    });

    test("hold a sample while any of them shows it", async () => {
        const { project, runtime } = setup(sumNode());
        const view = new ViewPulls(project);
        const one = view.puller();
        const two = view.puller();
        one.set([{ table: "sums", samples: ["A"] }]);
        two.set([{ table: "sums", samples: ["A"] }]);
        await settled(runtime, "sum", "A");
        one.dispose();
        expect(runtime.isObserved("sum", "A")).toBe(true);
        two.dispose();
        expect(runtime.isObserved("sum", "A")).toBe(false);
        view.dispose();
    });
});

describe("a view that uses a partitioned table", () => {
    test("registers it empty, without a validation error, until a sample arrives", async () => {
        const { project, host } = setup(sumNode(1, ["B"]));
        const errors = vi.spyOn(console, "error").mockImplementation(() => {});
        const { binding, release } = project.acquire("sums");
        await binding.ready;
        expect(host.stores.get("sums")?.size).toBe(0);
        expect(errors).not.toHaveBeenCalled();
        release();
        errors.mockRestore();
    });

    test("pulls the samples in the node's scope, with nothing else on screen", async () => {
        const { project, runtime, host } = setup(sumNode(1, ["B"]));
        await project.prepareView(["cells", "sums"]);
        // charts on the table fill without a layer or dialog pulling it
        await until(() => host.stores.get("sums")?.size === 1);
        expect(column(host.stores.get("sums"), "sample")).toEqual(["B"]);
        expect(calls).toEqual([{ op: "sampleSum", sample: "B" }]);
        // the next view doesn't use it: its sample is released
        await project.prepareView(["cells"]);
        expect(runtime.isObserved("sum", "B")).toBe(false);
    });

    test("pulls every sample of its partition's datasource when the node names none", async () => {
        const { project, host } = setup(sumNode());
        await project.prepareView(["sums"]);
        await until(() => host.stores.get("sums")?.size === 3);
        expect(column(host.stores.get("sums"), "sample")).toEqual(["A", "B", "C"]);
        expect(project.viewPulls.ask).toBeUndefined();
    });

    test("follows an edit to the node's scope", async () => {
        const { project, runtime } = setup(sumNode(1, ["A"]));
        await project.prepareView(["sums"]);
        await settled(runtime, "sum", "A");
        const spec = runtime.spec("sum");
        if (!spec?.partition) throw new Error("no partition");
        project.replaceNode({ ...spec, partition: { ...spec.partition, only: ["C"] } });
        await settled(runtime, "sum", "C");
        expect(runtime.isObserved("sum", "A")).toBe(false);
        expect(runtime.isObserved("sum", "C")).toBe(true);
    });
});

describe("a go-ahead", () => {
    /** Sample A of `sums` computed, at a cost every other sample is estimated above a zero budget. */
    async function measured(...nodes: ComputedNodeSpec[]) {
        const ctx = setup(...nodes);
        const pullA = ctx.project.pull("sums", "A");
        await settled(ctx.runtime, "sum", "A");
        pullA();
        runInAction(() => {
            const run = ctx.runtime.run("sum", "A");
            if (run) run.lastRunMs = 5;
        });
        return { ...ctx, pulls: onePuller(ctx.project, 0) };
    }

    test("covers the tables the ask names, not one still measuring its first sample", async () => {
        gate.open = Promise.withResolvers<void>();
        gate.running = 0;
        const { runtime, pulls } = await measured(sumNode(), {
            id: "slow",
            op: "slow",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: partition(),
            output: { kind: "datasource", name: "slow", key: "id", columns: [{ field: "id", datatype: "unique" }] },
        });
        pulls.set([
            { table: "sums", samples: ["B", "C"] },
            { table: "slow", samples: ["A", "B", "C"] },
        ]);
        await until(() => pulls.ask !== undefined && gate.running === 1);
        expect(pulls.ask?.tables).toEqual(["sums"]);
        pulls.confirm();
        await settled(runtime, "sum", "B");
        await settled(runtime, "sum", "C");
        // only its measuring sample: the rest wait for an estimate, and an ask of their own
        expect(runtime.isObserved("slow", "A")).toBe(true);
        expect(runtime.isObserved("slow", "B")).toBe(false);
        gate.open.resolve();
        pulls.dispose();
    });

    test("does not carry into another view", async () => {
        const { runtime, pulls } = await measured(sumNode());
        pulls.set([{ table: "sums", samples: ["B"] }]);
        await until(() => pulls.ask !== undefined);
        pulls.confirm();
        await settled(runtime, "sum", "B");
        pulls.resetApprovals();
        pulls.set([{ table: "sums", samples: ["B", "C"] }]);
        // B is computed, so free; C asks again
        await until(() => pulls.ask?.samples === 1);
        expect(runtime.isObserved("sum", "B")).toBe(true);
        expect(runtime.isObserved("sum", "C")).toBe(false);
        pulls.dispose();
    });

    test("does not cover samples added to the node's scope after it", async () => {
        const { project, runtime, pulls } = await measured(sumNode(1, ["A", "B"]));
        pulls.set([{ table: "sums", samples: ["B", "C"] }]);
        await until(() => pulls.ask !== undefined);
        pulls.confirm();
        await settled(runtime, "sum", "B");
        const spec = runtime.spec("sum");
        if (!spec?.partition) throw new Error("no partition");
        project.replaceNode({ ...spec, partition: { ...spec.partition, only: ["A", "B", "C"] } });
        await until(() => pulls.ask?.samples === 1);
        expect(runtime.isObserved("sum", "C")).toBe(false);
        pulls.dispose();
    });
});

describe("a view's budget", () => {
    test("counts samples it granted unasked that are still computing", async () => {
        gate.open = Promise.withResolvers<void>();
        gate.running = 0;
        const { project, runtime } = setup(sumNode(), {
            id: "slow",
            op: "slow",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: partition(),
            output: { kind: "datasource", name: "slow", key: "id", columns: [{ field: "id", datatype: "unique" }] },
        });
        // both tables measured at 8 s a sample
        const measure = [project.pull("sums", "A"), project.pull("slow", "A")];
        gate.open.resolve();
        await settled(runtime, "sum", "A");
        await settled(runtime, "slow", "A");
        for (const release of measure) release();
        runInAction(() => {
            for (const id of ["sum", "slow"]) {
                const run = runtime.run(id, "A");
                if (run) run.lastRunMs = 8_000;
            }
        });
        gate.open = Promise.withResolvers<void>();
        const pulls = onePuller(project, 10_000, 4);
        // slow's two samples fit (8 s at once); sums' two would bring it to 16 s
        pulls.set([
            { table: "slow", samples: ["B", "C"] },
            { table: "sums", samples: ["B", "C"] },
        ]);
        await until(() => gate.running === 2);
        // re-planned while slow's samples compute: they still count
        await new Promise((r) => setTimeout(r, 20));
        expect(pulls.ask?.tables).toEqual(["sums"]);
        expect(runtime.isObserved("sum", "B")).toBe(false);
        gate.open.resolve();
        pulls.dispose();
    });
});

describe("a view closed with nothing in its place", () => {
    test("releases the samples it pulled", async () => {
        const { project, runtime } = setup(sumNode(1, ["B"]));
        await project.prepareView(["sums"]);
        await settled(runtime, "sum", "B");
        expect(runtime.isObserved("sum", "B")).toBe(true);
        await project.closeView();
        expect(runtime.isObserved("sum", "B")).toBe(false);
    });
});

describe("image inputs per sample", () => {
    const spec = (partition?: ComputedNodeSpec["partition"]): ComputedNodeSpec => ({
        id: "zonal",
        op: "zonalStats",
        opVersion: 2,
        inputs: {},
        params: {},
        output: { kind: "datasource", name: "t", key: "id", columns: [] },
        ...(partition ? { partition } : {}),
    });
    const imageEnv = (sample?: string) => {
        const read: { region: string; element: string; datasource?: string }[] = [];
        const env: InputEnv = {
            dataStore: () => cells(),
            domainEnv: () => {
                throw new Error("not used");
            },
            loadColumn: async () => {
                throw new Error("not used");
            },
            resolveFrame: async () => identityFrame(),
            image: (source, datasource) => {
                read.push({ ...source, ...(datasource ? { datasource } : {}) });
                return {
                    key: `image:${source.region}/${source.element}`,
                    load: async () => {
                        throw new Error("not loaded");
                    },
                };
            },
            ...(sample ? { sample } : {}),
        };
        return { env, read };
    };

    test("an image with no region is the element of each sample's store", () => {
        const { env, read } = imageEnv("B");
        bindInput({ kind: "image", element: "he" }, env, spec({ kind: "samples", datasource: "cells" }));
        expect(read).toEqual([{ region: "B", element: "he", datasource: "cells" }]);
    });

    test("an image naming its region reads that region in every sample", () => {
        const { env, read } = imageEnv("B");
        bindInput({ kind: "image", region: "A", element: "he" }, env, spec({ kind: "samples", datasource: "cells" }));
        expect(read).toEqual([{ region: "A", element: "he" }]);
    });

    test("an image with no region is refused for a node that runs once", () => {
        const { env } = imageEnv();
        expect(() => bindInput({ kind: "image", element: "he" }, env, spec())).toThrow(/does not run per sample/);
    });
});
