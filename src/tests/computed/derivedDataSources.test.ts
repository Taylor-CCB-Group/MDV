import { autorun } from "mobx";
import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { z } from "zod";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec } from "@/computed/computedSpec";
import {
    type DerivedDataSourceHost,
    observeDerivedRegistrations,
    ProjectComputed,
} from "@/computed/derivedDataSources";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import { pruneComputedNodes, usedByOtherViews } from "@/computed/pruneNodes";
import type DataStore from "@/datastore/DataStore";
import { identityFrame } from "@/spatial_stats/analysisFrame";
import { createStore, stubWorker } from "../datastore/dimensionHarness";
import { testOp } from "./testOp";

/**
 * Derived datasources: a node's table becomes a registered DataStore; a recompute of the same
 * size writes into it, one of another size replaces it.
 */

/** `n` rows: `id` = "r0", "r1", …, `v` = index × scale. Fails when `fail` is set. */
const rowsOp = testOp({
    name: "rows",
    version: 1,
    params: z.object({ n: z.number().int(), scale: z.number().default(1), fail: z.boolean().optional() }),
    run: {
        main: async (_ctx, _inputs, { n, scale, fail }): Promise<DerivedTable> => {
            if (fail) throw new Error("rows failed");
            return {
                size: n,
                columns: {
                    id: Array.from({ length: n }, (_, i) => `r${i}`),
                    v: Float32Array.from({ length: n }, (_, i) => i * scale),
                },
            };
        },
    },
});

const node = (params: { n: number; scale?: number; fail?: boolean }, name = "derived"): ComputedNodeSpec => ({
    id: `make_${name}`,
    op: "rows",
    opVersion: 1,
    inputs: {},
    params,
    output: {
        kind: "datasource",
        name,
        key: "id",
        columns: [
            { field: "id", datatype: "unique" },
            { field: "v", datatype: "double" },
        ],
    },
});

/**
 * Adds `w` = v × factor to the rows of the node it reads, joined on `id`, in reverse order and
 * without the first row unless `all` is set. Fails when `fail` is set.
 */
const extraOp = testOp({
    name: "extra",
    version: 1,
    params: z.object({ factor: z.number().default(1), all: z.boolean().default(false), fail: z.boolean().optional() }),
    run: {
        main: async (_ctx, inputs, { factor, all, fail }): Promise<DerivedTable> => {
            if (fail) throw new Error("extra failed");
            const input = inputs.rows;
            if (input?.kind !== "node") throw new Error("no rows");
            const t = input.value;
            if (!isDerivedTable(t) || !t.columns.id || !t.columns.v) throw new Error("rows are not a table");
            const ids = Array.from(t.columns.id, String).reverse();
            const vs = Array.from(t.columns.v, Number).reverse();
            const keep = all ? ids.length : ids.length - 1;
            return {
                size: keep,
                columns: { id: ids.slice(0, keep), w: Float64Array.from(vs.slice(0, keep), (v) => v * factor) },
            };
        },
    },
});

const extraNode = (params: { factor?: number; all?: boolean; fail?: boolean } = {}): ComputedNodeSpec => ({
    id: "extra_derived",
    op: "extra",
    opVersion: 1,
    inputs: { rows: { kind: "node", node: "make_derived" } },
    params,
    output: { kind: "datasource", name: "derived", key: "id", columns: [{ field: "w", datatype: "double" }] },
});

class FakeHost implements DerivedDataSourceHost {
    stores = new Map<string, DataStore>();
    replaced: { name: string; size: number }[] = [];
    /** When set, a replacement waits for the test to release it. */
    gate: Promise<void> | undefined;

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
        this.replaced.push({ name, size: store.size });
        await this.gate;
        this.stores.set(name, store);
    }
}

function env(): InputEnv {
    const ds = createStore(1, [{ field: "x", datatype: "double", data: [0] }]);
    return {
        dataStore: () => ds,
        domainEnv: () => {
            throw new Error("not used");
        },
        loadColumn: async (): Promise<LoadedDataColumn<DataType>> => {
            throw new Error("not used");
        },
        resolveFrame: async () => identityFrame("µm"),
    };
}

let project: ProjectComputed | undefined;
beforeEach(() => {
    stubWorker();
});
afterEach(() => {
    project?.dispose();
    vi.unstubAllGlobals();
});

/** The host's maps are not observable, so poll rather than `when`. */
const until = (fn: () => boolean) =>
    vi.waitFor(() => {
        if (!fn()) throw new Error("not yet");
    });

function setup(...nodes: ComputedNodeSpec[]) {
    const ops = new Map<string, AnyComputedOp>([
        [rowsOp.name, rowsOp],
        [extraOp.name, extraOp],
    ]);
    // results are cached per op across tests; a fresh cache keeps each test's runs its own
    rowsOp.cache.clear();
    extraOp.cache.clear();
    const runtime = new ComputedGraphRuntime(env(), (id) => ops.get(id));
    runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
    const host = new FakeHost();
    project = new ProjectComputed(runtime, host);
    return { runtime, host, project };
}

const values = (store: DataStore | undefined, field: string) => Array.from(store?.columnIndex[field]?.data ?? []);

describe("derived datasources", () => {
    test("the first result registers a store with the node's rows", async () => {
        const { host, project } = setup(node({ n: 3, scale: 2 }));
        await project.acquire("derived").binding.ready;
        const store = host.stores.get("derived");
        expect(store?.size).toBe(3);
        expect(values(store, "v")).toEqual([0, 2, 4]);
        expect(store?.columnIndex.id?.getValue(2)).toBe("r2");
    });

    test("a recompute of the same size is written into the store, as a data change", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        const b = project.acquire("derived").binding;
        await b.ready;
        const store = host.stores.get("derived");
        const version = store?.columnVersion("v");
        runtime.setParams("make_derived", { scale: 10 });
        await until(() => values(host.stores.get("derived"), "v")[2] === 20);
        expect(host.stores.get("derived")).toBe(store);
        expect(host.replaced).toEqual([]);
        expect(store?.columnVersion("v")).not.toBe(version);
        expect(store?.columnIndex.v?.minMax).toEqual([0, 20]);
    });

    test("a recompute of another size replaces the store", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        await project.acquire("derived").binding.ready;
        const first = host.stores.get("derived");
        runtime.setParams("make_derived", { n: 5 });
        await until(() => host.stores.get("derived")?.size === 5);
        expect(host.stores.get("derived")).not.toBe(first);
        expect(host.replaced).toEqual([{ name: "derived", size: 5 }]);
    });

    test("while a replacement is in progress, only the newest waiting result is applied", async () => {
        const { runtime, host, project } = setup(node({ n: 1 }));
        await project.acquire("derived").binding.ready;
        const gate = Promise.withResolvers<void>();
        host.gate = gate.promise;
        runtime.setParams("make_derived", { n: 2 });
        await until(() => host.replaced.length === 1);
        runtime.setParams("make_derived", { n: 3 });
        await new Promise((r) => setTimeout(r, 0));
        runtime.setParams("make_derived", { n: 4 });
        await new Promise((r) => setTimeout(r, 0));
        host.gate = undefined;
        gate.resolve();
        await until(() => host.stores.get("derived")?.size === 4);
        expect(host.replaced.map((r) => r.size)).toEqual([2, 4]);
    });

    test("a node that fails before its first result leaves the datasource unregistered", async () => {
        const { host, project } = setup(node({ n: 3, fail: true }));
        const b = project.acquire("derived").binding;
        await expect(b.ready).rejects.toThrow(/rows failed/);
        expect(b.status).toBe("error");
        expect(host.stores.has("derived")).toBe(false);
    });

    test("a failure while a replacement is applied is not cleared when it finishes", async () => {
        const { runtime, host, project } = setup(node({ n: 2 }));
        const { binding } = project.acquire("derived");
        await binding.ready;
        let release = () => {};
        host.gate = new Promise<void>((resolve) => {
            release = resolve;
        });
        runtime.setParams("make_derived", { n: 3 });
        await until(() => host.replaced.length === 1);
        runtime.setParams("make_derived", { n: 3, fail: true });
        await until(() => binding.status === "error");
        release();
        await until(() => host.stores.get("derived")?.size === 3);
        await new Promise((r) => setTimeout(r, 0));
        expect(binding.status).toBe("error");
        expect(binding.error).toContain("rows failed");
    });

    test("a later failure keeps the last good store", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        const b = project.acquire("derived").binding;
        await b.ready;
        runtime.setParams("make_derived", { fail: true });
        await until(() => b.status === "error");
        expect(host.stores.get("derived")?.size).toBe(3);
    });

    test("a binding stopped before its first result settles ready, so no caller waits forever", async () => {
        const { project } = setup(node({ n: 3 }));
        const held = project.acquire("derived");
        held.release();
        await expect(held.binding.ready).rejects.toThrow(/removed before/);
    });

    test("a new binding whose first result fails settles ready, though an older store stays", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        const first = project.acquire("derived");
        await first.binding.ready;
        first.release();
        runtime.setParams("make_derived", { fail: true });
        const again = project.acquire("derived").binding;
        await expect(again.ready).rejects.toThrow(/rows failed/);
        expect(host.stores.get("derived")?.size).toBe(3);
    });

    test("a view computes the derived datasources it uses, and releases those it stops using", async () => {
        const { runtime, host, project } = setup(node({ n: 2 }, "a"), node({ n: 3 }, "b"));
        await project.prepareView(["cells", "a"]);
        expect(host.stores.get("a")?.size).toBe(2);
        expect(host.stores.has("b")).toBe(false);
        expect(runtime.isObserved("make_b")).toBe(false);

        await project.prepareView(["b"]);
        expect(host.stores.get("b")?.size).toBe(3);
        expect(runtime.isObserved("make_a")).toBe(false);
        // left registered, with its last rows, for a view that names it later
        expect(host.stores.has("a")).toBe(true);
    });

    test("a view whose derived datasource fails still loads", async () => {
        const { host, project } = setup(node({ n: 2, fail: true }));
        await project.prepareView(["derived"]);
        expect(host.stores.has("derived")).toBe(false);
    });

    test("holds are counted: the node is followed until the last one is released", async () => {
        const { runtime, project } = setup(node({ n: 2 }));
        const a = project.acquire("derived");
        const b = project.acquire("derived");
        expect(b.binding).toBe(a.binding);
        await a.binding.ready;
        a.release();
        a.release(); // twice is once
        expect(runtime.isObserved("make_derived")).toBe(true);
        b.release();
        expect(runtime.isObserved("make_derived")).toBe(false);
        expect(project.binding("derived")).toBeUndefined();
    });

    test("a view's hold and another's are independent", async () => {
        const { runtime, project } = setup(node({ n: 2 }));
        const layer = project.acquire("derived");
        await project.prepareView(["derived"]);
        await project.prepareView([]);
        expect(runtime.isObserved("make_derived")).toBe(true);
        layer.release();
        expect(runtime.isObserved("make_derived")).toBe(false);
    });

    test("the applied result is the one the store holds", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        const { binding } = project.acquire("derived");
        await binding.ready;
        expect(binding.applied?.size).toBe(3);
        runtime.setParams("make_derived", { n: 5 });
        await until(() => binding.applied?.size === 5);
        expect(host.stores.get("derived")?.size).toBe(5);
    });

    test("create adds the node and computes its datasource", async () => {
        const { runtime, host, project } = setup();
        await project.create(node({ n: 4 }));
        expect(runtime.spec("make_derived")).toBeDefined();
        expect(host.stores.get("derived")?.size).toBe(4);
    });

    test("removing a node unregisters the table nothing writes any more, and frees the name", async () => {
        const { runtime, host, project } = setup(node({ n: 2 }));
        const held = project.acquire("derived");
        await held.binding.ready;
        expect(project.removeNodes(["make_derived"])).toEqual(["make_derived"]);
        expect(runtime.spec("make_derived")).toBeUndefined();
        expect(project.isDerived("derived")).toBe(false);
        expect(project.binding("derived")).toBeUndefined();
        expect(host.stores.has("derived")).toBe(false);
        held.release(); // the layer's late release is harmless
    });

    test("a node replaced to write another table registers it, and the old one goes with its name", async () => {
        const { host, project } = setup(node({ n: 2 }));
        const old = project.acquire("derived");
        await old.binding.ready;
        project.replaceNode({ ...node({ n: 3 }, "renamed"), id: "make_derived" });
        expect(project.isDerived("derived")).toBe(false);
        expect(project.binding("derived")).toBeUndefined();
        expect(host.stores.has("derived")).toBe(false);
        // as a layer does: hold the new name, then release the old
        const held = project.acquire("renamed");
        old.release();
        await held.binding.ready;
        expect(host.stores.get("renamed")?.size).toBe(3);
        held.release();
    });

    test("registering and removing a derived datasource can be observed by lookups", async () => {
        const seen: number[] = [];
        const stop = autorun(() => {
            seen.push(observeDerivedRegistrations());
        });
        const { project } = setup(node({ n: 2 }));
        const held = project.acquire("derived");
        await held.binding.ready;
        expect(seen).toHaveLength(2);
        project.removeNodes(["make_derived"]);
        expect(seen).toHaveLength(3);
        held.release();
        stop();
    });

    test("pruning keeps everything when a view cannot be read", async () => {
        const { runtime, project } = setup(node({ n: 2 }));
        const removed = await pruneComputedNodes(project, ["make_derived"], {
            currentView: () => ({ initialCharts: {} }),
            otherViews: async () => [undefined],
        });
        expect(removed).toEqual([]);
        expect(runtime.spec("make_derived")).toBeDefined();
    });

    test("pruning removes a node no view uses", async () => {
        const { runtime, project } = setup(node({ n: 2 }));
        const removed = await pruneComputedNodes(project, ["make_derived"], {
            currentView: () => ({ initialCharts: {} }),
            otherViews: async () => [{ initialCharts: {} }],
        });
        expect(removed).toEqual(["make_derived"]);
        expect(runtime.spec("make_derived")).toBeUndefined();
    });

    test("another view as saved uses a node whose table is its pane, and an unreadable one may", async () => {
        const { project } = setup(node({ n: 2 }));
        const views = (...others: ({ dataSources: Record<string, unknown> } | undefined)[]) => ({
            currentView: () => ({}),
            otherViews: async () => others,
        });
        expect(await usedByOtherViews(project, ["make_derived"], views({ dataSources: { derived: {} } }))).toEqual({
            used: ["make_derived"],
            unreadable: false,
        });
        expect(await usedByOtherViews(project, ["make_derived"], views({ dataSources: {} }))).toEqual({
            used: [],
            unreadable: false,
        });
        expect(await usedByOtherViews(project, ["make_derived"], views(undefined))).toEqual({
            used: [],
            unreadable: true,
        });
    });

    test("two nodes writing one table are joined on its key", async () => {
        const { host, project } = setup(node({ n: 3, scale: 2 }), extraNode({ factor: 10 }));
        const { binding } = project.acquire("derived");
        await binding.ready;
        const store = host.stores.get("derived");
        expect(store?.columns.map((c) => c.field)).toEqual(["id", "v", "w"]);
        // r0 has no `w` row; the others are matched by id, not by position
        expect(values(store, "v")).toEqual([0, 2, 4]);
        expect(values(store, "w").map((w) => (Number.isNaN(w) ? "NaN" : w))).toEqual(["NaN", 20, 40]);
        // the base node's own result: what an element's geometry is read from
        expect(binding.applied?.columns.id).toEqual(["r0", "r1", "r2"]);
        expect(binding.applied?.columns.w).toBeUndefined();
    });

    test("a joined table waits for every writer, then follows edits to either", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }), extraNode({ all: true }));
        await project.acquire("derived").binding.ready;
        runtime.setParams("make_derived", { n: 4 });
        await until(() => host.stores.get("derived")?.size === 4);
        // the replaced store already has the joiner's columns for the new rows
        expect(values(host.stores.get("derived"), "w")).toEqual([0, 1, 2, 3]);
        expect(host.replaced).toEqual([{ name: "derived", size: 4 }]);
        runtime.setParams("extra_derived", { factor: 3 });
        await until(() => values(host.stores.get("derived"), "w")[3] === 9);
        expect(host.replaced).toHaveLength(1);
    });

    test("a node added to a table already bound joins it", async () => {
        const { runtime, host, project } = setup(node({ n: 2 }));
        await project.acquire("derived").binding.ready;
        runtime.addNode(extraNode({ all: true, factor: 5 }));
        await until(() => host.stores.get("derived")?.columnIndex.w !== undefined);
        expect(values(host.stores.get("derived"), "w")).toEqual([0, 5]);
        expect(runtime.isObserved("extra_derived")).toBe(true);
        project.removeNodes(["extra_derived"]);
        await until(() => host.stores.get("derived")?.columnIndex.w === undefined);
        expect(host.stores.get("derived")?.size).toBe(2);
    });

    test("a joining node that fails leaves its columns empty and reports it", async () => {
        const { host, project } = setup(node({ n: 2 }), extraNode({ fail: true }));
        const { binding } = project.acquire("derived");
        await binding.ready;
        expect(values(host.stores.get("derived"), "v")).toEqual([0, 1]);
        expect(values(host.stores.get("derived"), "w").every(Number.isNaN)).toBe(true);
        expect(binding.status).toBe("error");
        expect(binding.error).toMatch(/extra failed/);
    });
});

describe("taking the stored analyses", () => {
    /** A store whose stored versions replace `remove` with `add`. */
    const storedAs = (remove: string[], add: ComputedNodeSpec[]) => ({
        save: vi.fn(),
        reload: async (
            _ids: string[],
            _graph: unknown,
            apply: (r: string[], a: ComputedNodeSpec[]) => string | undefined,
        ) => {
            const refused = apply(remove, add);
            return refused === undefined ? { ok: true as const } : { ok: false as const, message: refused };
        },
        revert: vi.fn(),
        analyses: () => [],
        hasChanges: () => false,
    });
    const load = (runtime: ComputedGraphRuntime) => ({ graph: runtime.toJSON(), analyses: [], legacyNotice: false });

    test("an analysis deleted elsewhere leaves the runtime, and its table is unregistered", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }), extraNode());
        await project.acquire("derived").binding.ready;
        project.attachAnalyses(storedAs(["make_derived", "extra_derived"], []), load(runtime));
        expect(await project.reloadAnalyses(["a1"])).toEqual({ ok: true });
        expect(runtime.toJSON().nodes).toEqual([]);
        expect(host.stores.has("derived")).toBe(false);
    });

    test("a reload that would leave a node reading a removed one is refused, changing nothing", async () => {
        const { runtime, project } = setup(node({ n: 3 }), extraNode());
        project.attachAnalyses(storedAs(["make_derived"], []), load(runtime));
        const result = await project.reloadAnalyses(["a1"]);
        expect(result.ok).toBe(false);
        expect(
            runtime
                .toJSON()
                .nodes.map((n) => n.id)
                .sort(),
        ).toEqual(["extra_derived", "make_derived"]);
    });

    test("a table the view shows keeps its binding through a reload, and shows the stored rows", async () => {
        const { runtime, host, project } = setup(node({ n: 3 }));
        await project.prepareView(["derived"]);
        project.attachAnalyses(storedAs(["make_derived"], [node({ n: 5 })]), load(runtime));
        expect(await project.reloadAnalyses(["a1"])).toEqual({ ok: true });
        expect(project.binding("derived")).toBeDefined();
        await until(() => host.stores.get("derived")?.size === 5);
    });
});

describe("saving the analyses a view was saved with", () => {
    const recording = (result: { ok: boolean }) => {
        const saved: unknown[] = [];
        const store = {
            save: async (graph: unknown) => {
                saved.push(graph);
                return result.ok
                    ? { ok: true as const, committed: true }
                    : { ok: false as const, kind: "error" as const, message: "no" };
            },
            reload: vi.fn(),
            revert: vi.fn(),
            analyses: () => [],
            hasChanges: () => true,
        };
        return { saved, store };
    };

    test("a save commits the graph captured with the view, not a later one", async () => {
        const { runtime, project } = setup(node({ n: 3 }));
        const { saved, store } = recording({ ok: true });
        project.attachAnalyses(store, { graph: runtime.toJSON(), analyses: [], legacyNotice: false });
        project.captureForSave();
        runtime.setParams("make_derived", { n: 5 });
        await project.saveAnalyses();
        expect(saved).toEqual([{ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [node({ n: 3 })] }]);
    });

    test("while its save is in flight the captured graph isn't unsaved; once it fails, it is again", async () => {
        const { runtime, project } = setup(node({ n: 3 }));
        const { store } = recording({ ok: false });
        project.attachAnalyses(store, { graph: runtime.toJSON(), analyses: [], legacyNotice: false });
        expect(project.hasUnsavedAnalyses()).toBe(true);
        project.captureForSave();
        expect(project.hasUnsavedAnalyses()).toBe(false);
        await project.saveAnalyses();
        expect(project.hasUnsavedAnalyses()).toBe(true);
    });
});
