import { Matrix4 } from "@math.gl/core";
import { observable, runInAction, when } from "mobx";
import { afterEach, describe, expect, test } from "vitest";
import { z } from "zod/v4";
import type { DataType, LoadedDataColumn } from "@/charts/charts";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { ComputedNodeRun } from "@/computed/executor";
import { columnInput, frameInput, type InputEnv } from "@/computed/inputs";
import { defineOp } from "@/computed/ops";
import { ResultCache } from "@/computed/resultCache";
import type DataStore from "@/datastore/DataStore";
import { type AnalysisFrame, frameFromMatrix } from "@/spatial_stats/analysisFrame";
import { createStore } from "../datastore/dimensionHarness";

/**
 * `ComputedNodeRun`: keyed evaluation, the per-op cache, stale-while-revalidate and abort, with an op
 * whose runs the test resolves by hand.
 */

type Pending = { scale: number; sum: number; signal: AbortSignal; resolve(v: number): void };

function sumOp() {
    const runs: Pending[] = [];
    const op = defineOp({
        id: "sum",
        version: 1,
        params: z.object({ scale: z.number() }),
        run: {
            main: (ctx, inputs, { scale }) => {
                const data = columnInput(inputs, "x").data;
                const sum = Array.from(data, Number).reduce((a, b) => a + b, 0);
                frameInput(inputs, "frame");
                return new Promise<number>((resolve, reject) => {
                    runs.push({ scale, sum, signal: ctx.signal, resolve });
                    ctx.signal.addEventListener("abort", () => reject(ctx.signal.reason));
                });
            },
        },
    });
    return { op, runs, finish: (i: number) => runs[i].resolve(runs[i].sum * runs[i].scale) };
}

const identity = () => frameFromMatrix(new Matrix4().identity(), "µm", "a");
const frames = {
    value: identity(),
    set(f: AnalysisFrame) {
        this.value = f;
    },
};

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
        resolveFrame: async () => frames.value,
    };
}

const spec = (scale: number, opVersion = 1): ComputedNodeSpec => ({
    id: "n",
    op: "sum",
    opVersion,
    inputs: {
        x: { kind: "column", datasource: "test", field: "x" },
        frame: { kind: "frame", datasource: "test" },
    },
    params: { scale },
    output: { kind: "value", type: "number" },
});

const settle = () => new Promise((r) => setTimeout(r, 0));

let dispose: (() => void) | undefined;
afterEach(() => {
    dispose?.();
    frames.set(identity());
});

function setup() {
    const ds = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
    const { op, runs, finish } = sumOp();
    const run = new ComputedNodeRun(op, env(ds));
    const scale = observable.box(1);
    // anything else the spec reads: re-evaluates without changing the spec
    const tick = observable.box(0);
    dispose = run.track(() => {
        tick.get();
        return spec(scale.get());
    });
    const setScale = (v: number) => runInAction(() => scale.set(v));
    const reevaluate = () => runInAction(() => tick.set(tick.get() + 1));
    return { ds, op, runs, finish, run, setScale, reevaluate };
}

describe("ComputedNodeRun", () => {
    test("runs, then serves an earlier key from the cache", async () => {
        const { runs, finish, run, setScale } = setup();
        await settle();
        expect(run.status).toBe("running");
        finish(0);
        await when(() => run.status === "done");
        expect(run.result).toBe(6);

        setScale(10);
        await settle();
        finish(1);
        await when(() => run.result === 60);

        setScale(1);
        await settle();
        expect(run.result).toBe(6);
        expect(run.status).toBe("done");
        expect(runs).toHaveLength(2);
    });

    test("keeps the last result, marked stale, while a newer key computes", async () => {
        const { finish, run, setScale } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");

        setScale(2);
        await settle();
        expect(run.status).toBe("running");
        expect(run.stale).toBe(true);
        expect(run.result).toBe(6);
        finish(1);
        await when(() => !run.stale);
        expect(run.result).toBe(12);
    });

    test("a newer key aborts the run in flight; the last one wins", async () => {
        const { runs, finish, run, setScale } = setup();
        await settle();
        setScale(2);
        await settle();
        setScale(3);
        await settle();
        expect(runs.map((r) => r.signal.aborted)).toEqual([true, true, false]);
        finish(2);
        await when(() => run.status === "done");
        expect(run.result).toBe(18);
    });

    test("marks the result stale as soon as an input changes, before the new key is known", async () => {
        const { finish, run, setScale } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");
        setScale(2);
        // synchronously: inputs have not loaded yet
        expect(run.status).toBe("running");
        expect(run.stale).toBe(true);
        expect(run.result).toBe(6);
    });

    test("re-evaluating at the key already running joins that run", async () => {
        const { runs, finish, run, setScale, reevaluate } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");
        setScale(2);
        await settle();
        expect(runs).toHaveLength(2);
        reevaluate();
        await settle();
        expect(runs).toHaveLength(2);
        expect(runs[1].signal.aborted).toBe(false);
        finish(1);
        await when(() => run.status === "done");
        expect(run.result).toBe(12);
        expect(run.stale).toBe(false);
    });

    test("a change that leaves the key alone runs nothing", async () => {
        const { runs, finish, run, reevaluate } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");
        // same matrix and unit, different provenance: the same frame
        frames.set(frameFromMatrix(new Matrix4().identity(), "µm", "b"));
        reevaluate();
        await settle();
        expect(runs).toHaveLength(1);
        expect(run.status).toBe("done");
        expect(run.stale).toBe(false);
    });

    test("the frame is keyed by its matrix", async () => {
        const { runs, finish, run, reevaluate } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");
        frames.set(frameFromMatrix(new Matrix4().scale([2, 2, 2]), "µm", "a"));
        reevaluate();
        await settle();
        expect(runs).toHaveLength(2);
        expect(run.stale).toBe(true);
    });

    test("a column's data changing re-keys the node", async () => {
        const { ds, runs, finish, run } = setup();
        await settle();
        finish(0);
        await when(() => run.status === "done");
        ds.columnIndex.x?.data?.set([4, 5, 6]);
        ds.dataChanged(["x"]);
        await settle();
        expect(runs).toHaveLength(2);
        finish(1);
        await when(() => run.result === 15);
    });

    test("a node from a newer op version is an error, not a run", async () => {
        const ds = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
        const { op, runs } = sumOp();
        const run = new ComputedNodeRun(op, env(ds));
        dispose = run.track(() => spec(1, 2));
        await settle();
        expect(run.status).toBe("error");
        expect(run.error).toMatch(/newer MDV/);
        expect(runs).toHaveLength(0);
    });
});

describe("ResultCache", () => {
    test("drops the least recently used beyond its entry count", () => {
        const c = new ResultCache<number>(2);
        c.set("a", 1);
        c.set("b", 2);
        c.get("a");
        c.set("c", 3);
        expect([c.has("a"), c.has("b"), c.has("c")]).toEqual([true, false, true]);
    });

    test("stays within its byte budget, and keeps nothing larger than it", () => {
        const c = new ResultCache<number>(10, 100);
        c.set("a", 1, 60);
        c.set("b", 2, 60);
        expect([c.has("a"), c.has("b")]).toEqual([false, true]);
        c.set("huge", 3, 101);
        expect(c.has("huge")).toBe(false);
    });
});
