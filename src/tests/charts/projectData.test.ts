import { observable, reaction, runInAction } from "mobx";
import { afterEach, describe, expect, test } from "vitest";
import { z } from "zod";
import { chartManagerProjectData } from "@/charts/projectData";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import type { DerivedTable } from "@/computed/derivedTable";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import type DataStore from "@/datastore/DataStore";
import { testOp } from "../computed/testOp";
import { createStore } from "../datastore/dimensionHarness";

type FakeRecord = { name: string; dataStore: DataStore; derived?: boolean };

/** a store with no columns: ProjectData reads only which store a datasource has */
function store(_name: string, size = 3) {
    return createStore(size, []);
}

/** ChartManager's datasource list as it keeps it: shallow observable, changed in place. */
function fakeChartManager(...records: FakeRecord[]) {
    return observable({ dataSources: records }, { dataSources: observable.shallow });
}

describe("ProjectData backed by ChartManager", () => {
    test("lists the datasources with their origin and store", () => {
        const cells = store("cells");
        const patches = store("patches");
        const data = chartManagerProjectData(
            fakeChartManager(
                { name: "cells", dataStore: cells },
                { name: "patches", dataStore: patches, derived: true },
            ),
        );
        expect(data.dataSources.map(({ name, origin, dataStore }) => ({ name, origin, dataStore }))).toEqual([
            { name: "cells", origin: { kind: "stored" }, dataStore: cells },
            { name: "patches", origin: { kind: "derived" }, dataStore: patches },
        ]);
        expect(data.get("patches")?.dataStore).toBe(patches);
        expect(data.get("genes")).toBeUndefined();
    });

    test("is one object per ChartManager, with one entry per datasource", () => {
        const cm = fakeChartManager({ name: "cells", dataStore: store("cells") });
        const data = chartManagerProjectData(cm);
        expect(chartManagerProjectData(cm)).toBe(data);
        expect(data.get("cells")).toBe(data.dataSources[0]);
        expect(data.dataSources[0]).toBe(data.dataSources[0]);
    });

    test("a datasource added or removed later is observed", () => {
        const cm = fakeChartManager({ name: "cells", dataStore: store("cells") });
        const data = chartManagerProjectData(cm);
        const seen: string[][] = [];
        const dispose = reaction(
            () => data.dataSources.map(({ name }) => name),
            (names) => seen.push(names),
        );
        runInAction(() => cm.dataSources.push({ name: "patches", dataStore: store("patches"), derived: true }));
        runInAction(() => cm.dataSources.splice(0, 1));
        dispose();
        expect(seen).toEqual([["cells", "patches"], ["patches"]]);
    });

    test("a replaced store is seen through the entry", () => {
        const record = observable(
            { name: "patches", dataStore: store("patches", 2), derived: true },
            { dataStore: observable.ref },
        );
        const entry = chartManagerProjectData(fakeChartManager(record)).get("patches");
        const seen: number[] = [];
        const dispose = reaction(
            () => entry?.dataStore.size,
            (size) => size !== undefined && seen.push(size),
        );
        runInAction(() => {
            record.dataStore = store("patches", 5);
        });
        dispose();
        expect(seen).toEqual([5]);
    });
});

describe("ProjectData's derived datasources, with the project's computed graph", () => {
    const notUsed = (): never => {
        throw new Error("not used");
    };
    const env: InputEnv = { dataStore: notUsed, domainEnv: notUsed, loadColumn: notUsed, resolveFrame: notUsed };
    /** Whether the statistics writer fails, as a zonal-stats node can while the grid succeeds. */
    let statsFail = false;
    const rowsOp = testOp({
        name: "rows",
        version: 1,
        params: z.object({}),
        run: { main: async (): Promise<DerivedTable> => ({ size: 2, columns: { id: ["a", "b"] } }) },
    });
    const statsOp = testOp({
        name: "stats",
        version: 1,
        params: z.object({}),
        run: {
            main: async (): Promise<DerivedTable> => {
                if (statsFail) throw new Error("no image");
                return { size: 2, columns: { id: ["a", "b"], mean: [1, 2] } };
            },
        },
    });
    const perSampleOp = testOp({
        name: "perSample",
        version: 1,
        perSample: true,
        params: z.object({}),
        run: { main: async (): Promise<DerivedTable> => ({ size: 0, columns: { id: [] } }) },
    });
    const ops = new Map<string, AnyComputedOp>([rowsOp, statsOp, perSampleOp].map((op) => [op.name, op]));

    const nodes: ComputedNodeSpec[] = [
        {
            id: "grid",
            op: "rows",
            opVersion: 1,
            inputs: {},
            params: {},
            output: { kind: "datasource", name: "patches", key: "id", columns: [{ field: "id", datatype: "unique" }] },
        },
        {
            id: "stats",
            op: "stats",
            opVersion: 1,
            inputs: { rows: { kind: "node", node: "grid" } },
            params: {},
            output: {
                kind: "datasource",
                name: "patches",
                key: "id",
                columns: [{ field: "mean", datatype: "double" }],
            },
        },
        {
            id: "per_sample",
            op: "perSample",
            opVersion: 1,
            inputs: {},
            params: {},
            partition: { kind: "samples", datasource: "cells" },
            output: {
                kind: "datasource",
                name: "sample_patches",
                key: "id",
                columns: [{ field: "id", datatype: "unique" }],
            },
        },
    ];

    let project: ProjectComputed | undefined;
    afterEach(() => {
        project?.dispose();
        project = undefined;
        statsFail = false;
    });

    /** ChartManager as it registers derived datasources: in its own observable list. */
    function setup() {
        for (const op of ops.values()) op.cache.clear();
        const runtime = new ComputedGraphRuntime(env, (id) => ops.get(id));
        const loaded = runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
        if (!loaded.ok) throw new Error(runtime.loadError);
        const dataSources = observable.array<FakeRecord>([{ name: "cells", dataStore: store("cells") }], {
            deep: false,
        });
        const host: DerivedDataSourceHost = {
            derivedDataStore: (name) => dataSources.find((ds) => ds.name === name)?.dataStore,
            addDerivedDataSource: (dataStore) =>
                runInAction(() => dataSources.push({ name: dataStore.name, dataStore, derived: true })),
            replaceDataStore: async (name, dataStore) => {
                const i = dataSources.findIndex((ds) => ds.name === name);
                runInAction(() => dataSources.splice(i, 1, { name, dataStore, derived: true }));
            },
            removeDerivedDataSource: (name) =>
                runInAction(() => dataSources.replace(dataSources.filter((ds) => ds.name !== name))),
        };
        project = new ProjectComputed(runtime, host);
        return { data: chartManagerProjectData({ dataSources, computed: project }), dataSources };
    }

    test("lists the ones not computed yet, and which are computed per sample", () => {
        const { data } = setup();
        expect(data.uncomputed).toEqual([
            { name: "patches", columnCount: 2, perSample: false },
            { name: "sample_patches", columnCount: 1, perSample: true },
        ]);
    });

    test("compute registers the table with its rows and every writer's columns", async () => {
        const { data } = setup();
        const seen: string[][] = [];
        const dispose = reaction(
            () => data.uncomputed.map(({ name }) => name),
            (names) => seen.push(names),
        );
        await data.compute("patches");
        dispose();
        const patches = data.get("patches");
        expect(patches?.origin).toEqual({ kind: "derived" });
        expect(patches?.dataStore.size).toBe(2);
        expect(patches?.dataStore.columnIndex.mean).toBeDefined();
        expect(patches?.error).toBeUndefined();
        expect(seen).toEqual([["sample_patches"]]);
    });

    test("a writer that fails rejects compute, and the partial table says why until a retry succeeds", async () => {
        const { data } = setup();
        statsFail = true;
        await expect(data.compute("patches")).rejects.toThrow("no image");
        // the grid's rows are registered, the statistics' columns are not filled
        expect(data.get("patches")?.dataStore.size).toBe(2);
        expect(data.get("patches")?.error).toContain("no image");
        statsFail = false;
        await data.compute("patches");
        expect(data.get("patches")?.error).toBeUndefined();
    });

    test("a table computed per sample is not computed all at once", async () => {
        const { data } = setup();
        await expect(data.compute("sample_patches")).rejects.toThrow("computed per sample");
        expect(data.get("sample_patches")).toBeUndefined();
        await expect(data.compute("genes")).rejects.toThrow('No derived datasource "genes"');
    });
});
