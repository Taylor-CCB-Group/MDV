import { observable, reaction, runInAction } from "mobx";
import { describe, expect, test } from "vitest";
import { chartManagerProjectData } from "@/charts/projectData";
import type DataStore from "@/datastore/DataStore";
import { createStore } from "../datastore/dimensionHarness";

type FakeRecord = { name: string; dataStore: DataStore; derived?: boolean };

/** a store with no columns: ProjectData reads only which store a datasource has */
function store(_name: string, size = 3) {
    return createStore(size, []);
}

function records(...list: FakeRecord[]): FakeRecord[] {
    return list;
}
const noRecords = () => records();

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

    test("lists the derived datasources the graph defines that are not computed yet", () => {
        const derived = observable.map<string, { columns: unknown[] }>(
            [
                ["patches", { columns: [1, 2] }],
                ["patches_2", { columns: [1, 2, 3] }],
            ],
            { deep: false },
        );
        const cm = observable(
            {
                dataSources: records({ name: "cells", dataStore: store("cells") }),
                computed: {
                    runtime: { derived },
                    acquire: () => ({ binding: { ready: Promise.resolve() }, release: () => {} }),
                },
            },
            { dataSources: observable.shallow, computed: false },
        );
        const data = chartManagerProjectData(cm);
        expect(data.uncomputed).toEqual([
            { name: "patches", columnCount: 2 },
            { name: "patches_2", columnCount: 3 },
        ]);
        const seen: string[][] = [];
        const dispose = reaction(
            () => data.uncomputed.map(({ name }) => name),
            (names) => seen.push(names),
        );
        // computed: registered, so no longer listed as uncomputed
        runInAction(() => cm.dataSources.push({ name: "patches", dataStore: store("patches"), derived: true }));
        // a new node defines another
        runInAction(() => derived.set("patches_3", { columns: [] }));
        dispose();
        expect(seen).toEqual([["patches_2"], ["patches_2", "patches_3"]]);
        expect(data.dataSources.map(({ name }) => name)).toEqual(["cells", "patches"]);
    });

    test("compute holds the datasource until it is registered, then lets it go", async () => {
        const calls: string[] = [];
        const cm = {
            dataSources: noRecords(),
            computed: {
                runtime: { derived: new Map([["patches", { columns: [] }]]) },
                acquire: (name: string) => {
                    calls.push(`acquire ${name}`);
                    return { binding: { ready: Promise.resolve() }, release: () => calls.push(`release ${name}`) };
                },
            },
        };
        const data = chartManagerProjectData(cm);
        await data.compute("patches");
        expect(calls).toEqual(["acquire patches", "release patches"]);
        await expect(data.compute("genes")).rejects.toThrow('No derived datasource "genes"');
    });

    test("compute rejects, and lets go, when the node fails", async () => {
        let released = false;
        const cm = {
            dataSources: noRecords(),
            computed: {
                runtime: { derived: new Map([["patches", { columns: [] }]]) },
                acquire: () => ({
                    binding: { ready: Promise.reject(new Error("patch grid failed")) },
                    release: () => {
                        released = true;
                    },
                }),
            },
        };
        await expect(chartManagerProjectData(cm).compute("patches")).rejects.toThrow("patch grid failed");
        expect(released).toBe(true);
    });
});
