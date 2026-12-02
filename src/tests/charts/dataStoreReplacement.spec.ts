import { describe, expect, test, vi } from "vitest";
import { type DataStoreReplacementHost, replaceDataStore } from "@/charts/dataStoreReplacement";
import type DataStore from "@/datastore/DataStore";
import { createStore } from "../datastore/dimensionHarness";

/**
 * Replacing the store behind a datasource: the charts bound to it are read back as config,
 * removed and added again by name against the new store; nothing else is touched.
 */

function fakeChart(id: string, left = 10, top = 20) {
    const div = document.createElement("div");
    Object.defineProperty(div, "offsetLeft", { value: left });
    Object.defineProperty(div, "offsetTop", { value: top });
    document.body.append(div);
    return {
        id,
        div,
        removed: false,
        getConfig: () => ({ id, type: "table", param: ["v"] }),
        getDiv: () => div,
        remove() {
            this.removed = true;
        },
    };
}

function setup(layout?: string) {
    const oldStore = createStore(2, [{ field: "v", datatype: "double", data: [1, 2] }]);
    const otherStore = createStore(2, [{ field: "v", datatype: "double", data: [1, 2] }]);
    const patches = { name: "patches", dataStore: oldStore };
    const cells = { name: "cells", dataStore: otherStore };
    const a = fakeChart("a");
    const b = fakeChart("b", 30, 40);
    const c = fakeChart("c");
    const links = [
        { source_chart: "a", target_charts: ["c"] },
        { source_chart: "c", target_charts: ["a"] },
    ];
    const added: { ds: string; config: Record<string, unknown>; store: DataStore }[] = [];
    const host: DataStoreReplacementHost = {
        dsIndex: { patches, cells },
        charts: {
            a: { chart: a, dataSource: patches },
            b: { chart: b, dataSource: patches },
            c: { chart: c, dataSource: cells },
        },
        viewData: {
            dataSources: { patches: { layout }, cells: {} },
            links,
        },
        _attachDataStore: vi.fn(),
        _setUpLink: vi.fn(),
        addChart: vi.fn(async (ds: string, config: Record<string, unknown>) => {
            const id = String(config.id);
            const chart = fakeChart(id);
            const dataSource = host.dsIndex[ds];
            if (!dataSource) throw new Error(`no ${ds}`);
            added.push({ ds, config, store: dataSource.dataStore });
            host.charts[id] = { chart, dataSource };
            return chart;
        }),
    };
    return { host, patches, cells, oldStore, a, b, c, added };
}

describe("replaceDataStore", () => {
    test("rebuilds the charts on the datasource against the new store", async () => {
        const { host, patches, a, b, c, added } = setup();
        const next = createStore(5, [{ field: "v", datatype: "double", data: [1, 2, 3, 4, 5] }]);
        await replaceDataStore(host, "patches", next);

        expect(patches.dataStore).toBe(next);
        expect(host._attachDataStore).toHaveBeenCalledWith(patches);
        expect([a.removed, b.removed, c.removed]).toEqual([true, true, false]);
        expect(a.div.isConnected).toBe(false);
        expect(added.map((x) => [x.ds, x.config.id, x.store])).toEqual([
            ["patches", "a", next],
            ["patches", "b", next],
        ]);
        // charts not in gridstack keep where they were
        expect(added[1].config.position).toEqual([30, 40]);
        expect(host.charts.c.chart).toBe(c);
    });

    test("in gridstack, the position is the config's own", async () => {
        const { host, added } = setup("gridstack");
        await replaceDataStore(host, "patches", createStore(1, [{ field: "v", datatype: "double", data: [1] }]));
        expect(added[0].config.position).toBeUndefined();
    });

    test("links from a rebuilt chart are set up again; others are left alone", async () => {
        const { host } = setup();
        await replaceDataStore(host, "patches", createStore(1, [{ field: "v", datatype: "double", data: [1] }]));
        expect(host._setUpLink).toHaveBeenCalledTimes(1);
        expect(host._setUpLink).toHaveBeenCalledWith({ source_chart: "a", target_charts: ["c"] });
    });

    test("a chart that fails to rebuild does not stop the others", async () => {
        const { host, added } = setup();
        const addChart = host.addChart;
        host.addChart = vi.fn(async (ds: string, config: Record<string, unknown>) => {
            if (config.id === "a") throw new Error("boom");
            return addChart(ds, config);
        });
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        await replaceDataStore(host, "patches", createStore(1, [{ field: "v", datatype: "double", data: [1] }]));
        expect(added.map((x) => x.config.id)).toEqual(["b"]);
        expect(error).toHaveBeenCalled();
        error.mockRestore();
    });

    test("the same store, or an unknown datasource", async () => {
        const { host, oldStore, added } = setup();
        await replaceDataStore(host, "patches", oldStore);
        expect(added).toEqual([]);
        await expect(replaceDataStore(host, "nope", oldStore)).rejects.toThrow(/No datasource/);
    });
});
