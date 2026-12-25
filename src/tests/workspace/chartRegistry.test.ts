import { afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import BaseChart, { type BaseConfig } from "@/charts/BaseChart";
import { type ChartHost, chartManagerHost, hostForNewChart } from "@/charts/chartHost";
import type { DataSource } from "@/charts/charts";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import type DataStore from "@/datastore/DataStore";
import { ChartRegistry } from "@/react/workspace/runtime/chartRegistry";
import { createStore } from "../datastore/dimensionHarness";

/** The host each test chart had while its constructor ran. */
const hostsSeen: ChartHost[] = [];

class TestChart extends BaseChart<BaseConfig> {
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        hostsSeen.push(this.host);
    }
}

class FailingChart extends BaseChart<BaseConfig> {
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        throw new Error("cannot draw");
    }
}

/** The datasource and columns each column-linked test chart was given. */
const columnLinks: { dataStore: DataStore; columns: unknown[] }[] = [];

class ColumnLinkedChart extends BaseChart<BaseConfig> {
    createColumnLinks(dataStore: DataStore, columns: unknown[]) {
        columnLinks.push({ dataStore, columns });
    }
}

beforeAll(() => {
    BaseChart.types.registry_test_chart = { class: TestChart, name: "Test chart" };
    BaseChart.types.registry_failing_chart = { class: FailingChart, name: "Failing chart" };
    BaseChart.types.registry_column_linked_chart = { class: ColumnLinkedChart, name: "Column linked chart" };
});

const notUsed = () => {
    throw new Error("not used");
};
const env: InputEnv = { dataStore: notUsed, domainEnv: notUsed, loadColumn: notUsed, resolveFrame: notUsed };

afterEach(() => {
    hostsSeen.length = 0;
    columnLinks.length = 0;
    document.body.replaceChildren();
});

/** A datasource whose `x` column only has data once it is loaded through the base host. */
function setup() {
    const store = createStore(3, [
        { field: "x", datatype: "double", data: [1, 2, 3] },
        { field: "y", datatype: "double", data: [4, 5, 6] },
    ]);
    const datasource = (name: string, dataStore: DataStore): DataSource => ({
        name,
        dataStore,
        size: 3,
        columns: [],
        charts: [],
        contentDiv: document.createElement("div"),
        menuBar: document.createElement("div"),
    });
    const genes = datasource("genes", createStore(2, [{ field: "g", datatype: "double", data: [1, 2] }]));
    const cells = { ...datasource("cells", store), column_link_to: { dataSource: "genes", columns: [{ col: "g" }] } };
    const all = [cells, genes];
    const loaded: unknown[][] = [];
    const base: Pick<ChartHost, "dataSources" | "columns"> = {
        dataSources: { get: (name) => all.find((d) => d.name === name), all: () => all },
        columns: {
            load: (_ds, _fields, onLoaded) => onLoaded(),
            ensure: async (_ds, params) => {
                loaded.push(params);
            },
        },
    };
    const registry = new ChartRegistry({ runtime: new ComputedGraphRuntime(env) }, base);
    const element = () => document.body.appendChild(document.createElement("div"));
    return { registry, element, loaded, store, genes };
}

describe("ChartRegistry", () => {
    test("builds a chart into its element, without ChartManager, with the registry as its host from the start", async () => {
        const { registry, element } = setup();
        const div = element();
        const chart = await registry.add("cells", { id: "a", type: "registry_test_chart", param: ["x"] }, div);
        expect(chart).toBeDefined();
        expect(chart?.getDiv()).toBe(div);
        expect(hostsSeen).toEqual([registry.host]);
        expect(chart?.host).toBe(registry.host);
        expect(registry.host.charts.get("a")).toBe(chart);
        expect(registry.get("a")?.dataSource).toBe("cells");
        expect(window.mdv?.chartManager?.charts?.a).toBeUndefined();
    });

    test("gives a config without an id one", async () => {
        const { registry, element } = setup();
        const config: { id?: string; type: string; param: string[] } = { type: "registry_test_chart", param: [] };
        await registry.add("cells", config, element());
        expect(config.id).toBeTruthy();
        expect(registry.get(config.id ?? "")).toBeDefined();
    });

    test("a chart that cannot be built is kept as the config it was given", async () => {
        const { registry, element } = setup();
        const spy = vi.spyOn(console, "error").mockImplementation(() => {});
        const unknown = await registry.add("cells", { id: "u", type: "no_such_chart" }, element());
        const throws = await registry.add(
            "cells",
            { id: "f", type: "registry_failing_chart", param: ["x"] },
            element(),
        );
        const noData = await registry.add("nowhere", { id: "n", type: "registry_test_chart", param: [] }, element());
        spy.mockRestore();
        expect([unknown, throws, noData]).toEqual([undefined, undefined, undefined]);
        expect(registry.charts.size).toBe(0);
        expect(registry.failed.get("f")?.config).toEqual({ id: "f", type: "registry_failing_chart", param: ["x"] });
        expect(String(registry.failed.get("u")?.error)).toContain("Unknown chart type");
        expect(String(registry.failed.get("n")?.error)).toContain("No datasource");
        // a chart built anywhere else, after one that threw while constructing, has the old runtime's host
        expect(hostForNewChart()).toBe(chartManagerHost);
        // forgetting a failed chart
        registry.remove("f");
        expect(registry.failed.has("f")).toBe(false);
    });

    test("a chart whose constructor throws leaves no listener on its datastore or the document", async () => {
        const { registry, element, store } = setup();
        const spy = vi.spyOn(console, "error").mockImplementation(() => {});
        const added = vi.spyOn(document, "addEventListener");
        const removed = vi.spyOn(document, "removeEventListener");
        await registry.add("cells", { id: "f", type: "registry_failing_chart", param: [] }, element());
        spy.mockRestore();
        expect(store.hasListener("f")).toBe(false);
        const fullscreen = added.mock.calls.find(([type]) => type === "fullscreenchange");
        expect(fullscreen).toBeDefined();
        expect(removed).toHaveBeenCalledWith("fullscreenchange", fullscreen?.[1]);
        added.mockRestore();
        removed.mockRestore();
    });

    test("a datastore has only the listeners added to it", () => {
        const { store } = setup();
        expect(store.hasListener("toString")).toBe(false);
        expect(store.hasListener("constructor")).toBe(false);
    });

    test("does not build a chart whose id another chart already listens to its datastore by", async () => {
        const { registry, element, store } = setup();
        const theirs = () => {};
        store.addListener("a", theirs);
        const spy = vi.spyOn(console, "error").mockImplementation(() => {});
        const chart = await registry.add("cells", { id: "a", type: "registry_test_chart", param: [] }, element());
        spy.mockRestore();
        expect(chart).toBeUndefined();
        expect(String(registry.failed.get("a")?.error)).toContain("already listens");
        expect(Reflect.get(store.listeners, "a")).toBe(theirs);
    });

    test("an empty id is a missing one, and an id already in the registry is refused", async () => {
        const { registry, element } = setup();
        const config: { id?: string; type: string; param: string[] } = {
            id: "",
            type: "registry_test_chart",
            param: [],
        };
        await registry.add("cells", config, element());
        expect(config.id).toBeTruthy();
        expect(registry.get(config.id ?? "")).toBeDefined();
        await expect(
            registry.add("cells", { id: config.id, type: "registry_test_chart", param: [] }, element()),
        ).rejects.toThrow("already in the view");
    });

    test("a chart removed while it is being built is disposed of, not registered", async () => {
        const { registry, element, store } = setup();
        const div = element();
        const pending = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, div);
        registry.remove("p");
        expect(await pending).toBeUndefined();
        expect(registry.get("p")).toBeUndefined();
        expect(store.hasListener("p")).toBe(false);
        expect(div.isConnected).toBe(false);
        // and the id is free again
        expect(
            await registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, element()),
        ).toBeDefined();
    });

    test("clear removes every chart and stops every build, even one only the registry knows of", async () => {
        const { registry, element, store } = setup();
        await registry.add("cells", { id: "a", type: "registry_test_chart", param: [] }, element());
        await registry.add("cells", { id: "f", type: "registry_failing_chart", param: [] }, element()).catch(() => {});
        // started by an add or a copy: not in the view's list of charts
        const pending = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, element());
        registry.clear();
        expect(await pending).toBeUndefined();
        expect([...registry.charts.keys(), ...registry.failed.keys()]).toEqual([]);
        expect(store.hasListener("a")).toBe(false);
        expect(store.hasListener("p")).toBe(false);
    });

    test("settled waits for the charts being built on a datasource, and no others", async () => {
        const { registry, element } = setup();
        const building = registry.add("cells", { id: "c", type: "registry_test_chart", param: [] }, element());
        expect(registry.get("c")).toBeUndefined();
        await registry.settled("cells");
        expect(registry.get("c")).toBeDefined();
        await building;
        // nothing building on it
        await expect(registry.settled("genes")).resolves.toBeUndefined();
    });

    test("an id added again while its removed build is still running is built after that build lets it go", async () => {
        const { registry, element, store } = setup();
        const first = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, element());
        registry.remove("p");
        const second = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, element());
        expect(await first).toBeUndefined();
        const chart = await second;
        expect(chart).toBeDefined();
        expect(registry.get("p")?.chart).toBe(chart);
        // the first build's disposal did not take the second chart's listener
        expect(store.hasListener("p")).toBe(true);
    });

    test("a build removed while it waits for an earlier one removes its element", async () => {
        const { registry, element } = setup();
        const first = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, element());
        registry.remove("p");
        const div = element();
        const second = registry.add("cells", { id: "p", type: "registry_test_chart", param: [] }, div);
        registry.remove("p");
        expect(await first).toBeUndefined();
        expect(await second).toBeUndefined();
        expect(div.isConnected).toBe(false);
        expect(registry.get("p")).toBeUndefined();
    });

    test("links a chart to the datasource its datasource's columns link to", async () => {
        const { registry, element, genes } = setup();
        await registry.add("cells", { id: "c", type: "registry_column_linked_chart", param: [] }, element());
        expect(columnLinks.map(({ dataStore }) => dataStore)).toEqual([genes.dataStore]);
        expect(columnLinks[0].columns).toEqual([{ col: "g" }]);
    });

    test("removes a chart and its element", async () => {
        const { registry, element } = setup();
        const div = element();
        const chart = await registry.add("cells", { id: "a", type: "registry_test_chart", param: [] }, div);
        const remove = vi.spyOn(chart ?? BaseChart.prototype, "remove");
        registry.remove("a");
        expect(remove).toHaveBeenCalled();
        expect(div.isConnected).toBe(false);
        expect(registry.get("a")).toBeUndefined();
        expect(registry.host.charts.all()).toEqual([]);
    });

    test("a chart that throws while removing itself is still removed, with its element", async () => {
        // a WebGL chart whose context the browser took back throws as it destroys its buffers
        const { registry, element } = setup();
        const div = element();
        const chart = await registry.add("cells", { id: "a", type: "registry_test_chart", param: [] }, div);
        vi.spyOn(chart ?? BaseChart.prototype, "remove").mockImplementation(() => {
            throw new Error("(regl) must not double destroy framebuffer");
        });
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        expect(() => registry.remove("a")).not.toThrow();
        error.mockRestore();
        expect(div.isConnected).toBe(false);
        expect(registry.get("a")).toBeUndefined();
    });

    test("copies a chart with a new id and title, on the same datasource", async () => {
        const { registry, element } = setup();
        await registry.add("cells", { id: "a", type: "registry_test_chart", title: "Cells", param: ["y"] }, element());
        const copy = await registry.copy("a", element());
        expect(copy?.config.id).not.toBe("a");
        expect(copy?.config.title).toBe("Cells copy");
        expect(copy?.config.param).toEqual(["y"]);
        expect(registry.get(copy?.config.id ?? "")?.dataSource).toBe("cells");
        expect(registry.charts.size).toBe(2);
    });
});
