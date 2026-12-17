import { afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import BaseChart, { type BaseConfig } from "@/charts/BaseChart";
import { type ChartHost, chartManagerHost, hostForNewChart } from "@/charts/chartHost";
import type { DataSource } from "@/charts/charts";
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

beforeAll(() => {
    BaseChart.types.registry_test_chart = { class: TestChart, name: "Test chart" };
    BaseChart.types.registry_failing_chart = { class: FailingChart, name: "Failing chart" };
});

afterEach(() => {
    hostsSeen.length = 0;
    document.body.replaceChildren();
});

/** A datasource whose `x` column only has data once it is loaded through the base host. */
function setup() {
    const store = createStore(3, [
        { field: "x", datatype: "double", data: [1, 2, 3] },
        { field: "y", datatype: "double", data: [4, 5, 6] },
    ]);
    const cells: DataSource = {
        name: "cells",
        dataStore: store,
        size: 3,
        columns: [],
        charts: [],
        contentDiv: document.createElement("div"),
        menuBar: document.createElement("div"),
    };
    const loaded: unknown[][] = [];
    const base: Pick<ChartHost, "dataSources" | "columns"> = {
        dataSources: { get: (name) => (name === "cells" ? cells : undefined), all: () => [cells] },
        columns: {
            load: (_ds, _fields, onLoaded) => onLoaded(),
            ensure: async (_ds, params) => {
                loaded.push(params);
            },
        },
    };
    const registry = new ChartRegistry(base);
    const element = () => document.body.appendChild(document.createElement("div"));
    return { registry, element, loaded, store };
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
