import { afterEach, describe, expect, test, vi } from "vitest";
import { chartManagerHost } from "@/charts/chartHost";

const a = { config: { id: "a" } };
const b = { config: { id: "b" } };
const links = [{ type: "view_state", linked_charts: ["a", "b"] }];

const cells = { name: "cells", dataStore: { name: "cells" } };
const genes = { name: "genes", dataStore: { name: "genes" } };

function stubChartManager(viewData?: { links?: unknown[] }) {
    const chartManager = {
        charts: { a: { chart: a }, b: { chart: b } },
        getChart: (id: string) => (id === "a" ? a : id === "b" ? b : null),
        viewData,
        dataSources: [cells, genes],
        loadColumnSet: vi.fn((_fields: string[], _ds: string, done: () => void) => done()),
        _getColumnsAsync: vi.fn(async () => undefined),
    };
    vi.stubGlobal("mdv", { chartManager });
    return chartManager;
}

afterEach(() => {
    vi.unstubAllGlobals();
});

describe("chartManagerHost", () => {
    test("finds the old runtime's charts by id, and all of them", () => {
        stubChartManager();
        expect(chartManagerHost.charts.get("a")).toBe(a);
        expect(chartManagerHost.charts.get("missing")).toBeUndefined();
        expect(chartManagerHost.charts.all()).toEqual([a, b]);
    });

    test("gives the current view's links, read when asked", () => {
        stubChartManager({ links });
        expect(chartManagerHost.links).toBe(links);
        stubChartManager({});
        expect(chartManagerHost.links).toEqual([]);
    });

    test("has no links before a ChartManager exists", () => {
        vi.stubGlobal("mdv", {});
        expect(chartManagerHost.links).toEqual([]);
    });

    test("finds datasources by name, and lists ChartManager's own array", () => {
        const cm = stubChartManager();
        expect(chartManagerHost.dataSources.get("genes")).toBe(genes);
        expect(chartManagerHost.dataSources.get("missing")).toBeUndefined();
        // the same array each time, so effects that depend on it don't re-run
        expect(chartManagerHost.dataSources.all()).toBe(cm.dataSources);
    });

    test("loads columns through ChartManager, keeping its argument order", async () => {
        const cm = stubChartManager();
        const done = vi.fn();
        chartManagerHost.columns.load("cells", ["x", "y"], done);
        expect(cm.loadColumnSet).toHaveBeenCalledWith(["x", "y"], "cells", done);
        expect(done).toHaveBeenCalledOnce();
        await chartManagerHost.columns.ensure("genes", ["z"]);
        expect(cm._getColumnsAsync).toHaveBeenCalledWith("genes", ["z"]);
    });
});
