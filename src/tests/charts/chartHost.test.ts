import { afterEach, describe, expect, test, vi } from "vitest";
import { chartManagerHost } from "@/charts/chartHost";

const a = { config: { id: "a" } };
const b = { config: { id: "b" } };
const links = [{ type: "view_state", linked_charts: ["a", "b"] }];

function stubChartManager(viewData?: { links?: unknown[] }) {
    vi.stubGlobal("mdv", {
        chartManager: {
            charts: { a: { chart: a }, b: { chart: b } },
            getChart: (id: string) => (id === "a" ? a : id === "b" ? b : null),
            viewData,
        },
    });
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
});
