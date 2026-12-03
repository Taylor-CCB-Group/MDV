import { makeAutoObservable } from "mobx";
import { describe, expect, test, vi } from "vitest";
import { regionFocusStore } from "./regionFocus";
import {
    defaultRegionFollow,
    followedRegionFilter,
    followRegionFocus,
    pickChartRegion,
    regionFollowKind,
    setRegionFollow,
} from "./regionFocusFollow";

let nextName = 0;
const regions = { region_field: "region", all_regions: { r1: {}, r2: {}, r3: {} } };

/** A chart on its own datasource, so tests don't share a focus. */
type TestConfig = Record<string, unknown> & { type: string; region?: string };

function makeChart(config: TestConfig, extra: Record<string, unknown> = {}) {
    const observableConfig: TestConfig = makeAutoObservable({ id: "c", size: [1, 1], param: [], ...config });
    const chart = {
        config: observableConfig,
        dataStore: { name: `cells-${nextName++}`, regions },
        setRegion: vi.fn((region: string) => {
            observableConfig.region = region;
        }),
        ...extra,
    };
    return chart;
}

describe("regionFollowKind", () => {
    test("a SpatialData chart shows one region, or a cell per region", () => {
        expect(regionFollowKind(makeChart({ type: "SpatialDataMdvRegionReact" }))).toBe("spatial");
        expect(regionFollowKind(makeChart({ type: "SpatialDataMdvRegionReact", grid: { by: "region" } }))).toBe(
            "spatial-grid",
        );
        expect(regionFollowKind(makeChart({ type: "VivMdvRegionReact" }))).toBe("spatial");
    });

    test("charts that narrow to a region's rows follow as a table", () => {
        expect(regionFollowKind(makeChart({ type: "dot_plot" }, { setBackgroundFilter: () => {} }))).toBe("table");
        expect(regionFollowKind(makeChart({ type: "DeckScatter", category_filters: [] }))).toBe("table");
    });

    test("other charts, and charts on a datasource without regions, can't follow", () => {
        expect(regionFollowKind(makeChart({ type: "table_chart" }))).toBeNull();
        const chart = makeChart({ type: "SpatialDataMdvRegionReact" });
        expect(regionFollowKind({ ...chart, dataStore: { name: "x", regions: null } })).toBeNull();
    });
});

describe("defaultRegionFollow", () => {
    test("new charts on a datasource with regions follow by kind", () => {
        expect(defaultRegionFollow("SpatialDataMdvRegionReact", { regions })).toBe(0);
        expect(defaultRegionFollow("dot_plot", { regions })).toBe("all");
        expect(defaultRegionFollow("stacked_row_chart", { regions })).toBe("all");
        expect(defaultRegionFollow("table_chart", { regions })).toBeUndefined();
        expect(defaultRegionFollow("dot_plot", {})).toBeUndefined();
    });
});

describe("followedRegionFilter", () => {
    test("is the focused regions' categories of the region column while following", () => {
        const chart = makeChart({ type: "dot_plot", follow_region_focus: "all" });
        regionFocusStore().set(chart.dataStore.name, ["r2", "r3"]);
        expect(followedRegionFilter(chart.dataStore, chart.config)).toEqual({
            column: "region",
            categories: ["r2", "r3"],
        });
    });

    test("is null when not following, or for an empty slot", () => {
        const chart = makeChart({ type: "dot_plot" });
        regionFocusStore().set(chart.dataStore.name, ["r2"]);
        expect(followedRegionFilter(chart.dataStore, chart.config)).toBeNull();
        setRegionFollow(chart, 1);
        expect(followedRegionFilter(chart.dataStore, chart.config)).toBeNull();
    });
});

describe("followRegionFocus", () => {
    test("a spatial follower moves with its slot", () => {
        const chart = makeChart({ type: "SpatialDataMdvRegionReact", region: "r1", follow_region_focus: 1 });
        const store = regionFocusStore();
        store.set(chart.dataStore.name, ["r1", "r3"]);
        const stop = followRegionFocus(chart);
        expect(chart.config.region).toBe("r3");
        store.set(chart.dataStore.name, ["r1", "r2"]);
        expect(chart.config.region).toBe("r2");
        stop();
        store.set(chart.dataStore.name, ["r1", "r1"]);
        expect(chart.config.region).toBe("r2");
    });

    test("gives an empty focus the region a spatial follower shows", () => {
        const chart = makeChart({ type: "SpatialDataMdvRegionReact", region: "r2", follow_region_focus: 0 });
        const stop = followRegionFocus(chart);
        expect(regionFocusStore().get(chart.dataStore.name)).toEqual(["r2"]);
        expect(chart.setRegion).not.toHaveBeenCalled();
        stop();
    });

    test("counts the chart as a follower only while it follows", () => {
        const chart = makeChart({ type: "SpatialDataMdvRegionReact", region: "r1" });
        const store = regionFocusStore();
        const stop = followRegionFocus(chart);
        expect(store.hasFollowers(chart.dataStore.name)).toBe(false);
        // a config without the key starts following
        setRegionFollow(chart, 0);
        expect(store.hasFollowers(chart.dataStore.name)).toBe(true);
        setRegionFollow(chart, null);
        expect(store.hasFollowers(chart.dataStore.name)).toBe(false);
        setRegionFollow(chart, "all");
        stop();
        expect(store.hasFollowers(chart.dataStore.name)).toBe(false);
    });

    test("a table follower refilters when the focus or its following changes, not when it starts", () => {
        const setBackgroundFilter = vi.fn();
        const chart = makeChart({ type: "dot_plot", follow_region_focus: "all" }, { setBackgroundFilter });
        const store = regionFocusStore();
        const stop = followRegionFocus(chart);
        expect(setBackgroundFilter).not.toHaveBeenCalled();
        store.set(chart.dataStore.name, ["r1"]);
        expect(setBackgroundFilter).toHaveBeenCalledTimes(1);
        // and back to its own filter
        setRegionFollow(chart, null);
        expect(setBackgroundFilter).toHaveBeenCalledTimes(2);
        stop();
    });
});

describe("pickChartRegion", () => {
    test("a slot follower's own dropdown sets that slot of the view's focus", () => {
        const chart = makeChart({ type: "SpatialDataMdvRegionReact", region: "r1", follow_region_focus: 1 });
        const store = regionFocusStore();
        store.set(chart.dataStore.name, ["r1", "r2"]);
        pickChartRegion(chart, "r3");
        expect(store.get(chart.dataStore.name)).toEqual(["r1", "r3"]);
        expect(chart.setRegion).not.toHaveBeenCalled();
    });

    test("a chart that doesn't follow changes alone", () => {
        const chart = makeChart({ type: "SpatialDataMdvRegionReact", region: "r1" });
        regionFocusStore().set(chart.dataStore.name, ["r1"]);
        pickChartRegion(chart, "r3");
        expect(chart.setRegion).toHaveBeenCalledWith("r3");
        expect(regionFocusStore().get(chart.dataStore.name)).toEqual(["r1"]);
    });
});
