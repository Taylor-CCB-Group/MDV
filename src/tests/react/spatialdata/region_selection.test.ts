import { observable, runInAction } from "mobx";
import { describe, expect, test, vi } from "vitest";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import {
    filterToSelectedRegions,
    REGION_SELECTION_FILTER,
    type RegionSelectorChart,
    regionsAfterClick,
    regionsAfterKey,
    selectedRegions,
    stepForKey,
    stepRegion,
} from "../../../react/spatialdata/region_selection";

vi.mock("@/dataloaders/DataLoaderUtil", () => ({ loadColumn: vi.fn(async () => ({})) }));

const KEYS = ["r1", "r2", "r3", "r4"];

describe("regionsAfterClick", () => {
    test("a plain click picks that region alone", () => {
        expect(regionsAfterClick({ regionKeys: KEYS, selected: ["r1", "r3"], anchor: null, position: 1 })).toEqual({
            regions: ["r2"],
            anchor: "r2",
        });
    });

    test("Ctrl or Cmd adds or removes a region, in the regions' order", () => {
        const add = { regionKeys: KEYS, selected: ["r3"], anchor: "r3", position: 0, modifiers: { metaKey: true } };
        expect(regionsAfterClick(add)?.regions).toEqual(["r1", "r3"]);
        const remove = { ...add, selected: ["r1", "r3"], position: 2, modifiers: { ctrlKey: true } };
        expect(regionsAfterClick(remove)?.regions).toEqual(["r1"]);
    });

    test("Shift picks the range from the anchor", () => {
        const next = regionsAfterClick({
            regionKeys: KEYS,
            selected: ["r1"],
            anchor: "r1",
            position: 2,
            modifiers: { shiftKey: true },
        });
        expect(next).toEqual({ regions: ["r1", "r2", "r3"], anchor: "r1" });
    });

    test("Shift with an anchor that is gone acts as a plain click", () => {
        const next = regionsAfterClick({
            regionKeys: KEYS,
            selected: [],
            anchor: "gone",
            position: 3,
            modifiers: { shiftKey: true },
        });
        expect(next?.regions).toEqual(["r4"]);
    });

    test("a position outside the regions does nothing", () => {
        expect(regionsAfterClick({ regionKeys: KEYS, selected: [], anchor: null, position: 9 })).toBeNull();
    });
});

describe("regionsAfterKey", () => {
    // r1 r2
    // r3 r4
    const grid = { regionKeys: KEYS, anchor: null, columns: 2 };

    test("Left and Right move one region, Up and Down one row", () => {
        expect(regionsAfterKey({ ...grid, active: "r1", key: "ArrowRight" })).toEqual({
            regions: ["r2"],
            active: "r2",
            anchor: "r2",
        });
        expect(regionsAfterKey({ ...grid, active: "r2", key: "ArrowDown" })?.regions).toEqual(["r4"]);
        expect(regionsAfterKey({ ...grid, active: "r4", key: "ArrowUp" })?.regions).toEqual(["r2"]);
        expect(regionsAfterKey({ ...grid, active: "r1", key: "ArrowLeft" })?.regions).toEqual(["r1"]);
    });

    test("Shift picks the range from the anchor", () => {
        const next = regionsAfterKey({ ...grid, active: "r1", anchor: "r1", key: "ArrowDown", shiftKey: true });
        expect(next).toEqual({ regions: ["r1", "r2", "r3"], active: "r3", anchor: "r1" });
    });

    test("with no active region, a key starts at the first", () => {
        expect(regionsAfterKey({ ...grid, active: null, key: "ArrowRight" })?.regions).toEqual(["r1"]);
    });

    test("other keys do nothing", () => {
        expect(regionsAfterKey({ ...grid, active: "r1", key: "a" })).toBeNull();
    });
});

test("stepForKey steps back for Left and Up, on for Right and Down", () => {
    expect([stepForKey("ArrowLeft"), stepForKey("ArrowUp"), stepForKey("ArrowRight"), stepForKey("ArrowDown")]).toEqual(
        [-1, -1, 1, 1],
    );
    expect(stepForKey("Enter")).toBe(0);
});

describe("stepRegion", () => {
    test("steps and wraps round", () => {
        expect(stepRegion(KEYS, "r1", 1)).toBe("r2");
        expect(stepRegion(KEYS, "r4", 1)).toBe("r1");
        expect(stepRegion(KEYS, "r1", -1)).toBe("r4");
    });

    test("starts at the first region from one that isn't there", () => {
        expect(stepRegion(KEYS, undefined, 1)).toBe("r1");
        expect(stepRegion(KEYS, "gone", -1)).toBe("r1");
        expect(stepRegion([], "r1", 1)).toBeUndefined();
    });
});

test("selectedRegions are none unless the chart is a selector", () => {
    expect(selectedRegions({ id: "a", selected_regions: ["r1"] })).toEqual([]);
    expect(selectedRegions({ id: "a", region_selector: true, selected_regions: ["r1"] })).toEqual(["r1"]);
    expect(selectedRegions({ id: "a", region_selector: true })).toEqual([]);
});

function fakeChart(selected: string[], region_selector = true) {
    const dimension = {
        filter: vi.fn(async () => true),
        removeFilter: vi.fn(),
        destroy: vi.fn(),
    };
    const listeners = new Map<string, (type: string, data: unknown) => void>();
    const storedFilters = { expect: vi.fn(), applied: vi.fn() };
    const resetButton = document.createElement("span");
    const chart: RegionSelectorChart = {
        config: observable({ id: "chart", region_selector, selected_regions: selected }),
        dataStore: {
            name: "cells",
            regions: { region_field: "sample" },
            getDimension: vi.fn(() => dimension),
            addListener: (id, listener) => listeners.set(id, listener),
            removeListener: (id) => listeners.delete(id),
        },
        storedFilters,
        resetButton,
        updateResetButtonVisibility: vi.fn(),
    };
    return { chart, dimension, listeners, storedFilters, resetButton };
}

/** Lets the filter's column load. */
const settle = () => new Promise((resolve) => setTimeout(resolve, 0));

describe("filterToSelectedRegions", () => {
    test("filters to a saved selection, which a loading view waits for", async () => {
        const { chart, dimension, storedFilters } = fakeChart(["r2"]);
        filterToSelectedRegions(chart);
        expect(storedFilters.expect).toHaveBeenCalledWith(REGION_SELECTION_FILTER);
        await settle();
        expect(dimension.filter).toHaveBeenCalledWith("filterCategories", ["sample"], ["r2"]);
        expect(storedFilters.applied).toHaveBeenCalledWith(REGION_SELECTION_FILTER, expect.any(Promise));
    });

    test("follows the selection, and removes the filter when none is picked", async () => {
        const { chart, dimension } = fakeChart([]);
        filterToSelectedRegions(chart);
        await settle();
        expect(dimension.filter).not.toHaveBeenCalled();
        runInAction(() => (chart.config.selected_regions = ["r1", "r3"]));
        await settle();
        expect(dimension.filter).toHaveBeenLastCalledWith("filterCategories", ["sample"], ["r1", "r3"]);
        runInAction(() => (chart.config.selected_regions = []));
        await settle();
        expect(dimension.removeFilter).toHaveBeenCalled();
    });

    test("a region column that fails to load leaves a loading view waiting no longer", async () => {
        vi.spyOn(console, "error").mockImplementation(() => {});
        vi.mocked(loadColumn).mockRejectedValueOnce(new Error("offline"));
        const { chart, dimension, storedFilters } = fakeChart(["r2"]);
        filterToSelectedRegions(chart);
        await settle();
        expect(dimension.filter).not.toHaveBeenCalled();
        expect(storedFilters.applied).toHaveBeenCalledWith(REGION_SELECTION_FILTER);
        expect(console.error).toHaveBeenCalled();
    });

    test("doesn't filter while the chart isn't a selector", async () => {
        const { chart, dimension } = fakeChart(["r1"], false);
        filterToSelectedRegions(chart);
        await settle();
        expect(dimension.filter).not.toHaveBeenCalled();
    });

    test("Reset all and the reset button clear the selection", async () => {
        const { chart, listeners, resetButton } = fakeChart(["r1"]);
        filterToSelectedRegions(chart);
        listeners.get("chart_region_selection")?.("filtered", "all_removed");
        expect(chart.config.selected_regions).toEqual([]);
        runInAction(() => (chart.config.selected_regions = ["r2"]));
        resetButton.click();
        expect(chart.config.selected_regions).toEqual([]);
    });

    test("stopping removes the filter and the listeners", async () => {
        const { chart, dimension, listeners } = fakeChart(["r1"]);
        const stop = filterToSelectedRegions(chart);
        await settle();
        stop();
        expect(dimension.destroy).toHaveBeenCalled();
        expect(listeners.size).toBe(0);
        runInAction(() => (chart.config.selected_regions = ["r2"]));
        await settle();
        expect(dimension.filter).toHaveBeenCalledTimes(1);
    });
});
