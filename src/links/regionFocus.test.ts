import { autorun } from "mobx";
import { describe, expect, test } from "vitest";
import {
    cleanFocus,
    focusedCells,
    followedRegions,
    parseRegionFollow,
    RegionFocusStore,
    readRegionFollow,
    removeFocusSlot,
    restoreRegionFocus,
    setFocusSlot,
    stepRegion,
    toggleFocusRegion,
    writeRegionFocus,
} from "./regionFocus";

describe("parseRegionFollow", () => {
    test("accepts every focused region or a slot", () => {
        expect(parseRegionFollow("all")).toBe("all");
        expect(parseRegionFollow(0)).toBe(0);
        expect(parseRegionFollow(2)).toBe(2);
    });

    test("is null for anything else", () => {
        for (const value of [undefined, null, -1, 1.5, Number.NaN, "0", true, {}]) {
            expect(parseRegionFollow(value)).toBeNull();
        }
    });

    test("reads a config", () => {
        expect(readRegionFollow({ follow_region_focus: 1 })).toBe(1);
        expect(readRegionFollow({})).toBeNull();
    });
});

describe("followedRegions", () => {
    const focus = ["r1", "r2"];

    test("a slot follower shows that slot's region", () => {
        expect(followedRegions(focus, 0)).toEqual(["r1"]);
        expect(followedRegions(focus, 1)).toEqual(["r2"]);
    });

    test("an all follower shows every focused region", () => {
        expect(followedRegions(focus, "all")).toEqual(["r1", "r2"]);
    });

    test("is null when the chart keeps its own regions", () => {
        expect(followedRegions(focus, null)).toBeNull();
        // an empty slot
        expect(followedRegions(focus, 2)).toBeNull();
        // nothing focused
        expect(followedRegions([], "all")).toBeNull();
        expect(followedRegions([], 0)).toBeNull();
    });
});

describe("stepRegion", () => {
    const keys = ["a", "b", "c"];

    test("moves through the regions, wrapping round", () => {
        expect(stepRegion(keys, "a", 1)).toBe("b");
        expect(stepRegion(keys, "c", 1)).toBe("a");
        expect(stepRegion(keys, "a", -1)).toBe("c");
    });

    test("starts at the first region from none, or one it doesn't know", () => {
        expect(stepRegion(keys, undefined, 1)).toBe("a");
        expect(stepRegion(keys, "z", -1)).toBe("a");
        expect(stepRegion([], "a", 1)).toBeUndefined();
    });
});

describe("editing the focus", () => {
    test("setting a slot replaces its region", () => {
        expect(setFocusSlot(["a", "b"], 1, "c")).toEqual(["a", "c"]);
    });

    test("setting a slot to a region in another slot swaps them", () => {
        expect(setFocusSlot(["a", "b"], 0, "b")).toEqual(["b", "a"]);
    });

    test("setting the slot after the last adds one", () => {
        expect(setFocusSlot(["a"], 1, "b")).toEqual(["a", "b"]);
        expect(setFocusSlot([], 0, "a")).toEqual(["a"]);
        // a region that is already focused isn't added twice
        expect(setFocusSlot(["a"], 1, "a")).toEqual(["a"]);
    });

    test("removing a slot moves later ones up", () => {
        expect(removeFocusSlot(["a", "b", "c"], 1)).toEqual(["a", "c"]);
    });

    test("toggling adds a region at the end or takes it out", () => {
        expect(toggleFocusRegion(["a"], "b")).toEqual(["a", "b"]);
        expect(toggleFocusRegion(["a", "b"], "a")).toEqual(["b"]);
    });
});

describe("cleanFocus", () => {
    test("keeps the datasource's regions, once each, in order", () => {
        expect(cleanFocus(["b", "x", "a", "b", 3], ["a", "b"])).toEqual(["b", "a"]);
    });

    test("is empty for anything that isn't a list", () => {
        expect(cleanFocus("a", ["a"])).toEqual([]);
        expect(cleanFocus(undefined, ["a"])).toEqual([]);
    });
});

describe("focusedCells", () => {
    const cells = [{ key: "a" }, { key: "b" }, { key: "c" }];

    test("an all follower shows a cell per focused region, in focus order", () => {
        expect(focusedCells(cells, ["c", "a"], "all")).toEqual([{ key: "c" }, { key: "a" }]);
    });

    test("every cell otherwise", () => {
        expect(focusedCells(cells, ["c"], 0)).toBe(cells);
        expect(focusedCells(cells, ["c"], null)).toBe(cells);
        expect(focusedCells(cells, [], "all")).toBe(cells);
    });
});

describe("RegionFocusStore", () => {
    test("keeps a focus per datasource, observably", () => {
        const store = new RegionFocusStore();
        const seen: (readonly string[])[] = [];
        const dispose = autorun(() => {
            seen.push(store.get("cells"));
        });
        store.set("cells", ["a"]);
        store.set("cells", ["a"]); // unchanged: no update
        store.set("other", ["x"]);
        store.set("cells", []);
        dispose();
        expect(seen).toEqual([[], ["a"], []]);
    });

    test("counts followers until each lets go, once", () => {
        const store = new RegionFocusStore();
        const release1 = store.addFollower("cells");
        const release2 = store.addFollower("cells");
        release1();
        release1();
        expect(store.hasFollowers("cells")).toBe(true);
        release2();
        expect(store.hasFollowers("cells")).toBe(false);
    });
});

describe("saving with the view", () => {
    const dataStores = [
        { name: "cells", regions: { region_field: "region", all_regions: { a: {}, b: {} } } },
        { name: "samples" },
    ];

    test("restores each datasource's focus, dropping regions it doesn't have", () => {
        const store = new RegionFocusStore();
        store.set("cells", ["b"]);
        restoreRegionFocus(store, { cells: { region_focus: ["a", "gone"] }, samples: {} }, dataStores);
        expect(store.get("cells")).toEqual(["a"]);
    });

    test("a view without a focus clears the last one", () => {
        const store = new RegionFocusStore();
        store.set("cells", ["b"]);
        restoreRegionFocus(store, { cells: {} }, dataStores);
        expect(store.get("cells")).toEqual([]);
    });

    test("writes the focus beside the view's other datasource state, and leaves out an empty one", () => {
        const store = new RegionFocusStore();
        store.set("cells", ["b", "a"]);
        const view: Record<string, { region_focus?: unknown; highlight?: number[] }> = {
            cells: { highlight: [1] },
            samples: { region_focus: ["stale"] },
        };
        writeRegionFocus(store, view);
        expect(JSON.parse(JSON.stringify(view))).toEqual({
            cells: { highlight: [1], region_focus: ["b", "a"] },
            samples: {},
        });
    });
});
