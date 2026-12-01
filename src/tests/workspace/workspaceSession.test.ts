import { describe, expect, test } from "vitest";
import { COLS, findSpot, hit, type Layout12, rearrange, toItems } from "@/react/prototypes/layoutLab/engine";
import type { LegacyChartSummary } from "@/react/workspace/LegacyChartAdapter";
import { WorkspaceSession } from "@/react/workspace/WorkspaceSession";

const chart = (id: string): LegacyChartSummary => ({
    id,
    title: id,
    type: "row_chart",
    dataSource: "cells",
    description: "",
    filtering: false,
});
const layout: Layout12 = {
    a: { x: 0, y: 0, w: 6, h: 4 },
    b: { x: 6, y: 0, w: 6, h: 4 },
    c: { x: 0, y: 4, w: 6, h: 4 },
};
const newSession = () =>
    new WorkspaceSession({
        viewId: "v",
        availableViews: ["v"],
        dataSources: [],
        charts: ["a", "b", "c"].map(chart),
        layout,
    });
const overlaps = (l: Layout12) => {
    const items = toItems(l);
    return items.some((x) => items.some((y) => hit(x, y)));
};

describe("layout", () => {
    test("findSpot takes the first gap in reading order", () => {
        expect(findSpot(toItems(layout), 6, 4, COLS)).toEqual({ x: 6, y: 4 });
    });
    test("findSpot stops for an item wider than the grid", () => {
        expect(findSpot(toItems(layout), 20, 4, COLS)).toEqual({ x: 0, y: 8 });
    });
    test("rearrange refuses to land on a locked item", () => {
        const moved = { i: "c", x: 0, y: 0, w: 6, h: 4 };
        expect(rearrange(toItems(layout), moved, COLS, new Set(["a"]))).toBeNull();
        expect(rearrange(toItems(layout), moved, COLS, new Set())).not.toBeNull();
    });
    test("rearrange leaves a locked item where it is", () => {
        const items = toItems({ ...layout, c: { x: 0, y: 10, w: 6, h: 4 } });
        const result = rearrange(items, { i: "a", x: 0, y: 2, w: 6, h: 4 }, COLS, new Set(["c"]));
        expect(result?.find(({ i }) => i === "c")).toMatchObject({ x: 0, y: 10 });
    });
});

describe("WorkspaceSession charts", () => {
    test("a copy takes its source's size, is placed in free space and is selected", () => {
        const session = newSession();
        session.toggleMaximised("a");
        session.addChart(chart("d"), "a");
        const { layout: next, selectedChartIds, maximisedChartId, dirty } = session.getSnapshot();
        expect(next.d).toEqual({ x: 6, y: 4, w: 6, h: 4 });
        expect(overlaps(next)).toBe(false);
        expect(selectedChartIds).toEqual(["d"]);
        expect(maximisedChartId).toBeUndefined();
        expect(dirty).toBe(true);
    });
    test("removing a chart closes its gap and moves the selection on", () => {
        const session = newSession();
        session.toggleMaximised("a");
        session.removeChart("a");
        const state = session.getSnapshot();
        expect(Object.keys(state.layout).sort()).toEqual(["b", "c"]);
        expect(state.layout.c).toMatchObject({ x: 0, y: 0 });
        expect(state.selectedChartIds).toEqual(["c"]);
        expect(state.maximisedChartId).toBeUndefined();
    });
    test("a chart replaced under the same id goes back to its place", () => {
        const session = newSession();
        session.removeChart("a");
        session.addChart(chart("a"));
        expect(session.getSnapshot().layout).toEqual(layout);
    });
    test("a locked chart stays put when the chart above it is removed, and rises when unlocked", () => {
        const session = newSession();
        session.toggleLock("c");
        session.removeChart("a");
        expect(session.getSnapshot().layout.c).toMatchObject({ x: 0, y: 4 });
        session.toggleLock("c");
        expect(session.getSnapshot().layout.c).toMatchObject({ x: 0, y: 0 });
    });
    test("charts arriving while a view loads are left to its snapshot", () => {
        const session = newSession();
        session.beginViewChange();
        session.addChart(chart("d"));
        expect(session.getSnapshot().charts).toHaveLength(3);
    });
    test("maximising again restores", () => {
        const session = newSession();
        session.toggleMaximised("b");
        expect(session.getSnapshot()).toMatchObject({ maximisedChartId: "b", selectedChartIds: ["b"] });
        session.toggleMaximised("b");
        expect(session.getSnapshot().maximisedChartId).toBeUndefined();
    });
    test("a hidden chart closes its gap, loses its lock and the selection, and goes back to its place", () => {
        const session = newSession();
        session.toggleLock("a");
        session.toggleMaximised("a");
        session.toggleHidden("a");
        const hidden = session.getSnapshot();
        expect(Object.keys(hidden.layout).sort()).toEqual(["b", "c"]);
        expect(hidden.charts).toHaveLength(3);
        expect(hidden.selectedChartIds).toEqual(["c"]);
        expect(hidden.maximisedChartId).toBeUndefined();
        expect(hidden.lockedChartIds.has("a")).toBe(false);
        session.toggleHidden("a");
        const shown = session.getSnapshot();
        expect(shown.layout).toEqual(layout);
        expect(shown.selectedChartIds).toEqual(["a"]);
        expect(shown.hiddenCharts.size).toBe(0);
    });
    test("a chart shown again does not land on one locked in its place", () => {
        const session = newSession();
        session.toggleHidden("a");
        session.toggleLock("c");
        session.toggleHidden("a");
        const { layout: next } = session.getSnapshot();
        expect(next.c).toMatchObject({ x: 0, y: 0 });
        expect(overlaps(next)).toBe(false);
    });
    test("every chart can be hidden, and a hidden one removed", () => {
        const session = newSession();
        for (const id of ["a", "b", "c"]) session.toggleHidden(id);
        expect(session.getSnapshot()).toMatchObject({ layout: {}, selectedChartIds: [] });
        session.removeChart("b");
        const { charts, hiddenCharts } = session.getSnapshot();
        expect(charts.map(({ id }) => id)).toEqual(["a", "c"]);
        expect([...hiddenCharts.keys()]).toEqual(["a", "c"]);
    });
});
