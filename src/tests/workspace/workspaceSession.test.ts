import { describe, expect, test } from "vitest";
import type { ChartSummary } from "@/react/chartCard/types";
import { COLS, findSpot, hit, type Layout12, rearrange, rebaseDrop, toItems } from "@/react/layout/engine";
import { WorkspaceSession } from "@/react/workspace/WorkspaceSession";

const chart = (id: string): ChartSummary => ({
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
        panes: [],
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
        session.addChart(chart("d"), "a");
        const { layout: next, selectedChartIds, dirty } = session.getSnapshot();
        expect(next.d).toEqual({ x: 6, y: 4, w: 6, h: 4 });
        expect(overlaps(next)).toBe(false);
        expect(selectedChartIds).toEqual(["d"]);
        expect(dirty).toBe(true);
    });
    test("removing a chart closes its gap and moves the selection on", () => {
        const session = newSession();
        session.removeChart("a");
        const state = session.getSnapshot();
        expect(Object.keys(state.layout).sort()).toEqual(["b", "c"]);
        expect(state.layout.c).toMatchObject({ x: 0, y: 0 });
        expect(state.selectedChartIds).toEqual(["c"]);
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
    test("a hidden chart closes its gap, loses its lock and the selection, and goes back to its place", () => {
        const session = newSession();
        session.toggleLock("a");
        session.toggleHidden("a");
        const hidden = session.getSnapshot();
        expect(Object.keys(hidden.layout).sort()).toEqual(["b", "c"]);
        expect(hidden.charts).toHaveLength(3);
        expect(hidden.selectedChartIds).toEqual(["c"]);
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

describe("a view that fails to load", () => {
    test("leaves loading with no charts, naming the view that failed", () => {
        const session = newSession();
        session.selectChart("a");
        session.beginViewChange();
        session.failViewChange("w");
        const s = session.getSnapshot();
        expect(s.status).toBe("failed");
        expect(s.viewId).toBe("w");
        expect(s.charts).toEqual([]);
        expect(s.layout).toEqual({});
        expect(s.selectedChartIds).toEqual([]);
    });
    test("before the workspace showed it, starts failed", () => {
        // the runtime's first view failed before the workspace made its session
        const session = new WorkspaceSession({
            viewId: "w",
            availableViews: ["w"],
            dataSources: [],
            charts: [],
            layout: {},
            panes: [],
            viewFailed: true,
        });
        expect(session.getSnapshot().status).toBe("failed");
        expect(session.getSnapshot().viewId).toBe("w");
    });
    test("is ignored when no view is loading", () => {
        const session = newSession();
        session.failViewChange("w");
        expect(session.getSnapshot().status).toBe("ready");
        expect(session.getSnapshot().charts).toHaveLength(3);
    });
    test("can be followed by loading a view", () => {
        const session = newSession();
        session.beginViewChange();
        session.failViewChange("w");
        session.beginViewChange();
        expect(session.getSnapshot().status).toBe("loading");
        session.replaceView({
            viewId: "w",
            availableViews: ["v", "w"],
            dataSources: [],
            charts: [chart("d")],
            layout: {},
            panes: [],
        });
        expect(session.getSnapshot().status).toBe("ready");
        expect(session.getSnapshot().charts.map(({ id }) => id)).toEqual(["d"]);
    });
    test("does not take charts added while it is shown", () => {
        const session = newSession();
        session.beginViewChange();
        session.failViewChange("w");
        session.addChart(chart("d"));
        expect(session.getSnapshot().charts).toEqual([]);
    });
});

describe("a drop made after the layout changed during the drag", () => {
    // `a` was dragged to the right of `b`; the drop was worked out before the change
    const dropped = { i: "a", x: 6, y: 4, w: 6, h: 4 };
    const ids = (items: { i: string }[] | null) => items?.map(({ i }) => i).sort();

    test("keeps a chart that arrived meanwhile, and still moves the dragged one", () => {
        const now = toItems({ ...layout, d: { x: 6, y: 4, w: 6, h: 4 } });
        const next = rebaseDrop(now, dropped, COLS, new Set());
        expect(ids(next)).toEqual(["a", "b", "c", "d"]);
        expect(next?.find(({ i }) => i === "a")).toMatchObject({ x: 6, w: 6, h: 4 });
        expect(next && overlaps(Object.fromEntries(next.map(({ i, ...r }) => [i, r])))).toBe(false);
    });
    test("does not bring back a chart removed meanwhile", () => {
        const { c: _removed, ...rest } = layout;
        expect(ids(rebaseDrop(toItems(rest), dropped, COLS, new Set()))).toEqual(["a", "b"]);
    });
    test("drops nothing when the dragged chart was removed", () => {
        const { a: _removed, ...rest } = layout;
        expect(rebaseDrop(toItems(rest), dropped, COLS, new Set())).toBeNull();
    });
    test("drops nothing when a locked chart now holds the place", () => {
        const now = toItems({ ...layout, d: { x: 6, y: 4, w: 6, h: 4 } });
        expect(rebaseDrop(now, dropped, COLS, new Set(["d"]))).toBeNull();
    });
});

describe("WorkspaceSession rebuilding", () => {
    const sessionWith = () =>
        new WorkspaceSession({
            viewId: "v",
            availableViews: ["v"],
            dataSources: [],
            charts: [chart("a"), chart("b"), { ...chart("c"), dataSource: "patches" }],
            layout,
            panes: [],
        });

    test("only the replaced data source's charts rebuild, and those not back have failed", () => {
        const session = sessionWith();
        session.beginRebuild("cells");
        expect([...session.getSnapshot().rebuilding]).toEqual([
            ["a", "rebuilding"],
            ["b", "rebuilding"],
        ]);
        session.endRebuild("cells", ["a"]);
        const { rebuilding, layout: after, dirty } = session.getSnapshot();
        expect([...rebuilding]).toEqual([["b", "failed"]]);
        // a rebuild is not an edit: every card keeps its place
        expect(after).toEqual(layout);
        expect(dirty).toBe(false);
    });

    test("a failed chart that is removed is forgotten, and one that is retried comes back", () => {
        const session = sessionWith();
        session.beginRebuild("cells");
        session.endRebuild("cells", []);
        session.removeChart("a");
        expect([...session.getSnapshot().rebuilding]).toEqual([["b", "failed"]]);
        session.endRebuild("cells", ["b"]);
        expect(session.getSnapshot().rebuilding.size).toBe(0);
    });

    test("opening another view forgets it", () => {
        const session = sessionWith();
        session.beginRebuild("cells");
        session.replaceView({
            viewId: "w",
            availableViews: ["v", "w"],
            dataSources: [],
            charts: [],
            layout: {},
            panes: [],
        });
        expect(session.getSnapshot().rebuilding.size).toBe(0);
    });
});

describe("WorkspaceSession building", () => {
    const opening = () =>
        new WorkspaceSession({
            viewId: "v",
            availableViews: ["v"],
            dataSources: [],
            charts: [chart("a"), chart("b"), chart("c")],
            layout,
            panes: [],
            building: ["a", "b"],
            failed: ["c"],
        });

    test("a view opens with a card for each chart, showing those not built yet as building", () => {
        const { status, charts, rebuilding } = opening().getSnapshot();
        expect(status).toBe("ready");
        expect(charts.map(({ id }) => id)).toEqual(["a", "b", "c"]);
        expect([...rebuilding]).toEqual([
            ["a", "building"],
            ["b", "building"],
            ["c", "build-failed"],
        ]);
    });

    test("a built chart shows in its card, as the runtime summarises it; one that failed says so", () => {
        const session = opening();
        session.chartBuilt("a", { ...chart("a"), title: "Built" });
        session.chartBuilt("b");
        const { charts, rebuilding, layout: after, dirty } = session.getSnapshot();
        expect(charts.find(({ id }) => id === "a")?.title).toBe("Built");
        expect([...rebuilding]).toEqual([
            ["b", "build-failed"],
            ["c", "build-failed"],
        ]);
        // building is not an edit
        expect(after).toEqual(layout);
        expect(dirty).toBe(false);
    });

    test("a chart removed while it builds is not brought back", () => {
        const session = opening();
        session.removeChart("a");
        session.chartBuilt("a", chart("a"));
        expect(session.getSnapshot().charts.map(({ id }) => id)).toEqual(["b", "c"]);
    });

    test("a data source rebuilt meanwhile leaves the charts still building alone", () => {
        const session = opening();
        session.beginRebuild("cells");
        session.endRebuild("cells", []);
        expect([...session.getSnapshot().rebuilding]).toEqual([
            ["a", "building"],
            ["b", "building"],
            ["c", "build-failed"],
        ]);
    });

    test("charts built before the workspace heard of it are shown built, or failed, when it catches up", () => {
        const session = opening();
        const generation = session.getSnapshot().generation;
        const built = { ...chart("a"), title: "built a" };
        session.reconcileBuilds({ building: [], failed: ["b", "c"], charts: [built, chart("b"), chart("c")] });
        const { rebuilding, charts, selectedChartIds } = session.getSnapshot();
        expect([...rebuilding]).toEqual([
            ["b", "build-failed"],
            ["c", "build-failed"],
        ]);
        expect(charts[0].title).toBe("built a");
        // nothing else: the grid is not laid out again, and the selection stays
        expect(session.getSnapshot().generation).toBe(generation);
        expect(selectedChartIds).toEqual(["a"]);
    });

    test("catching up with charts still building changes nothing", () => {
        const session = opening();
        const before = session.getSnapshot();
        session.reconcileBuilds({ building: ["a", "b"], failed: ["c"], charts: before.charts });
        expect(session.getSnapshot()).toBe(before);
    });

    test("a chart that failed to build, retried, is back, or says again that it could not be built", () => {
        const session = opening();
        session.endRebuild("cells", ["c"]);
        expect(session.getSnapshot().rebuilding.has("c")).toBe(false);
        const again = opening();
        again.endRebuild("cells", []);
        expect(again.getSnapshot().rebuilding.get("c")).toBe("build-failed");
    });
});

describe("saving", () => {
    const arrangement = {
        mode: "tiling" as const,
        tiling: { root: { split: "row" as const, sizes: [50, 50], children: ["a", "b"] }, height: 500 },
        hidden: { c: { x: 0, y: 4, w: 6, h: 4 } },
        locked: ["a"],
    };
    const shown = { a: layout.a, b: layout.b };

    test("a view opens arranged as it was saved, and is saved as it is arranged", () => {
        const session = newSession();
        session.replaceView({
            viewId: "v",
            availableViews: ["v"],
            dataSources: [],
            charts: ["a", "b", "c"].map(chart),
            layout: shown,
            panes: [],
            arrangement,
        });
        const state = session.getSnapshot();
        expect(state.mode).toBe("tiling");
        expect(state.tiling).toEqual(arrangement.tiling);
        expect([...state.lockedChartIds]).toEqual(["a"]);
        expect(Object.fromEntries(state.hiddenCharts)).toEqual(arrangement.hidden);
        expect(session.savedLayout()).toEqual({ ...arrangement, grid: shown });
    });

    test("a saved tiling keeps its tab in front: the chart selected as it opens is not one behind it", () => {
        const tabs = { root: { tabs: ["a", "b"], active: "b" }, height: 500 };
        const session = new WorkspaceSession({
            viewId: "v",
            availableViews: ["v"],
            dataSources: [],
            charts: ["a", "b", "c"].map(chart),
            layout,
            panes: [],
            arrangement: { mode: "tiling", tiling: tabs, hidden: {}, locked: [] },
        });
        expect(session.getSnapshot().selectedChartIds).toEqual(["b"]);
        session.replaceView({
            viewId: "v",
            availableViews: ["v"],
            dataSources: [],
            charts: ["a", "b", "c"].map(chart),
            layout,
            panes: [],
            arrangement: { mode: "tiling", tiling: tabs, hidden: {}, locked: [] },
        });
        expect(session.getSnapshot().selectedChartIds).toEqual(["b"]);
    });

    test("a view converted from panes opens on the grid, with nothing hidden or locked, and no tiling yet", () => {
        expect(newSession().savedLayout()).toEqual({
            mode: "grid",
            grid: layout,
            tiling: null,
            hidden: {},
            locked: [],
        });
    });

    test("a saved view has no unsaved changes", () => {
        const session = newSession();
        session.toggleLock("a");
        expect(session.getSnapshot().dirty).toBe(true);
        session.markSaved(session.savedLayout());
        expect(session.getSnapshot().dirty).toBe(false);
    });

    test("an edit made while the save was on its way stays unsaved", () => {
        const session = newSession();
        session.toggleLock("a");
        const saving = session.savedLayout();
        session.toggleLock("b");
        session.markSaved(saving);
        expect(session.getSnapshot().dirty).toBe(true);
        session.markSaved(session.savedLayout());
        expect(session.getSnapshot().dirty).toBe(false);
    });

    test("the grid reporting its layout again while a save is on its way is no edit", () => {
        const session = newSession();
        session.toggleLock("a");
        const saving = session.savedLayout();
        session.setLayout({ ...session.getSnapshot().layout });
        session.selectChart("b");
        session.markSaved(saving);
        expect(session.getSnapshot().dirty).toBe(false);
    });
});

describe("unsaved changes", () => {
    test("a grid or tiling reported as it was is not a change; a different one is", () => {
        const session = newSession();
        session.setLayout({ c: layout.c, b: layout.b, a: layout.a });
        expect(session.getSnapshot().dirty).toBe(false);
        const tiling = { root: { split: "row" as const, sizes: [50, 50], children: ["a", "b"] }, height: 500 };
        session.setTiling(tiling);
        expect(session.getSnapshot().dirty).toBe(true);
        session.markSaved(session.savedLayout());
        session.setTiling(JSON.parse(JSON.stringify(tiling)));
        expect(session.getSnapshot().dirty).toBe(false);
        session.setLayout({ ...layout, a: { x: 0, y: 0, w: 3, h: 4 } });
        expect(session.getSnapshot().dirty).toBe(true);
    });
});
