import { describe, expect, test } from "vitest";
import type { ChartSummary } from "@/react/chartCard/types";
import { fromDockview, toDockview } from "@/react/layout/dockviewTiling";
import {
    isTileSplit,
    stackedLayout,
    type Tile,
    type Tiling,
    tidy,
    tileIds,
    withoutTile,
    withTile,
} from "@/react/layout/tiling";
import { WorkspaceSession } from "@/react/workspace/WorkspaceSession";

const tiling = (root: Tile): Tiling => ({ root, height: 800 });
// a | (b over c)
const three = tiling({
    split: "row",
    sizes: [60, 40],
    children: ["a", { split: "column", sizes: [50, 50], children: ["b", "c"] }],
});
const sizesAddUp = (tile: Tile): boolean =>
    typeof tile === "string" ||
    !("split" in tile) ||
    (Math.abs(tile.sizes.reduce((a, b) => a + b, 0) - 100) < 1e-9 && tile.children.every(sizesAddUp));

describe("withoutTile", () => {
    test("gives a chart's space to its neighbours and removes the split it leaves with one child", () => {
        const next = withoutTile(three, "b");
        expect(next?.root).toEqual({ split: "row", sizes: [60, 40], children: ["a", "c"] });
    });
    test("takes a chart out of its tabs, which become a plain tile when one is left", () => {
        const tabs = tiling({ split: "row", sizes: [50, 50], children: ["a", { tabs: ["b", "c"], active: "b" }] });
        expect(withoutTile(tabs, "b")?.root).toEqual({ split: "row", sizes: [50, 50], children: ["a", "c"] });
    });
    test("leaves no tiling when the last chart goes", () => {
        expect(withoutTile(tiling("a"), "a")).toBeUndefined();
    });
});

describe("withTile", () => {
    test("splits the tile beside which the chart is added", () => {
        const next = withTile(three, "d", "a");
        expect(next?.root).toEqual({
            split: "row",
            sizes: [30, 30, 40],
            children: ["a", "d", { split: "column", sizes: [50, 50], children: ["b", "c"] }],
        });
    });
    test("puts a chart with nothing beside it along the right edge as one more column", () => {
        const next = withTile(three, "d");
        expect(next?.root).toMatchObject({ split: "row", children: ["a", { split: "column" }, "d"] });
        expect(next && sizesAddUp(next.root)).toBe(true);
        const root = next?.root;
        expect(root && isTileSplit(root) && root.sizes[2]).toBeCloseTo(100 / 3);
    });
    test("does nothing to a chart already there, or to a view not yet tiled", () => {
        expect(withTile(three, "a")).toBe(three);
        expect(withTile(undefined, "a")).toBeUndefined();
    });
});

describe("tidy", () => {
    test("merges a split into its parent when both go the same way", () => {
        const tile: Tile = {
            split: "row",
            sizes: [50, 50],
            children: ["a", { split: "row", sizes: [50, 50], children: ["b", "c"] }],
        };
        expect(tidy(tile)).toEqual({ split: "row", sizes: [50, 25, 25], children: ["a", "b", "c"] });
    });
});

describe("dockview", () => {
    test("a tiling comes back from dockview as it went in, tabs included", () => {
        const withTabs = tiling({
            split: "row",
            sizes: [60, 40],
            children: ["a", { split: "column", sizes: [50, 50], children: [{ tabs: ["b", "d"], active: "d" }, "c"] }],
        });
        const panels = ["a", "b", "c", "d"].map((id) => ({ id, title: id }));
        const back = fromDockview(toDockview(withTabs, 1000, panels), 800);
        expect(back?.root).toEqual(withTabs.root);
    });
    test("a column at the root survives too", () => {
        const column = tiling({ split: "column", sizes: [30, 70], children: ["a", "b"] });
        const back = fromDockview(
            toDockview(column, 1000, [
                { id: "a", title: "a" },
                { id: "b", title: "b" },
            ]),
            800,
        );
        expect(back?.root).toEqual(column.root);
    });
});

describe("stackedLayout", () => {
    test("puts charts one above another at full width, as tall as on the grid", () => {
        const layout = stackedLayout(tileIds(three.root), { a: { x: 0, y: 0, w: 6, h: 5 } });
        expect(layout).toEqual({
            a: { x: 0, y: 0, w: 12, h: 5 },
            b: { x: 0, y: 5, w: 12, h: 7 },
            c: { x: 0, y: 12, w: 12, h: 7 },
        });
    });
});

const chart = (id: string): ChartSummary => ({
    id,
    title: id,
    type: "row_chart",
    dataSource: "cells",
    description: "",
    filtering: false,
});
const newSession = () => {
    const session = new WorkspaceSession({
        viewId: "v",
        availableViews: ["v"],
        dataSources: [],
        charts: ["a", "b", "c"].map(chart),
        layout: { a: { x: 0, y: 0, w: 6, h: 4 }, b: { x: 6, y: 0, w: 6, h: 4 }, c: { x: 0, y: 4, w: 6, h: 4 } },
        panes: [],
    });
    session.setMode("tiling");
    session.setTiling(three);
    return session;
};
const shownIds = (session: WorkspaceSession) => {
    const tiling = session.getSnapshot().tiling;
    return tiling ? tileIds(tiling.root) : [];
};

describe("WorkspaceSession in tiling mode", () => {
    test("keeps the tiling while the grid is shown", () => {
        const session = newSession();
        session.setMode("grid");
        session.setMode("tiling");
        expect(session.getSnapshot().tiling).toBe(three);
    });
    test("puts a new chart beside the selected one, and a copy beside its original", () => {
        const session = newSession();
        session.selectChart("c");
        session.addChart(chart("d"));
        session.addChart(chart("e"), "a");
        expect(shownIds(session)).toEqual(["a", "e", "b", "c", "d"]);
    });
    test("takes a hidden chart out of the tiling, and brings it back along the right edge", () => {
        const session = newSession();
        session.toggleHidden("a");
        expect(shownIds(session)).toEqual(["b", "c"]);
        session.toggleHidden("a");
        expect(shownIds(session)).toEqual(["b", "c", "a"]);
    });
    test("puts a chart replaced under the same id back in its tile", () => {
        const session = newSession();
        session.removeChart("b");
        session.addChart(chart("b"));
        expect(session.getSnapshot().tiling).toBe(three);
    });
    test("gives a tile to a chart that was hidden when it was replaced", () => {
        const session = newSession();
        session.toggleHidden("a");
        session.removeChart("a");
        session.addChart(chart("a"));
        expect(shownIds(session)).toContain("a");
    });
    test("keeps a height set after a chart was removed when the chart comes back", () => {
        const session = newSession();
        session.removeChart("b");
        const without = session.getSnapshot().tiling;
        if (!without) throw new Error("no tiling");
        session.setTiling({ ...without, height: 1200 });
        session.addChart(chart("b"));
        expect(session.getSnapshot().tiling).toMatchObject({ height: 1200 });
        expect(shownIds(session)).toContain("b");
    });
    test("follows a renamed view without loading it again", () => {
        const session = newSession();
        session.updateViews("v2", ["v2", "w"]);
        expect(session.getSnapshot()).toMatchObject({ viewId: "v2", availableViews: ["v2", "w"], tiling: three });
    });
    test("keeps the name of a view that failed to load when the list of views changes", () => {
        const session = newSession();
        session.beginViewChange();
        session.failViewChange("w");
        session.updateViews("x", ["x"]);
        expect(session.getSnapshot()).toMatchObject({ viewId: "w", availableViews: ["x"] });
    });
    test("opens another view on the grid, tiled afresh when asked", () => {
        const session = newSession();
        session.beginViewChange();
        session.replaceView({
            viewId: "w",
            availableViews: ["v", "w"],
            dataSources: [],
            charts: [chart("d")],
            layout: {},
            panes: [],
        });
        expect(session.getSnapshot()).toMatchObject({ mode: "grid", tiling: undefined });
    });
});
