import { describe, expect, test } from "vitest";
import { MIN_TILE, type Pane, tileIds, tilePanes } from "@/react/prototypes/layoutLab/tilingTree";

const canvas = { width: 1200, height: 800 };
const chart = (id: string, x: number, y: number, w: number, h: number) => ({ id, x, y, w, h });
const pane = (size: number, ...charts: Pane["charts"]): Pane => ({ size, charts });

describe("tilePanes", () => {
    test("puts panes side by side, with their share of the width", () => {
        const tiling = tilePanes(
            [pane(75, chart("a", 0, 0, 900, 800)), pane(25, chart("b", 0, 0, 300, 400), chart("c", 0, 410, 300, 400))],
            canvas,
        );
        expect(tiling?.root).toEqual({
            split: "row",
            sizes: [75, 25],
            children: ["a", { split: "column", sizes: [50, 50], children: ["b", "c"] }],
        });
        expect(tiling?.height).toBe(800);
    });

    test("stacks charts beside a taller one", () => {
        const tiling = tilePanes(
            [pane(1, chart("tall", 0, 0, 600, 800), chart("top", 600, 0, 600, 400), chart("low", 600, 400, 600, 400))],
            canvas,
        );
        expect(tiling?.root).toMatchObject({
            split: "row",
            children: ["tall", { split: "column", children: ["top", "low"] }],
        });
    });

    test("keeps charts that cover each other, side by side", () => {
        const tiling = tilePanes([pane(1, ...["a", "b", "c"].map((id) => chart(id, 0, 0, 400, 300)))], canvas);
        expect(tiling && tileIds(tiling.root).sort()).toEqual(["a", "b", "c"]);
    });

    test("wraps a row whose charts would be too narrow", () => {
        const charts = Array.from({ length: 10 }, (_, i) => chart(`c${i}`, i * 100, 0, 100, 300));
        const tiling = tilePanes([pane(1, ...charts)], canvas);
        expect(tiling?.root).toMatchObject({ split: "column" });
        expect(tiling && tileIds(tiling.root)).toHaveLength(10);
    });

    test("scrolls rather than squeezing many rows into the canvas", () => {
        const charts = Array.from({ length: 12 }, (_, i) => chart(`c${i}`, 0, i * 100, 1200, 100));
        expect(tilePanes([pane(1, ...charts)], canvas)?.height).toBe(12 * MIN_TILE.height);
    });

    test("is undefined without charts", () => {
        expect(tilePanes([pane(1)], canvas)).toBeUndefined();
    });
});
