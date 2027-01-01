import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { describe, expect, test } from "vitest";
import * as z from "zod";
import { WorkspaceViewSchema } from "@/charts/schemas/WorkspaceViewSchema";

// tests run from the repository root
const COMMITTED = resolve("python/mdvtools/schemas/workspace-view.schema.json");

/** A view as the ADR sketches it, with the layout the workspace keeps. */
const VIEW = {
    version: 2,
    charts: [
        { id: "a1", data: { dataSource: "cells" }, config: { type: "scatter_plot", param: ["x", "y"] } },
        { id: "b2", data: { dataSource: "genes" }, config: { type: "row_chart" } },
    ],
    layout: {
        mode: "grid",
        grid: { a1: { x: 0, y: 0, w: 8, h: 6 } },
        tiling: {
            root: { split: "row", sizes: [60, 40], children: ["a1", { tabs: ["b2"], active: "b2" }] },
            height: 600,
        },
        hidden: { b2: { x: 8, y: 0, w: 4, h: 6 } },
        locked: ["a1"],
    },
    highlights: [{ data: { dataSource: "spots" }, keys: [["region_1", 7]] }],
    links: [{ type: "chart_columnval_link", source_chart: "a1", target_charts: ["b2"] }],
};

describe("WorkspaceViewSchema", () => {
    test("the JSON Schema Python checks views against is the one generated from it (pnpm build:schemas)", () => {
        const generated = z.toJSONSchema(WorkspaceViewSchema, { reused: "inline" });
        expect(JSON.parse(readFileSync(COMMITTED, "utf8"))).toEqual(generated);
    });

    test("reads a view as the workspace saves it, keeping what each chart saves", () => {
        const parsed = WorkspaceViewSchema.parse(VIEW);
        expect(parsed.charts[0].config).toEqual({ type: "scatter_plot", param: ["x", "y"] });
        expect(parsed.layout.tiling?.height).toBe(600);
    });

    test("refuses another version, and a pane view's dataSources section", () => {
        expect(WorkspaceViewSchema.safeParse({ ...VIEW, version: 3 }).success).toBe(false);
        expect(WorkspaceViewSchema.safeParse({ ...VIEW, version: 1 }).success).toBe(false);
        // unknown keys are dropped, not kept: the format has no dataSources section
        expect(WorkspaceViewSchema.parse({ ...VIEW, dataSources: {} })).not.toHaveProperty("dataSources");
    });
});
