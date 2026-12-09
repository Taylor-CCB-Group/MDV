import { describe, expect, test } from "vitest";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import type { DerivedDataSourceHost } from "@/computed/derivedDataSources";
import { anchorScreenNodeSpec } from "@/computed/ops/anchorScreen";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { zonalStatsNodeSpec } from "@/computed/ops/zonalStats";
import { createProjectComputed } from "@/computed/projectComputedApp";
import { connected, graphModel, itemId, layoutModel } from "@/computed/ui/graph/graphModel";
import { planAdd } from "@/computed/ui/graph/NodePalette";
import { describeRun } from "@/computed/ui/graph/nodeStatus";
import { OP_CATALOG } from "@/computed/ui/graph/opCatalog";

const raster = (element: string, channel: string) => ({ kind: "raster" as const, region: "Leap034", element, channel });

/** The worked example: patch grid → zonal stats → anchor screen, over one region's cells. */
function leap034(): ComputedNodeSpec[] {
    const grid = patchGridNodeSpec({
        id: "grid",
        name: "flim_cells_patches",
        cells: "flim_cells",
        x: "x",
        y: "y",
        regionField: "region",
        region: "Leap034",
        size: 300,
        minCells: 10,
    });
    const zonal = zonalStatsNodeSpec({
        id: "zonal",
        regionsNode: "grid",
        table: "flim_cells_patches",
        key: "patch_id",
        channels: [
            { port: "cu", raster: raster("laicpmsi_processed", "Cu") },
            { port: "zn", raster: raster("laicpmsi_processed", "Zn") },
        ],
        supportRasters: [{ port: "acquired", raster: raster("acquired_area", "0") }],
        support: { cu: ["acquired"] },
    });
    const screen = anchorScreenNodeSpec({
        id: "screen",
        table: "flim_cells_patches",
        tableNode: "zonal",
        name: "flim_cells_patches_screen",
        anchor: "cu_median",
        features: ["zn_median"],
        samples: "sample",
    });
    return [grid, zonal, screen];
}

const charts = [
    { id: "c1", title: "Screen", type: "table_chart_react", datasource: "flim_cells_patches_screen" },
    { id: "c2", title: "Cells", type: "DeckContourScatter", datasource: "flim_cells" },
];

describe("the graph editor's model", () => {
    const model = graphModel(leap034(), charts);
    const ids = (column: string) => model.items.filter((i) => i.column === column).map((i) => i.id);
    const linkOf = (source: string, target: string) =>
        model.links.find((l) => l.source === source && l.target === target);

    test("lays out sources, nodes, tables and charts in their columns", () => {
        expect(ids("source")).toEqual([
            itemId.datasource("flim_cells"),
            itemId.element("Leap034", "laicpmsi_processed"),
            itemId.element("Leap034", "acquired_area"),
        ]);
        // evaluation order
        expect(ids("node")).toEqual(["node:grid", "node:zonal", "node:screen"]);
        expect(ids("table")).toEqual([itemId.table("flim_cells_patches"), itemId.table("flim_cells_patches_screen")]);
        // only charts on derived tables
        expect(ids("chart")).toEqual([itemId.chart("c1")]);
    });

    test("an image's channels are gathered on one source, with the ports on one link", () => {
        const image = model.items.find((i) => i.id === itemId.element("Leap034", "laicpmsi_processed"));
        expect(image?.kind === "image" && image.channels).toEqual(["Cu", "Zn"]);
        expect(linkOf(itemId.element("Leap034", "laicpmsi_processed"), "node:zonal")?.label).toBe("cu, zn");
        expect(linkOf(itemId.datasource("flim_cells"), "node:grid")?.label).toBe("x, y, regionColumn +1");
    });

    test("node inputs are edges; the first writer makes rows and the next adds columns", () => {
        expect(linkOf("node:grid", "node:zonal")).toMatchObject({ style: "input", label: "regions" });
        expect(linkOf("node:grid", itemId.table("flim_cells_patches"))).toMatchObject({ style: "writes", label: "rows" });
        expect(linkOf("node:zonal", itemId.table("flim_cells_patches"))).toMatchObject({
            style: "writes",
            label: "+ cols",
        });
    });

    test("a read by name is drawn from the table, and the node input it relies on is not drawn again", () => {
        expect(linkOf(itemId.table("flim_cells_patches"), "node:screen")).toMatchObject({ style: "byName" });
        expect(linkOf("node:zonal", "node:screen")).toBeUndefined();
        expect(linkOf(itemId.table("flim_cells_patches_screen"), itemId.chart("c1"))?.style).toBe("shows");
    });

    test("selecting an item lights what it reads from and what reads it", () => {
        const lit = connected(model, "node:zonal");
        expect(lit.has(itemId.element("Leap034", "laicpmsi_processed"))).toBe(true);
        expect(lit.has(itemId.chart("c1"))).toBe(true);
        expect(lit.has("node:grid")).toBe(true);
    });

    test("columns are placed left to right and items stacked within them", () => {
        const at = layoutModel(model, { columnWidth: 100, rowHeight: 10, gap: 0 });
        expect(at.get(itemId.datasource("flim_cells"))).toEqual({ x: 0, y: 0 });
        expect(at.get("node:zonal")).toEqual({ x: 100, y: 10 });
        expect(at.get(itemId.chart("c1"))).toEqual({ x: 300, y: 0 });
    });

    test("an empty graph has nothing to draw", () => {
        expect(graphModel([], charts)).toEqual({ items: [], links: [] });
    });
});

describe("a node's status line", () => {
    test("says when nothing uses the node, and how far a run has got", () => {
        expect(describeRun(undefined, false).text).toBe("Not used by this view");
        const running = describeRun(
            { status: "running", stale: false, progress: { done: 12, total: 19, phase: "bin" } },
            true,
        );
        expect(running).toMatchObject({ tone: "running", text: "Running · bin pass, 12 of 19" });
        expect(running.fraction).toBeCloseTo(12 / 19);
        expect(describeRun({ status: "error", stale: false, error: "no WebGPU" }, true).text).toBe("Error: no WebGPU");
    });
});

describe("the palette", () => {
    const host: DerivedDataSourceHost = {
        derivedDataStore: () => undefined,
        addDerivedDataSource: () => {},
        replaceDataStore: async () => {},
        removeDerivedDataSource: () => {},
    };
    const hasCells = (ds: string) => ds === "flim_cells";

    test("lists every op the editor knows, with cross-PCF as not addable", () => {
        expect(OP_CATALOG.map((o) => o.id)).toEqual(["patchGrid", "zonalStats", "anchorScreen", "crossPcf"]);
        expect(OP_CATALOG.find((o) => o.id === "crossPcf")?.addable).toBe(false);
    });

    test("offers each op only where the selection can feed it, and opens one that exists", () => {
        const computed = createProjectComputed(host);
        const [grid, zonal] = leap034();
        computed.runtime.addNode(grid);
        const model = () => graphModel(computed.runtime.graph.nodes);
        const item = (id: string) => model().items.find((i) => i.id === id);

        expect(planAdd(computed, "patchGrid", item(itemId.datasource("flim_cells")), hasCells)).toMatchObject({
            ok: true,
            action: { kind: "patchGrid", datasource: "flim_cells" },
        });
        expect(planAdd(computed, "patchGrid", undefined, hasCells).ok).toBe(false);
        // the grid's table stands for the grid
        expect(planAdd(computed, "zonalStats", item(itemId.table("flim_cells_patches")), hasCells)).toMatchObject({
            ok: true,
            action: { kind: "zonalStats", patchNode: "grid" },
        });
        expect(planAdd(computed, "anchorScreen", item("node:grid"), hasCells).ok).toBe(false);

        computed.runtime.addNode(zonal);
        expect(planAdd(computed, "zonalStats", item("node:grid"), hasCells)).toMatchObject({
            ok: true,
            action: { kind: "select", id: "node:zonal" },
        });
        expect(planAdd(computed, "anchorScreen", item(itemId.table("flim_cells_patches")), hasCells)).toMatchObject({
            ok: true,
            action: { kind: "anchorScreen", zonalNode: "zonal" },
        });
        expect(planAdd(computed, "crossPcf", item("node:grid"), hasCells).ok).toBe(false);
        computed.dispose();
    });
});
