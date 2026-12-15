import { describe, expect, it } from "vitest";
import { MultiLineReactConfigSchema } from "@/charts/schemas/ChartConfigSchema";
import { adaptMultiLineConfig } from "@/react/components/multiline/multiLineConfig";
import { findMultiLineMerges } from "@/react/components/multiline/multiLineMerge";

type Pair = [number, number];

/** A marker QC chart: one value per chart, the same categories and settings, as the legacy chart saved it. */
function marker(name: string, position: Pair, extra: Record<string, unknown> = {}) {
    return {
        id: name,
        type: "multi_line_chart",
        title: name,
        legend: "",
        param: [`zscore_clipped_${name}`, "sample_id"],
        size: [300, 200] as Pair,
        position,
        stacked: false,
        fill: false,
        scaletrim: "0.05",
        band_width: 0.1,
        intervals: 100,
        axis: { x: { size: 30, label: name, textsize: 13 }, y: { size: 45, label: "density", textsize: 13 } },
        ...extra,
    };
}

const values = (config: { values: unknown }) => config.values;

describe("findMultiLineMerges", () => {
    // two rows of three, given out of order and a few pixels out of line
    const charts = [
        marker("E", [310, 212]),
        marker("A", [0, 0]),
        marker("C", [620, 3]),
        marker("D", [2, 210]),
        marker("B", [310, 0]),
        marker("F", [620, 210]),
    ];

    it("merges charts with the same categories and settings into one with a cell per value", () => {
        const merges = findMultiLineMerges(charts);
        expect(merges).toHaveLength(1);
        const [{ config }] = merges;
        expect(config.type).toBe("multi_line_chart_react");
        expect(config.categories).toBe("sample_id");
        expect(config.grid).toEqual({ by: "values" });
        expect(config.scaletrim).toBe("0.05");
        expect(config.band_width).toBe(0.1);
        expect(config.intervals).toBe(100);
        // each cell labels itself
        expect(config.axis.x.label).toBeNull();
    });

    it("orders values top-left first, row by row", () => {
        const [{ config, charts: replaced }] = findMultiLineMerges(charts);
        expect(values(config)).toEqual(["A", "B", "C", "D", "E", "F"].map((m) => `zscore_clipped_${m}`));
        expect(replaced.map((c) => c.id)).toEqual(["A", "B", "C", "D", "E", "F"]);
        expect(config.id).toBe("A");
    });

    it("covers the space the charts took, from the first one's position", () => {
        const [{ config }] = findMultiLineMerges(charts);
        expect(config.position).toEqual([0, 0]);
        // right edge 620 + 300, bottom 212 + 200
        expect(config.size).toEqual([920, 412]);
        expect(config.gsposition).toBeUndefined();
    });

    it("uses grid units, and their order, with the gridstack layout", () => {
        const grid = [
            marker("B", [0, 0], { gsposition: [4, 0], gssize: [4, 3] }),
            marker("C", [0, 0], { gsposition: [0, 3], gssize: [4, 3] }),
            marker("A", [0, 0], { gsposition: [0, 0], gssize: [4, 3] }),
        ];
        const [{ config }] = findMultiLineMerges(grid, { gridstack: true });
        expect(values(config)).toEqual(["A", "B", "C"].map((m) => `zscore_clipped_${m}`));
        expect(config.gsposition).toEqual([0, 0]);
        expect(config.gssize).toEqual([8, 6]);
    });

    it("keeps the given order and the first chart's place when positions are missing", () => {
        const unplaced = [marker("B", [0, 0]), marker("A", [0, 0])].map(({ position: _, ...c }) => c);
        const [{ config }] = findMultiLineMerges(unplaced);
        expect(values(config)).toEqual(["zscore_clipped_B", "zscore_clipped_A"]);
        expect(config.position).toBeUndefined();
        expect(config.size).toEqual([300, 200]);
    });

    it("keeps every chart's brush, by value", () => {
        const brushed = [
            marker("A", [0, 0], { brush: [0.5, 1.5] }),
            marker("B", [310, 0], { brush: { zscore_clipped_B: [-1, 0] } }),
            marker("C", [620, 0]),
        ];
        const [{ config }] = findMultiLineMerges(brushed);
        expect(config.brush).toEqual({ zscore_clipped_A: [0.5, 1.5], zscore_clipped_B: [-1, 0] });
    });

    it("leaves charts whose settings differ as they are", () => {
        const mixed = [
            marker("A", [0, 0]),
            marker("B", [310, 0]),
            marker("C", [620, 0], { scaletrim: "0.01" }),
            marker("D", [0, 210], { band_width: 0.2 }),
            marker("E", [310, 210], { intervals: 40 }),
            marker("F", [620, 210], { stacked: true }),
            marker("G", [0, 420], { fill: true }),
            marker("H", [310, 420], { param: ["zscore_clipped_H", "batch"] }),
        ];
        const merges = findMultiLineMerges(mixed);
        expect(merges).toHaveLength(1);
        expect(merges[0].charts.map((c) => c.id)).toEqual(["A", "B"]);
    });

    it("makes a merge per group", () => {
        const two = [
            marker("A", [0, 0]),
            marker("B", [310, 0]),
            marker("C", [0, 210], { scaletrim: null }),
            marker("D", [310, 210], { scaletrim: null }),
            marker("E", [620, 210], { share_x: true }),
        ];
        const merges = findMultiLineMerges(two);
        expect(merges.map((m) => m.charts.map((c) => c.id))).toEqual([
            ["A", "B"],
            ["C", "D"],
        ]);
    });

    it("leaves out charts of other types, lone charts, and charts with no categories", () => {
        expect(findMultiLineMerges([marker("A", [0, 0]), { id: "t", type: "table_chart" }])).toEqual([]);
        const noCategories = [marker("A", [0, 0]), marker("B", [310, 0])].map((c) => ({
            ...c,
            param: [c.param[0]],
        }));
        expect(findMultiLineMerges(noCategories)).toEqual([]);
    });

    it("joins charts that already have several values, without repeats", () => {
        const react = [
            adaptMultiLineConfig({ ...marker("A", [0, 0]), param: [], values: ["x", "y"], categories: "sample_id" }),
            adaptMultiLineConfig({ ...marker("B", [310, 0]), param: [], values: ["y", "z"], categories: "sample_id" }),
        ];
        const [{ config }] = findMultiLineMerges(react);
        expect(values(config)).toEqual(["x", "y", "z"]);
    });

    it("keeps a title they share, and names the categories otherwise", () => {
        expect(findMultiLineMerges(charts)[0].config.title).toBe("Densities by sample_id");
        const named = findMultiLineMerges(charts, { getName: () => "Sample" });
        expect(named[0].config.title).toBe("Densities by Sample");
        const same = [marker("A", [0, 0], { title: "QC" }), marker("B", [310, 0], { title: "QC" })];
        expect(findMultiLineMerges(same)[0].config.title).toBe("QC");
    });

    it("gives a config that the chart's schema accepts, and that saves and loads unchanged", () => {
        const [{ config }] = findMultiLineMerges(charts.map((c, i) => ({ ...c, gsposition: [i, 0], gssize: [1, 1] })));
        const saved = JSON.parse(JSON.stringify(config));
        const parsed = MultiLineReactConfigSchema.safeParse(saved);
        expect(parsed.success).toBe(true);
        expect(parsed.data).toMatchObject({ values: config.values, brush: config.brush, grid: { by: "values" } });
        // loading it again changes nothing, and it is not merged again with anything
        expect(adaptMultiLineConfig(saved)).toEqual(config);
        expect(findMultiLineMerges([saved])).toEqual([]);
    });
});
