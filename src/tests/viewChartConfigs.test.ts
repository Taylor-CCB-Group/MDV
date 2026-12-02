import { describe, expect, test } from "vitest";
import { appendChartConfigs, FailedCharts, type SavableChart } from "@/charts/viewChartConfigs";

function builtChart(id: string, dataSource = "cells"): SavableChart {
    return {
        chart: {
            getConfig: () => ({ id, type: "table_chart", param: ["x"] }),
            getDiv: () => ({ offsetLeft: 10, offsetTop: 20 }),
        },
        dataSource: { name: dataSource },
    };
}

/** What ChartManager.getState() saves as `view.initialCharts` for one shown datasource, "cells". */
function savedCharts(charts: Record<string, SavableChart>, failedCharts: FailedCharts, gridstack = true) {
    const initialCharts: Record<string, unknown[]> = { cells: [] };
    const chartErrors = appendChartConfigs(initialCharts, charts, failedCharts, () => gridstack);
    return { initialCharts, chartErrors };
}

const ids = (configs: unknown[] | undefined) => configs?.map((c) => (c as { id: string }).id);

describe("saving the charts of a view", () => {
    test("keeps a chart that failed to build, with its original config", () => {
        const failedCharts = new FailedCharts();
        const failedConfig = {
            id: "failed",
            type: "heat_map",
            param: [{ type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 10 }],
            gssize: [6, 4],
        };
        failedCharts.add("cells", failedConfig);

        const { initialCharts } = savedCharts({ built: builtChart("built") }, failedCharts);

        expect(ids(initialCharts.cells)).toEqual(["built", "failed"]);
        expect(initialCharts.cells[1]).toEqual(failedConfig);
        // a copy, so changing the saved state does not change what is kept for the next save
        expect(initialCharts.cells[1]).not.toBe(failedConfig);
    });

    test("drops a failed chart once it is removed", () => {
        const failedCharts = new FailedCharts();
        const entry = failedCharts.add("cells", { id: "failed", type: "heat_map", param: [] });
        failedCharts.remove(entry);

        const { initialCharts } = savedCharts({ built: builtChart("built") }, failedCharts);

        expect(ids(initialCharts.cells)).toEqual(["built"]);
    });

    test("drops a failed chart taken by id, returning its placeholder", () => {
        const failedCharts = new FailedCharts();
        const element = { remove: () => {} };
        failedCharts.add("cells", { id: "unknown", type: "chart_from_a_newer_mdv", param: [] }, element);
        failedCharts.add("cells", { id: "other", type: "heat_map", param: [] });

        expect(failedCharts.take("unknown")?.element).toBe(element);
        expect(failedCharts.take("unknown")).toBeUndefined();
        expect(ids(savedCharts({}, failedCharts).initialCharts.cells)).toEqual(["other"]);
    });

    test("forgets failed charts on the datasources whose charts are cleared", () => {
        const failedCharts = new FailedCharts();
        failedCharts.add("cells", { id: "a" });
        failedCharts.add("genes", { id: "b" });
        failedCharts.clear(["genes"]);
        expect(savedCharts({}, failedCharts).initialCharts).toEqual({ cells: [{ id: "a" }] });

        failedCharts.clear();
        expect(savedCharts({}, failedCharts).initialCharts).toEqual({ cells: [] });
    });

    test("saves a built chart's position only without gridstack, and leaves out one whose config cannot be read", () => {
        const broken: SavableChart = {
            chart: {
                getConfig: () => {
                    throw new Error("not loaded");
                },
                getDiv: () => ({ offsetLeft: 0, offsetTop: 0 }),
            },
            dataSource: { name: "cells" },
        };
        const charts = { built: builtChart("built"), broken };

        const absolute = savedCharts(charts, new FailedCharts(), false);
        expect(absolute.initialCharts.cells).toEqual([
            { id: "built", type: "table_chart", param: ["x"], position: [10, 20] },
        ]);
        expect(absolute.chartErrors).toHaveLength(1);

        expect(savedCharts(charts, new FailedCharts()).initialCharts.cells).toEqual([
            { id: "built", type: "table_chart", param: ["x"] },
        ]);
    });
});

describe("saving a chart shown outside its pane", () => {
    // the workspace preview moves a chart's div into a card at [0, 0], and the card's size becomes the chart's
    function hostedChart(paneGeometry?: { position: [number, number]; size?: [number, number] }): SavableChart {
        return {
            chart: {
                getConfig: () => ({ id: "c", type: "table_chart", param: ["x"], size: [800, 600] }),
                getDiv: () => ({ offsetLeft: 0, offsetTop: 0 }),
                paneGeometry,
            },
            dataSource: { name: "cells" },
        };
    }

    test("keeps its position and size in a free pane", () => {
        const chart = hostedChart({ position: [120, 80], size: [400, 300] });
        const { initialCharts } = savedCharts({ c: chart }, new FailedCharts(), false);

        expect(initialCharts.cells[0]).toMatchObject({ position: [120, 80], size: [400, 300] });
    });

    test("keeps its size in a gridstack pane, where the position is already in the config", () => {
        const chart = hostedChart({ position: [0, 0], size: [400, 300] });
        const { initialCharts } = savedCharts({ c: chart }, new FailedCharts(), true);

        expect(initialCharts.cells[0]).toMatchObject({ size: [400, 300] });
        expect(initialCharts.cells[0]).not.toHaveProperty("position");
    });

    test("is measured as before when nothing hosts it", () => {
        const { initialCharts } = savedCharts({ c: hostedChart() }, new FailedCharts(), false);

        expect(initialCharts.cells[0]).toMatchObject({ position: [0, 0], size: [800, 600] });
    });
});
