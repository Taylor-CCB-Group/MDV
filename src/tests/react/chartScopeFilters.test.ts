import { describe, expect, test } from "vitest";
import { getActiveChartScopeFilters } from "@/react/hooks";

describe("getActiveChartScopeFilters", () => {
    test("includes a background filter with a column and categories", () => {
        const background_filter = { column: "cell_type", category: ["T"] };
        expect(getActiveChartScopeFilters({ background_filter })).toEqual([background_filter]);
    });

    test("ignores a background filter that is unset", () => {
        expect(getActiveChartScopeFilters({})).toEqual([]);
        expect(getActiveChartScopeFilters({ background_filter: null } as never)).toEqual([]);
        expect(getActiveChartScopeFilters({ background_filter: { column: null, category: ["T"] } } as never)).toEqual(
            [],
        );
        expect(getActiveChartScopeFilters({ background_filter: { column: "__none__", category: ["T"] } })).toEqual([]);
        expect(getActiveChartScopeFilters({ background_filter: { column: "cell_type", category: [] } })).toEqual([]);
    });
});

describe("getActiveChartScopeFilters with the view's focused regions", () => {
    const followed = { column: "region", categories: ["r2", "r3"] };

    test("replace the chart's own background filter", () => {
        const background_filter = { column: "region", category: "r1" };
        expect(getActiveChartScopeFilters({ background_filter }, followed)).toEqual([
            { column: "region", category: ["r2", "r3"] },
        ]);
    });

    test("apply to a chart without a background filter of its own", () => {
        expect(getActiveChartScopeFilters({}, followed)).toEqual([{ column: "region", category: ["r2", "r3"] }]);
    });

    test("are left to the cells of a grid by region", () => {
        expect(getActiveChartScopeFilters({ grid: { by: "region" } }, followed)).toEqual([]);
    });

    test("leave the chart's own filter when not followed", () => {
        const background_filter = { column: "region", category: "r1" };
        expect(getActiveChartScopeFilters({ background_filter }, null)).toEqual([background_filter]);
    });
});
