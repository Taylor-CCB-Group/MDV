import { describe, expect, test } from "vitest";
import BaseChart from "@/charts/BaseChart";
import ChartManager from "@/charts/ChartManager";

// a chart type with no other config entries that name columns
BaseChart.types.required_columns_test = { class: BaseChart, name: "required columns test" };

/** The columns ChartManager loads before it makes a chart from a saved config. */
const required = (config: Record<string, unknown>): unknown[] =>
    ChartManager.prototype._getColumnsRequiredForChart.call(null, { type: "required_columns_test", ...config });

describe("_getColumnsRequiredForChart", () => {
    test("a saved color_by is loaded", () => {
        expect(required({ color_by: "cluster" })).toEqual(["cluster"]);
        expect(required({ color_by: { column: { field: "cluster" } } })).toEqual(["cluster"]);
    });

    test("a saved color_by that is a query is loaded", () => {
        const query = { type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 1 };
        expect(required({ color_by: query })).toEqual([query]);
    });

    test("color_by kept beside color_fields for older builds is not loaded", () => {
        expect(required({ color_by: "removed", color_fields: ["removed", "b"] })).toEqual([]);
    });
});
