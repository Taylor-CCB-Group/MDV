import { render, screen, within } from "@testing-library/react";
import { beforeEach, describe, expect, test, vi } from "vitest";
import ValidationFindingsStore from "@/lib/ValidationFindingsStore";
import { DatasourceFindings, datasourceIssueRows } from "@/react/components/DataQualitySection";

const mocks = vi.hoisted<{
    chartManager: { dataSources: { name: string }[]; validationFindings: ValidationFindingsStore | undefined };
}>(() => ({ chartManager: { dataSources: [], validationFindings: undefined } }));

vi.mock("@/react/hooks", () => ({
    useChartManager: () => mocks.chartManager,
}));

const rawConfig = {
    name: "cells",
    columns: [
        { field: "x", datatype: "double" },
        { field: "cell_type", datatype: "text" },
    ],
};

describe("Settings › Data quality: datasources", () => {
    beforeEach(() => {
        mocks.chartManager.dataSources = [{ name: "cells" }, { name: "genes" }];
        mocks.chartManager.validationFindings = new ValidationFindingsStore();
    });

    test("lists each datasource, with its findings, whether or not there are SpatialData stores", () => {
        const store = new ValidationFindingsStore();
        store.addDatasourceFinding("cells", {
            issues: [{ path: "columns.1.values", message: "Column 'cell_type' is text but has no values list" }],
            rawConfig,
        });
        mocks.chartManager.validationFindings = store;
        render(<DatasourceFindings />);

        const cells = screen.getByRole("region", { name: "Datasource cells" });
        expect(within(cells).getByText("Column 'cell_type' is text but has no values list")).toBeTruthy();
        // the column is named by its field, not its index in datasources.json
        expect(within(cells).getByText("columns.cell_type.values")).toBeTruthy();
        const genes = screen.getByRole("region", { name: "Datasource genes" });
        expect(within(genes).getByText("No issues found.")).toBeTruthy();
    });

    test("lists a datasource that has findings but was not loaded", () => {
        const store = new ValidationFindingsStore();
        store.addDatasourceFinding("newer", {
            issues: [{ path: "schemaVersion", message: "Written by a newer MDV", code: "newer_schema_version" }],
        });
        mocks.chartManager.validationFindings = store;
        render(<DatasourceFindings />);

        const newer = screen.getByRole("region", { name: "Datasource newer" });
        expect(within(newer).getByText("Written by a newer MDV")).toBeTruthy();
    });

    test("one row per issue, once each, keeping a path it cannot resolve", () => {
        const store = new ValidationFindingsStore();
        const issue = { path: "columns.cell_type.values", message: "no labels", code: "missing_values" };
        store.addDatasourceFinding("cells", { issues: [issue] });
        store.addDatasourceFinding("cells", {
            issues: [
                { path: "columns.7.datatype", message: "Invalid option" },
                { path: "size", message: "Required" },
            ],
            rawConfig,
        });
        const rows = datasourceIssueRows(store.snapshot.datasources.cells ?? []);
        expect(rows.map((r) => r.path).sort()).toEqual(["columns.7.datatype", "columns.cell_type.values", "size"]);
    });
});
