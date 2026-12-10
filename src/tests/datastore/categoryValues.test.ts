import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { DataSourceSchema } from "@/charts/schemas/DataSourceSchema";
import DataStore from "@/datastore/DataStore";
import ValidationFindingsStore from "@/lib/ValidationFindingsStore";

/**
 * A categorical column's data are codes into its `values`. A datasources.json column without
 * that list is a schema issue, and when its data arrive it gets placeholder labels and a finding.
 */
describe("categorical columns without values", () => {
    const entry = (columns: Record<string, unknown>[]) => ({ name: "cells", size: 4, columns });

    describe("schema", () => {
        test.each(["text", "text16", "multitext"])("a %s column with no values is an issue on its path", (datatype) => {
            const result = DataSourceSchema.safeParse(
                entry([
                    { field: "x", name: "x", datatype: "double" },
                    { field: "cell_type", name: "Cell type", datatype },
                ]),
            );
            expect(result.success).toBe(false);
            const issues = result.error?.issues ?? [];
            expect(issues).toHaveLength(1);
            expect(issues[0].path).toEqual(["columns", 1, "values"]);
            expect(issues[0].message).toContain("'cell_type'");
        });

        test("a column with values, or a non-categorical column without, is fine", () => {
            const result = DataSourceSchema.safeParse(
                entry([
                    { field: "cell_type", name: "Cell type", datatype: "text", values: ["a", "b"] },
                    { field: "empty", name: "Empty", datatype: "text", values: [] },
                    { field: "x", name: "x", datatype: "double" },
                    { field: "id", name: "id", datatype: "unique" },
                ]),
            );
            expect(result.success).toBe(true);
        });

        test("a column given with its data as an array is fine: its labels come from the data", () => {
            const result = DataSourceSchema.safeParse(
                entry([{ field: "cell_type", name: "Cell type", datatype: "text", data: ["a", "b", "a", "c"] }]),
            );
            expect(result.success).toBe(true);
        });
    });

    describe("DataStore", () => {
        let findings: ValidationFindingsStore;
        beforeEach(() => {
            findings = new ValidationFindingsStore();
            vi.stubGlobal("mdv", { chartManager: { validationFindings: findings } });
            vi.spyOn(console, "error").mockImplementation(() => {});
        });
        afterEach(() => {
            vi.restoreAllMocks();
            vi.unstubAllGlobals();
        });

        const issuesFor = (name: string) =>
            (findings.snapshot.datasources[name] ?? []).flatMap((f) => f.latest?.issues ?? []);

        function codes(bytes: 1 | 2, values: number[]) {
            const buffer = new SharedArrayBuffer(values.length * bytes);
            (bytes === 1 ? new Uint8Array(buffer) : new Uint16Array(buffer)).set(values);
            return buffer;
        }

        /** The constructor is typed with the app's datasource record; a datasources.json entry is what it reads. */
        const makeStore = (size: number, columns: Record<string, unknown>[]) =>
            new DataStore(size, entry(columns) as never);

        test("a text column with no values gets placeholder labels and a finding when its data arrive", () => {
            const ds = makeStore(4, [{ field: "cell_type", name: "Cell type", datatype: "text" }]);
            // the schema issue is recorded as the store is made
            expect(issuesFor("cells").map((i) => i.path)).toEqual(["columns.0.values"]);
            ds.setColumnData("cell_type", codes(1, [0, 2, 1, 2]));

            expect(ds.getColumnValues("cell_type")).toEqual(["cell_type_0", "cell_type_1", "cell_type_2"]);
            expect(ds.columnIndex.cell_type?.getValue(1)).toBe("cell_type_2");
            const issue = issuesFor("cells").find((i) => i.code === "missing_values");
            expect(issue?.path).toBe("columns.cell_type.values");
            expect(issue?.message).toContain("'cell_type'");
        });

        test("a multitext column's unused slots are not codes", () => {
            const ds = makeStore(2, [{ field: "tags", name: "Tags", datatype: "multitext", stringLength: 2 }]);
            ds.setColumnData("tags", codes(2, [1, 65535, 0, 65535]));
            expect(ds.getColumnValues("tags")).toEqual(["tags_0", "tags_1"]);
        });

        test("codes beyond the values list are a finding", () => {
            const ds = makeStore(3, [{ field: "cell_type", name: "Cell type", datatype: "text", values: ["a", "b"] }]);
            ds.setColumnData("cell_type", codes(1, [0, 1, 4]));
            expect(ds.getColumnValues("cell_type")).toEqual(["a", "b"]);
            const issue = issuesFor("cells").find((i) => i.code === "codes_out_of_range");
            expect(issue?.message).toContain("codes up to 4 but only 2 values");
        });

        test("a well-formed column, or one built from an array, records nothing", () => {
            const ds = makeStore(3, [
                { field: "cell_type", name: "Cell type", datatype: "text", values: ["a", "b"] },
                { field: "x", name: "x", datatype: "double" },
            ]);
            ds.setColumnData("cell_type", codes(1, [0, 1, 1]));
            const derived = DataStore.fromColumns("derived", 3, [
                { field: "group", datatype: "text", data: ["p", "q", "p"] },
            ]);
            expect(derived.getColumnValues("group")).toEqual(["p", "q"]);
            expect(findings.hasAny).toBe(false);
        });
    });
});
