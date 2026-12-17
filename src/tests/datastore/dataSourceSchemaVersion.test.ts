import { describe, expect, test } from "vitest";
import { DataSourceSchema } from "@/charts/schemas/DataSourceSchema";
import {
    DATASOURCE_SCHEMA_VERSION,
    dataSourceSchemaVersion,
    keepWithheldCharts,
    partitionBySchemaVersion,
    splitViewByAvailability,
} from "@/datastore/dataSourceSchemaVersion";

const newer = DATASOURCE_SCHEMA_VERSION + 1;

describe("datasource schema versions", () => {
    test("an entry without schemaVersion is version 1", () => {
        expect(dataSourceSchemaVersion({})).toBe(1);
        expect(dataSourceSchemaVersion({ schemaVersion: "2" })).toBe(1);
        expect(dataSourceSchemaVersion({ schemaVersion: 3 })).toBe(3);
    });

    test("the schema accepts schemaVersion and entries without it", () => {
        const entry = { name: "cells", size: 10, columns: [] };
        expect(DataSourceSchema.safeParse(entry).success).toBe(true);
        expect(DataSourceSchema.safeParse({ ...entry, schemaVersion: 1 }).success).toBe(true);
        expect(DataSourceSchema.safeParse({ ...entry, schemaVersion: 0 }).success).toBe(false);
    });

    test("the schema accepts an empty table, as a derived one is before its rows are computed", () => {
        const entry = { name: "patches", size: 0, columns: [] };
        expect(DataSourceSchema.safeParse(entry).success).toBe(true);
        expect(DataSourceSchema.safeParse({ ...entry, size: -1 }).success).toBe(false);
    });

    test("entries newer than the runtime reads are left out, the rest kept in order", () => {
        const configs = [
            { name: "cells" },
            { name: "patches", schemaVersion: newer },
            { name: "genes", schemaVersion: DATASOURCE_SCHEMA_VERSION },
        ];
        const { readable, unavailable } = partitionBySchemaVersion(configs);
        expect(readable.map((c) => c.name)).toEqual(["cells", "genes"]);
        expect(unavailable).toEqual([{ name: "patches", schemaVersion: newer }]);
    });
});

describe("views with datasources the runtime doesn't have", () => {
    const view = {
        dataSources: { cells: {}, patches: {} },
        initialCharts: {
            cells: [{ id: "a" }],
            patches: [{ id: "b" }],
            // a chart list for a datasource the view doesn't list is withheld too
            ghosts: [{ id: "c" }],
        },
    };
    const has = (name: string) => name === "cells";

    test("shows what it has and withholds the rest with their charts", () => {
        const { shown, withheld, charts } = splitViewByAvailability(view, has);
        expect(shown).toEqual(["cells"]);
        expect(withheld).toEqual(["patches", "ghosts"]);
        expect(charts).toEqual({ cells: [{ id: "a" }] });
    });

    test("saving the view keeps the withheld charts as they were loaded", () => {
        const { withheld } = splitViewByAvailability(view, has);
        const saved = keepWithheldCharts({ cells: [{ id: "a", moved: true }] }, view, withheld);
        expect(saved).toEqual({
            cells: [{ id: "a", moved: true }],
            patches: [{ id: "b" }],
            ghosts: [{ id: "c" }],
        });
    });
});
