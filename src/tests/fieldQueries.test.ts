import { beforeAll, beforeEach, describe, expect, test, vi } from "vitest";
// Load link_utils before chartConfigUtils so Vitest uses Vite transform (not vi.importActual / Node strip-types).
import { RowsAsColsQuery } from "@/links/link_utils";
import { deserialiseConfig } from "../charts/chartConfigUtils";
import { deserialiseFieldQuery, isSerialisedFieldQuery } from "../charts/fieldQueries";
import { FieldSpecSchema } from "../charts/schemas/ChartConfigSchema";
import type DataStore from "../datastore/DataStore";

const ds = { name: "cells" } as unknown as DataStore;
const query = { type: "RowsAsColsQuery" as const, linkedDsName: "genes", maxItems: 3, subgroupName: "expr" };

beforeAll(() => {
    vi.spyOn(RowsAsColsQuery, "fromSerialized");
});
beforeEach(() => {
    vi.mocked(RowsAsColsQuery.fromSerialized).mockReset();
});

describe("field query registry", () => {
    test("recognises registered query types only", () => {
        expect(isSerialisedFieldQuery(query)).toBe(true);
        // a chart config has a `type` too
        expect(isSerialisedFieldQuery({ type: "scatter_plot", id: "x" })).toBe(false);
        expect(isSerialisedFieldQuery({ type: "toString" })).toBe(false);
        expect(isSerialisedFieldQuery({ type: "__proto__" })).toBe(false);
        expect(isSerialisedFieldQuery(null)).toBe(false);
        expect(isSerialisedFieldQuery("RowsAsColsQuery")).toBe(false);
    });

    test("dispatches by type to the query's own deserialiser", () => {
        const live = { fields: ["a"] };
        vi.mocked(RowsAsColsQuery.fromSerialized).mockReturnValue(live as unknown as RowsAsColsQuery);
        expect(deserialiseFieldQuery(ds, query)).toBe(live);
        expect(RowsAsColsQuery.fromSerialized).toHaveBeenCalledWith(ds, query, undefined);
    });

    test("passes on where to look up the linked datasource", () => {
        const dataSources = { get: () => undefined, all: () => [] };
        vi.mocked(RowsAsColsQuery.fromSerialized).mockImplementation(() => {
            throw new Error("not made here");
        });
        expect(() => deserialiseFieldQuery(ds, query, dataSources)).toThrow("not made here");
        expect(RowsAsColsQuery.fromSerialized).toHaveBeenCalledWith(ds, query, dataSources);
    });

    test("FieldSpecSchema takes a name or a registered query", () => {
        expect(FieldSpecSchema.safeParse("col1").success).toBe(true);
        expect(FieldSpecSchema.safeParse(query).success).toBe(true);
        expect(FieldSpecSchema.safeParse({ type: "Unknown", linkedDsName: "genes", maxItems: 1 }).success).toBe(false);
    });
});

describe("deserialiseConfig", () => {
    test("replaces queries and keeps everything else", () => {
        const live = { fields: ["a"] };
        vi.mocked(RowsAsColsQuery.fromSerialized).mockReturnValue(live as unknown as RowsAsColsQuery);
        const config = deserialiseConfig(
            ds,
            JSON.stringify({ type: "table", title: "t", param: ["x", query], extra: null }),
        );
        expect(config).toEqual({ type: "table", title: "t", param: ["x", live], extra: null });
    });
});
