import { describe, expect, test } from "vitest";
import { migrateLegacyQueries } from "./imageTableConfig";

const query = { type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 1 };

describe("migrateLegacyQueries", () => {
    test("moves a saved linked column onto the key its method set", () => {
        const config = {
            image_label: "gene_a",
            sortBy: "score",
            queries: { setImageLabel: query, setImageTitle: query, sortBy: query },
        };
        expect(migrateLegacyQueries(config)).toEqual({ image_label: query, image_title: query, sortBy: query });
    });

    test("drops entries that record no active query, and the empty `queries`", () => {
        const config = { sortBy: "score", queries: { sortBy: null } };
        expect(migrateLegacyQueries(config)).toEqual({ sortBy: "score" });
    });

    test("leaves other charts' query entries alone", () => {
        const config = { queries: { setImageLabel: query, someOtherMethod: query } };
        expect(migrateLegacyQueries(config)).toEqual({ image_label: query, queries: { someOtherMethod: query } });
    });

    test("does nothing without queries", () => {
        const config: { image_label: string; queries?: Record<string, unknown> } = { image_label: "x" };
        expect(migrateLegacyQueries(config)).toEqual({ image_label: "x" });
    });
});
