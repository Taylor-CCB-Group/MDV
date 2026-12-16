import { describe, expect, test } from "vitest";
import type { FieldSpecs } from "../../lib/columnTypeHelpers";
import { colorLegendField, migrateColorBy, withLegacyColorBy } from "../../react/colorFields";

describe("migrateColorBy", () => {
    test("a saved color_by becomes the one colour column, and is dropped", () => {
        const config = migrateColorBy({ type: "DeckScatter", color_by: "cluster" });
        expect(config.color_fields).toEqual(["cluster"]);
        expect("color_by" in config).toBe(false);
    });

    test("the legacy object form names its column's field", () => {
        expect(migrateColorBy({ color_by: { column: { field: "cluster" } } }).color_fields).toEqual(["cluster"]);
    });

    test("the colour settings exist, so that setting them is observed", () => {
        const config = migrateColorBy({ color_fields: ["a"], hideMissing: true });
        expect(config).toMatchObject({
            log_color_scale: false,
            trim_color_scale: "none",
            fallbackOnZero: false,
            hideMissing: true,
        });
    });

    test("an active link in color_by stays a link, as saved or live", () => {
        const saved = { type: "RowsAsColsQuery", linkedDsName: "genes", subgroupName: "scores", maxItems: 10 };
        expect(migrateColorBy({ color_by: saved }).color_fields).toEqual([saved]);
        const live = { fields: ["CD3E"], columns: [] };
        expect(migrateColorBy({ color_by: live }).color_fields).toEqual([live]);
    });

    test("no colour, no columns; color_fields already set wins", () => {
        expect(migrateColorBy({}).color_fields).toEqual([]);
        const config = migrateColorBy({ color_by: "old", color_fields: ["a", "b"] });
        expect(config.color_fields).toEqual(["a", "b"]);
        expect("color_by" in config).toBe(false);
    });
});

describe("withLegacyColorBy", () => {
    type Saved = { color_by?: unknown; color_fields: FieldSpecs };

    test("a saved view keeps the first colour column as color_by, for older MDV builds", () => {
        const config = withLegacyColorBy<Saved>({ color_fields: ["a", "b"] });
        expect(config.color_by).toBe("a");
        expect(config.color_fields).toEqual(["a", "b"]);
    });

    test("no colour column, no color_by", () => {
        const config = withLegacyColorBy({ color_fields: [], color_by: undefined });
        expect("color_by" in config).toBe(false);
    });

    test("loading it again gives the same colour columns", () => {
        const saved = withLegacyColorBy<Saved>({ color_fields: ["a", "b"] });
        expect(migrateColorBy(saved).color_fields).toEqual(["a", "b"]);
    });
});

describe("colorLegendField", () => {
    test("the first colour column, unless each cell has a column of its own", () => {
        const config = { type: "DeckScatter", color_fields: ["a", "b"] };
        expect(colorLegendField(config)).toBe("a");
        expect(colorLegendField({ ...config, grid: { by: "color_fields", split: "categories" } })).toBe("a");
        expect(colorLegendField({ ...config, grid: { by: "color_fields", split: "columns" } })).toBeUndefined();
        expect(colorLegendField({ ...config, color_fields: [] })).toBeUndefined();
    });
});
