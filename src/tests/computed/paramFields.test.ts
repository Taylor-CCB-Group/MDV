import { describe, expect, test } from "vitest";
import { z } from "zod";
import { paramFields } from "@/computed/paramFields";

const field = (schema: z.ZodType, params: Record<string, unknown>, key: string) => {
    const f = paramFields(schema, params).fields.find((x) => x.key === key);
    if (!f) throw new Error(`no field ${key}`);
    return f;
};

describe("paramFields: metadata and what can be edited", () => {
    test("a field carries the .meta() written on it, whether before or after its default", () => {
        const schema = z.object({
            size: z.number().positive().meta({ label: "Patch size", units: "µm", step: 10, help: "Side of a patch" }),
            bins: z.number().int().default(1024).meta({ label: "Bins" }),
            exact: z.boolean().meta({ label: "Exact quantiles" }).default(true),
        });
        const params = { size: 300 };
        expect(field(schema, params, "size").meta).toMatchObject({
            label: "Patch size",
            units: "µm",
            step: 10,
            help: "Side of a patch",
        });
        expect(field(schema, params, "bins").meta.label).toBe("Bins");
        expect(field(schema, params, "exact").meta.label).toBe("Exact quantiles");
    });

    test("zod's own description is read as help", () => {
        const schema = z.object({ seed: z.number().int().describe("Shuffle seed") });
        expect(field(schema, { seed: 1 }, "seed").meta.help).toBe("Shuffle seed");
    });

    test("scalars and enums can be edited; records, objects and fields tagged wiring can't", () => {
        const schema = z.object({
            n: z.number(),
            name: z.string(),
            on: z.boolean(),
            pick: z.enum(["a", "b"]),
            regionKey: z
                .string()
                .default("patch_id")
                .meta({ tags: ["wiring"] }),
            support: z.record(z.string(), z.array(z.string())).default({}),
            nested: z.object({ x: z.number() }).optional(),
        });
        const f = paramFields(schema, { n: 1, name: "x", on: true, pick: "a" }).fields;
        expect(Object.fromEntries(f.map((x) => [x.key, x.editable]))).toEqual({
            n: true,
            name: true,
            on: true,
            pick: true,
            regionKey: false,
            support: false,
            nested: false,
        });
    });

    test("an array can be edited when its items are enum options, or a widget is named for it", () => {
        const schema = z.object({
            stats: z.array(z.enum(["median", "iqr", "mean"])).min(1),
            features: z.array(z.string()).meta({ widget: "columns" }),
            raw: z.array(z.string()),
        });
        const params = { stats: ["median"], features: [], raw: [] };
        expect(field(schema, params, "stats")).toMatchObject({ editable: true, options: ["median", "iqr", "mean"] });
        expect(field(schema, params, "features")).toMatchObject({ editable: true, meta: { widget: "columns" } });
        expect(field(schema, params, "raw").editable).toBe(false);
    });

    test("a record with a named widget can be edited", () => {
        const schema = z.object({ images: z.record(z.string(), z.object({})).meta({ widget: "imageRead" }) });
        expect(field(schema, { images: { dapi: {} } }, "images").editable).toBe(true);
    });

    test("an enum lists its options, and a number its bounds from the schema", () => {
        const schema = z.object({
            pick: z.enum(["a", "b"]).default("a"),
            fraction: z.number().min(0).max(1).default(0),
            permutations: z.number().int().nonnegative().max(100_000).default(999),
        });
        expect(field(schema, {}, "pick").options).toEqual(["a", "b"]);
        expect(field(schema, {}, "fraction")).toMatchObject({ min: 0, max: 1 });
        expect(field(schema, {}, "permutations")).toMatchObject({ min: 0, max: 100_000 });
    });

    test("fields of params the schema refuses, or with no schema, can't be edited", () => {
        const schema = z.object({ size: z.number().positive() });
        expect(paramFields(schema, { size: -1 }).fields.every((f) => !f.editable)).toBe(true);
        expect(paramFields(undefined, { size: 1 }).fields.every((f) => !f.editable)).toBe(true);
    });
});
