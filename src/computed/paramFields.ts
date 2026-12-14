import { z } from "zod";

/** What kind of value a param holds, so a renderer (read-only now, an editor in V4) can be chosen for it. */
export type ParamKind = "number" | "integer" | "string" | "boolean" | "enum" | "array" | "record" | "object" | "other";

export type ParamField = {
    key: string;
    kind: ParamKind;
    /** The value after the op's schema applied its defaults; the stored value for an unknown field. */
    value: unknown;
    /** The stored params leave it out, and the schema's default supplied it. */
    fromDefault: boolean;
    /** The field's own schema, wrappers included, so `.meta()` can be read from it; none for an unknown field. */
    schema?: z.ZodType;
};

export type ParamFields = {
    fields: ParamField[];
    /** Why the op's schema refused the stored params; the fields are then the stored values. */
    error?: string;
};

type Def = { type: string; innerType?: z.ZodType };

/** The schema under `default`, `optional`, `nullable` and `readonly` wrappers. */
function unwrap(schema: z.ZodType): z.ZodType {
    let s = schema;
    for (;;) {
        const def = s.def as Def;
        if (!def.innerType || !["default", "optional", "nullable", "readonly", "prefault"].includes(def.type)) return s;
        s = def.innerType;
    }
}

function kindOf(schema: z.ZodType): ParamKind {
    const s = unwrap(schema);
    if (s instanceof z.ZodNumber) return s.isInt ? "integer" : "number";
    if (s instanceof z.ZodString) return "string";
    if (s instanceof z.ZodBoolean) return "boolean";
    if (s instanceof z.ZodEnum || s instanceof z.ZodLiteral) return "enum";
    if (s instanceof z.ZodArray) return "array";
    if (s instanceof z.ZodRecord) return "record";
    if (s instanceof z.ZodObject) return "object";
    return "other";
}

/** A value with no schema to say what it is: classified by what it holds. */
function kindOfValue(value: unknown): ParamKind {
    if (typeof value === "number") return Number.isInteger(value) ? "integer" : "number";
    if (typeof value === "string") return "string";
    if (typeof value === "boolean") return "boolean";
    if (Array.isArray(value)) return "array";
    if (value && typeof value === "object") return "record";
    return "other";
}

const unknownFields = (params: Record<string, unknown>, keys: Iterable<string>): ParamField[] =>
    [...keys].map((key) => ({ key, kind: kindOfValue(params[key]), value: params[key], fromDefault: false }));

const issues = (error: z.ZodError) =>
    error.issues.map((i) => (i.path.length ? `${i.path.join(".")}: ${i.message}` : i.message)).join("; ");

/**
 * A node's params as typed fields, read through its op's params schema: in the schema's order,
 * with its defaults applied, then any stored key the schema does not name. Without a schema (the
 * op is missing), or when the schema refuses the params, the stored values are listed as they are.
 */
export function paramFields(schema: z.ZodType | undefined, params: Record<string, unknown>): ParamFields {
    const shape = schema && unwrap(schema) instanceof z.ZodObject ? (unwrap(schema) as z.ZodObject).shape : undefined;
    if (!schema || !shape) return { fields: unknownFields(params, Object.keys(params)) };
    const parsed = schema.safeParse(params);
    if (!parsed.success) return { fields: unknownFields(params, Object.keys(params)), error: issues(parsed.error) };
    const values = parsed.data as Record<string, unknown>;
    const fields: ParamField[] = Object.entries(shape).map(([key, field]) => ({
        key,
        kind: kindOf(field as z.ZodType),
        value: values[key],
        fromDefault: !(key in params) && values[key] !== undefined,
        schema: field as z.ZodType,
    }));
    return {
        fields: [
            ...fields,
            ...unknownFields(
                params,
                Object.keys(params).filter((k) => !(k in shape)),
            ),
        ],
    };
}
