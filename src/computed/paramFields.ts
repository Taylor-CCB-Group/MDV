import { z } from "zod";

/** What kind of value a param holds, so a renderer (read-only now, an editor in V4) can be chosen for it. */
export type ParamKind = "number" | "integer" | "string" | "boolean" | "enum" | "array" | "record" | "object" | "other";

/**
 * The `.meta()` keys a param's editor reads (intraspatial ADR-0026's `ParamMeta`), as far as MDV
 * uses them. Written on the ops' zod schemas; typed by intraspatial's `GlobalMeta` once it is imported.
 */
export type ParamMeta = {
    label?: string;
    /** One-line help; zod's own description is read too. */
    help?: string;
    units?: string;
    step?: number;
    /** A control to draw where the schema can't list the choices; unknown names fall back to the kind's. */
    widget?: string;
    /** `wiring`: set by how the node is connected, so not edited as a value. */
    tags?: string[];
};

export type ParamField = {
    key: string;
    kind: ParamKind;
    /** Its `.meta()`, outer wrappers first; empty for an unknown field. */
    meta: ParamMeta;
    /** The inspector may edit it: a scalar, an enum, an array of enum options, or a named widget. */
    editable: boolean;
    /** An enum's options, or an array's when its items are enum options. */
    options?: readonly (string | number)[];
    /** A number's bounds, from its schema. */
    min?: number;
    max?: number;
    /** The value after the op's schema applied its defaults; the stored value for an unknown field. */
    value: unknown;
    /** The stored params leave it out, and the schema's default supplied it. */
    fromDefault: boolean;
    /** The field's own schema, wrappers included, so its metadata can be read; none for an unknown field. */
    schema?: z.core.$ZodType;
    /** The op's schema does not name it. */
    unknown?: true;
};

export type ParamFields = {
    fields: ParamField[];
    /** Why the op's schema refused the stored params; the fields are then the stored values. */
    error?: string;
};

/** The schema one wrapper in, or the schema itself if it isn't a wrapper. */
function innerOf(s: z.core.$ZodType): z.core.$ZodType {
    if (
        s instanceof z.ZodDefault ||
        s instanceof z.ZodPrefault ||
        s instanceof z.ZodOptional ||
        s instanceof z.ZodNullable ||
        s instanceof z.ZodReadonly
    ) {
        return s.def.innerType;
    }
    return s;
}

/** The schema under `default`, `prefault`, `optional`, `nullable` and `readonly` wrappers. */
function unwrap(schema: z.core.$ZodType): z.core.$ZodType {
    let s = schema;
    for (let inner = innerOf(s); inner !== s; inner = innerOf(s)) s = inner;
    return s;
}

const isRecord = (v: unknown): v is Record<string, unknown> => typeof v === "object" && v !== null;

function kindOf(schema: z.core.$ZodType): ParamKind {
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

const storedFields = (params: Record<string, unknown>, keys: Iterable<string>): ParamField[] =>
    [...keys].map((key) => ({
        key,
        kind: kindOfValue(params[key]),
        meta: {},
        editable: false,
        value: params[key],
        fromDefault: false,
    }));

const str = (v: unknown) => (typeof v === "string" ? v : undefined);

/** The `.meta()` of a schema and the wrappers under it, an outer wrapper's keys first. */
export function metaOf(schema: z.core.$ZodType): ParamMeta {
    const layers: z.core.$ZodType[] = [schema];
    for (let s = schema; s !== unwrap(s); ) {
        s = innerOf(s);
        layers.push(s);
    }
    const meta: ParamMeta = {};
    for (const layer of layers.reverse()) {
        const m = z.globalRegistry.get(layer);
        if (!m) continue;
        const help = str(m.help) ?? str(m.description);
        if (str(m.label)) meta.label = str(m.label);
        if (help) meta.help = help;
        if (str(m.units)) meta.units = str(m.units);
        if (typeof m.step === "number") meta.step = m.step;
        if (str(m.widget)) meta.widget = str(m.widget);
        if (Array.isArray(m.tags)) meta.tags = m.tags.filter((t) => typeof t === "string");
    }
    return meta;
}

function optionsOf(schema: z.core.$ZodType): readonly (string | number)[] | undefined {
    const s = unwrap(schema);
    if (s instanceof z.ZodEnum) return s.options;
    if (s instanceof z.ZodLiteral) return [...s.values].filter((v) => typeof v === "string" || typeof v === "number");
    return undefined;
}

/** A bound zod sets for `int()` alone is no bound to show. */
const bound = (v: number | null) => (v === null || Math.abs(v) >= Number.MAX_SAFE_INTEGER ? undefined : v);

/** A field the schema knows: its kind, metadata, options and bounds, and whether it can be edited. */
function describeField(field: z.core.$ZodType) {
    const kind = kindOf(field);
    const meta = metaOf(field);
    const s = unwrap(field);
    const options = kind === "enum" ? optionsOf(s) : s instanceof z.ZodArray ? optionsOf(s.element) : undefined;
    const editable =
        !meta.tags?.includes("wiring") &&
        (meta.widget !== undefined ||
            ["number", "integer", "string", "boolean", "enum"].includes(kind) ||
            (kind === "array" && options !== undefined));
    return {
        kind,
        meta,
        editable,
        ...(options ? { options } : {}),
        ...(s instanceof z.ZodNumber ? { min: bound(s.minValue), max: bound(s.maxValue) } : {}),
    };
}

const unknownFields = (params: Record<string, unknown>, keys: Iterable<string>): ParamField[] =>
    storedFields(params, keys).map((f) => ({ ...f, unknown: true }));

/** The stored values as they are, when the schema refuses them; the ones it names keep their schema. */
const refusedFields = (params: Record<string, unknown>, shape: Record<string, z.core.$ZodType>): ParamField[] =>
    Object.keys(params).map((key) =>
        key in shape
            ? {
                  key,
                  ...describeField(shape[key]),
                  // Not edited until the stored params parse: an edit is checked against the whole schema.
                  editable: false,
                  value: params[key],
                  fromDefault: false,
                  schema: shape[key],
              }
            : {
                  key,
                  kind: kindOfValue(params[key]),
                  meta: {},
                  editable: false,
                  value: params[key],
                  fromDefault: false,
                  unknown: true,
              },
    );

const issues = (error: z.ZodError) =>
    error.issues.map((i) => (i.path.length ? `${i.path.join(".")}: ${i.message}` : i.message)).join("; ");

/**
 * A node's params as typed fields, read through its op's params schema: in the schema's order,
 * with its defaults applied, then any stored key the schema does not name. Without a schema (the
 * op is missing), or when the schema refuses the params, the stored values are listed as they are.
 */
export function paramFields(schema: z.ZodType | undefined, params: Record<string, unknown>): ParamFields {
    const object = schema && unwrap(schema);
    const shape = object instanceof z.ZodObject ? object.shape : undefined;
    if (!schema || !shape) return { fields: storedFields(params, Object.keys(params)) };
    const parsed = schema.safeParse(params);
    if (!parsed.success) return { fields: refusedFields(params, shape), error: issues(parsed.error) };
    const values = isRecord(parsed.data) ? parsed.data : {};
    const fields: ParamField[] = Object.entries(shape).map(([key, field]) => ({
        key,
        ...describeField(field),
        value: values[key],
        fromDefault: !(key in params) && values[key] !== undefined,
        schema: field,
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
