import DataStore from "@/datastore/DataStore";
import type { DerivedDataSource } from "./computedSpec";

/**
 * What an op with a `datasource` output returns: its rows, column by column, keyed by field.
 * Numbers as typed or plain arrays; text as strings, which the DataStore encodes.
 */
export type DerivedTable = {
    size: number;
    columns: Record<string, ArrayLike<number> | readonly string[]>;
};

export function isDerivedTable(v: unknown): v is DerivedTable {
    if (typeof v !== "object" || v === null || !("size" in v) || !("columns" in v)) return false;
    return typeof v.size === "number" && typeof v.columns === "object" && v.columns !== null;
}

function columnData(table: DerivedTable, field: string): (number | string)[] {
    const data = table.columns[field];
    if (!data) throw new Error(`Derived table has no column "${field}"`);
    if (data.length !== table.size) {
        throw new Error(`Derived column "${field}" has ${data.length} rows, not ${table.size}`);
    }
    const values: (number | string)[] = [];
    for (let i = 0; i < data.length; i++) values.push(data[i]);
    return values;
}

/**
 * The node that makes a derived datasource's rows: the one whose output declares its `key`
 * column. Other nodes writing the datasource add columns to those rows, joined on the key.
 */
export function baseNode(ds: DerivedDataSource): string {
    const base = ds.columns.find((c) => c.field === ds.key)?.node;
    if (!base) throw new Error(`Derived datasource "${ds.name}": no node outputs its key "${ds.key}"`);
    return base;
}

/** What a joined column holds where a row has no value: NaN for numbers, "" for text. */
function missingFill(datatype: string): number | string {
    return datatype === "text" || datatype === "text16" || datatype === "unique" || datatype === "multitext"
        ? ""
        : Number.NaN;
}

/**
 * One table from the results of every node that writes `ds`: the base node's rows, in its order,
 * with each other node's columns joined on `ds.key` (which those nodes return as a column without
 * declaring it). A row another node has no value for, or every row of a node that has no result
 * (`results` lacks it, e.g. it failed), gets NaN or "" in that node's columns.
 */
export function joinDerivedTable(ds: DerivedDataSource, results: ReadonlyMap<string, unknown>): DerivedTable {
    const base = baseNode(ds);
    const table = results.get(base);
    if (!isDerivedTable(table)) throw new Error(`Node "${base}" did not return a table`);
    if (ds.nodes.length === 1) return table;
    const keys = table.columns[ds.key];
    if (!keys || keys.length !== table.size) throw new Error(`Node "${base}" did not return its key "${ds.key}"`);
    const columns: DerivedTable["columns"] = {};
    for (const c of ds.columns) if (c.node === base) columns[c.field] = table.columns[c.field];
    for (const node of ds.nodes) {
        if (node === base) continue;
        const own = ds.columns.filter((c) => c.node === node);
        const other = results.get(node);
        if (!isDerivedTable(other)) {
            for (const c of own) columns[c.field] = new Array(table.size).fill(missingFill(c.datatype));
            continue;
        }
        const otherKeys = other.columns[ds.key];
        if (!otherKeys) throw new Error(`Node "${node}" did not return the join key "${ds.key}"`);
        // the usual case: the same rows in the same order (zonal stats over a patch grid)
        let aligned = otherKeys.length === table.size;
        for (let i = 0; aligned && i < table.size; i++) aligned = otherKeys[i] === keys[i];
        let rowOf: Int32Array | undefined;
        if (!aligned) {
            const index = new Map<number | string, number>();
            for (let i = 0; i < otherKeys.length; i++) index.set(otherKeys[i], i);
            rowOf = new Int32Array(table.size);
            for (let i = 0; i < table.size; i++) rowOf[i] = index.get(keys[i]) ?? -1;
        }
        for (const c of own) {
            const data = other.columns[c.field];
            if (!data) throw new Error(`Node "${node}" did not return its column "${c.field}"`);
            if (!rowOf) {
                columns[c.field] = data;
                continue;
            }
            const fill = missingFill(c.datatype);
            const out: (number | string)[] = new Array(table.size);
            for (let i = 0; i < table.size; i++) out[i] = rowOf[i] < 0 ? fill : data[rowOf[i]];
            columns[c.field] = typeof fill === "number" ? Float64Array.from(out, Number) : out.map(String);
        }
    }
    return { size: table.size, columns };
}

/** A DataStore holding a derived datasource's rows: every column loaded, nothing to fetch. */
export function derivedDataStore(ds: DerivedDataSource, table: DerivedTable): DataStore {
    return DataStore.fromColumns(
        ds.name,
        table.size,
        ds.columns.map(({ field, name, datatype }) => ({ field, name, datatype, data: columnData(table, field) })),
    );
}

/**
 * Write a new result into a store of the same size and columns, as a data change, so charts on
 * it redraw rather than rebuild. Returns false, changing nothing, when the shape differs.
 */
export function updateDerivedDataStore(store: DataStore, ds: DerivedDataSource, table: DerivedTable): boolean {
    if (store.size !== table.size || store.columns.length !== ds.columns.length) return false;
    if (ds.columns.some((c) => store.columnIndex[c.field]?.datatype !== c.datatype)) return false;
    // check every column before writing any, so a bad result leaves the store as it was
    const data = ds.columns.map((c): [string, (number | string)[]] => [c.field, columnData(table, c.field)]);
    for (const [field, values] of data) store.replaceColumnData(field, values);
    store.dataChanged(
        ds.columns.map((c) => c.field),
        false,
    );
    return true;
}

/**
 * Tables with the same columns, one after another: a partitioned node's samples, stacked. Text
 * columns stay strings; numbers become a Float64Array.
 */
export function concatDerivedTables(tables: readonly DerivedTable[], fields: readonly string[]): DerivedTable {
    const size = tables.reduce((n, t) => n + t.size, 0);
    const columns: DerivedTable["columns"] = {};
    for (const field of fields) {
        const parts = tables.map((t) => t.columns[field]);
        const text = parts.some((p) => p !== undefined && p.length > 0 && typeof p[0] === "string");
        if (text) {
            const out: string[] = [];
            for (let i = 0; i < tables.length; i++) {
                const p = parts[i];
                for (let r = 0; r < tables[i].size; r++) out.push(p ? String(p[r]) : "");
            }
            columns[field] = out;
            continue;
        }
        const out = new Float64Array(size);
        let o = 0;
        for (let i = 0; i < tables.length; i++) {
            const p = parts[i];
            for (let r = 0; r < tables[i].size; r++) out[o + r] = p ? Number(p[r]) : Number.NaN;
            o += tables[i].size;
        }
        columns[field] = out;
    }
    return { size, columns };
}
