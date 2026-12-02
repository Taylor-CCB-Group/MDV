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
