/**
 * `(region, instance id)` → DataStore row, for a SpatialData table converted into an MDV
 * datasource.
 *
 * `@spatialdata/core` aligns features to rows of ONE zarr table. The converter may have
 * concatenated several tables into one datasource (`table_handling` `by-region` or
 * `merge`), so those rows are only DataStore rows when the datasource is exactly that
 * table. Otherwise we join on values the converter already wrote to every row:
 * `spatialdata_table_id`, plus the table's own region-key and instance-key obs columns.
 *
 * The join key is always `(region, instance id)`: instance ids are unique only within a
 * region, which is what `region_key` exists to say.
 *
 * A datasource MDV did not convert (no provenance) can still hold a store's table: its regions
 * say which store each row belongs to (`regions.all_regions[r].spatial.file`). See
 * `regionTableLink` and the `regions` plan.
 */

/** The part of a DataStore this needs; a real `DataStore` satisfies it. */
export type TableRowSource = {
    size: number;
    columnsWithData: string[];
    columnIndex: Record<string, { getValue: (index: number) => string | number } | undefined>;
    /** Changes whenever a column's values do (`DataStore.columnVersion`). */
    columnVersion?: (field: string) => number;
};

export type TableRowPlan =
    /** The datasource is the zarr table, in its own order. */
    | { kind: "positional" }
    | {
          kind: "value";
          tableId: string;
          /** Fixed region for every row of the table, when it annotates only one. */
          region?: string;
          /** Column holding each row's region, when the table annotates several. */
          regionColumn?: string;
          instanceColumn: string;
          /** Every column the join reads; they must be loaded first. */
          columns: string[];
      }
    /**
     * The datasource's rows in `regions` (by `regionColumn`) are the table's: joined on the
     * table's instance key when the datasource has that column and one region holds the store,
     * otherwise in order — the k-th row of those regions is table row k.
     */
    | {
          kind: "regions";
          regionColumn: string;
          regions: string[];
          instanceColumn?: string;
          columns: string[];
      }
    | { kind: "unresolved"; reason: string };

/** The regions of a datasource whose SpatialData is the store `spatialDataName`. */
export type RegionTableLink = { regionColumn: string; regions: string[] };

type RegionsConfig = { region_field?: unknown; all_regions?: unknown };

function storeFileOf(region: unknown): unknown {
    if (!region || typeof region !== "object" || !("spatial" in region)) return undefined;
    const { spatial } = region;
    return spatial && typeof spatial === "object" && "file" in spatial ? spatial.file : undefined;
}

/** Which of a datasource's regions are drawn from the store `spatialDataName`, if any. */
export function regionTableLink(regions: unknown, spatialDataName: string | undefined): RegionTableLink | undefined {
    if (!spatialDataName || !regions || typeof regions !== "object") return undefined;
    const { region_field, all_regions }: RegionsConfig = regions;
    if (typeof region_field !== "string" || !all_regions || typeof all_regions !== "object") return undefined;
    const keys = Object.entries(all_regions)
        .filter(([, region]) => storeFileOf(region) === spatialDataName)
        .map(([key]) => key);
    return keys.length > 0 ? { regionColumn: region_field, regions: keys } : undefined;
}

/**
 * The `regions` plan for a table found through the datasource's regions: `instanceKey` is the
 * table's own (its SpatialData attrs), used when the datasource has a column of that name.
 */
export function planRegionTableRows(
    link: RegionTableLink,
    instanceKey: string | undefined,
    columnNames: readonly string[],
): TableRowPlan {
    // instance ids are unique within one element; across regions sharing a store they repeat
    const instanceColumn =
        instanceKey && link.regions.length === 1 && columnNames.includes(instanceKey) ? instanceKey : undefined;
    return {
        kind: "regions",
        regionColumn: link.regionColumn,
        regions: link.regions,
        instanceColumn,
        columns: instanceColumn ? [link.regionColumn, instanceColumn] : [link.regionColumn],
    };
}

export type TableRowResolver = {
    /**
     * DataStore row for each instance id in `region`; `-1` where there is none.
     *
     * `tableRows` are the zarr-table rows `@spatialdata/core` aligned to the same ids.
     * Only the positional path reads them — the value join ignores them.
     */
    resolveRows(region: string, ids: ArrayLike<string>, tableRows: ArrayLike<number>): Int32Array;
};

type TableProvenance = {
    spatialdata_name?: unknown;
    table_name?: unknown;
    table_id?: unknown;
    region?: unknown;
    region_key?: unknown;
    instance_key?: unknown;
};

const TABLE_ID_COLUMN = "spatialdata_table_id";

function provenanceTables(provenance: unknown): TableProvenance[] {
    if (!provenance || typeof provenance !== "object" || !("tables" in provenance)) return [];
    return Array.isArray(provenance.tables) ? provenance.tables : [];
}

function regionsOf(table: TableProvenance): string[] {
    if (typeof table.region === "string") return [table.region];
    if (Array.isArray(table.region)) return table.region.filter((region) => typeof region === "string");
    return [];
}

/**
 * Decide how rows of `tableName` (from the SpatialData object `spatialDataName`) reach
 * rows of a datasource, from the `spatialdata_tables` provenance the converter wrote
 * into its config.
 */
export function planTableRows(
    provenance: unknown,
    tableName: string,
    spatialDataName: string | undefined,
): TableRowPlan {
    const tables = provenanceTables(provenance);
    // A single-table group keeps the table's own row order. No provenance at all is a
    // datasource matched by name, from before the converter recorded any.
    if (tables.length <= 1) return { kind: "positional" };

    const named = tables.filter((table) => table.table_name === tableName);
    const matches =
        spatialDataName === undefined ? named : named.filter((table) => table.spatialdata_name === spatialDataName);
    if (matches.length !== 1) {
        return {
            kind: "unresolved",
            reason: `${matches.length} tables named '${tableName}' from '${spatialDataName ?? "?"}'`,
        };
    }

    const table = matches[0];
    if (typeof table.table_id !== "string" || typeof table.instance_key !== "string" || !table.instance_key) {
        return { kind: "unresolved", reason: `table '${tableName}' has no table_id or instance_key` };
    }
    const regions = regionsOf(table);
    const regionColumn = regions.length > 1 && typeof table.region_key === "string" ? table.region_key : undefined;
    if (regions.length !== 1 && !regionColumn) {
        return { kind: "unresolved", reason: `table '${tableName}' has no usable region` };
    }
    return {
        kind: "value",
        tableId: table.table_id,
        region: regionColumn ? undefined : regions[0],
        regionColumn,
        instanceColumn: table.instance_key,
        columns: [TABLE_ID_COLUMN, ...(regionColumn ? [regionColumn] : []), table.instance_key],
    };
}

function positionalResolver(size: number): TableRowResolver {
    return {
        resolveRows(_region, ids, tableRows) {
            const rows = new Int32Array(ids.length).fill(-1);
            for (let i = 0; i < ids.length; i++) {
                const row = tableRows[i];
                if (row !== undefined && row >= 0 && row < size) rows[i] = row;
            }
            return rows;
        },
    };
}

/** `\0` cannot occur in a zarr element name. */
function joinKey(region: string, id: string) {
    return `${region}\0${id}`;
}

function valueResolver(source: TableRowSource, plan: Extract<TableRowPlan, { kind: "value" }>): TableRowResolver {
    const tableIds = source.columnIndex[TABLE_ID_COLUMN];
    const instances = source.columnIndex[plan.instanceColumn];
    const regions = plan.regionColumn ? source.columnIndex[plan.regionColumn] : undefined;
    const rowByKey = new Map<string, number>();
    if (tableIds && instances) {
        for (let row = 0; row < source.size; row++) {
            if (tableIds.getValue(row) !== plan.tableId) continue;
            const region = regions ? String(regions.getValue(row)) : plan.region;
            if (region === undefined) continue;
            const key = joinKey(region, String(instances.getValue(row)));
            if (!rowByKey.has(key)) rowByKey.set(key, row);
        }
    }
    return {
        resolveRows(region, ids) {
            const rows = new Int32Array(ids.length);
            for (let i = 0; i < ids.length; i++) {
                rows[i] = rowByKey.get(joinKey(region, ids[i])) ?? -1;
            }
            return rows;
        },
    };
}

function regionsResolver(source: TableRowSource, plan: Extract<TableRowPlan, { kind: "regions" }>): TableRowResolver {
    const regionValues = source.columnIndex[plan.regionColumn];
    const instances = plan.instanceColumn ? source.columnIndex[plan.instanceColumn] : undefined;
    const inRegions = new Set(plan.regions);
    const rows: number[] = [];
    const rowById = new Map<string, number>();
    if (regionValues) {
        for (let row = 0; row < source.size; row++) {
            if (!inRegions.has(String(regionValues.getValue(row)))) continue;
            if (!instances) rows.push(row);
            else {
                const id = String(instances.getValue(row));
                if (!rowById.has(id)) rowById.set(id, row);
            }
        }
    }
    return {
        resolveRows(_region, ids, tableRows) {
            const out = new Int32Array(ids.length).fill(-1);
            for (let i = 0; i < ids.length; i++) {
                if (instances) out[i] = rowById.get(ids[i]) ?? -1;
                else {
                    const tableRow = tableRows[i];
                    if (tableRow !== undefined && tableRow >= 0 && tableRow < rows.length) out[i] = rows[tableRow];
                }
            }
            return out;
        },
    };
}

/**
 * Built once per datasource, size and plan, and reused by every element and layer that
 * asks — including a batch of unique ids from a future points → cells join. Keyed by
 * value so a fresh-but-equal plan does not rebuild the join index. An edit to a column the
 * join reads (its version changes) replaces the plan's resolver.
 */
const resolverCache = new WeakMap<TableRowSource, Map<string, { versions: string; resolver: TableRowResolver }>>();

/**
 * The resolver for `plan` over `source`, or `undefined` while the columns the join reads
 * have not loaded (or the plan cannot be resolved at all).
 */
export function getTableRowResolver(source: TableRowSource, plan: TableRowPlan): TableRowResolver | undefined {
    if (plan.kind === "unresolved") return undefined;
    if (plan.kind !== "positional" && !plan.columns.every((column) => source.columnsWithData.includes(column))) {
        return undefined;
    }

    const key =
        plan.kind === "positional"
            ? `positional\0${source.size}`
            : plan.kind === "regions"
              ? ["regions", source.size, plan.regionColumn, plan.instanceColumn ?? "", ...plan.regions].join("\0")
              : [source.size, plan.tableId, plan.region ?? "", plan.regionColumn ?? "", plan.instanceColumn].join("\0");
    const versions =
        plan.kind === "positional" ? "" : plan.columns.map((column) => source.columnVersion?.(column) ?? 0).join("\0");
    let bySource = resolverCache.get(source);
    if (!bySource) {
        bySource = new Map();
        resolverCache.set(source, bySource);
    }
    const cached = bySource.get(key);
    if (cached?.versions === versions) return cached.resolver;
    const resolver =
        plan.kind === "positional"
            ? positionalResolver(source.size)
            : plan.kind === "regions"
              ? regionsResolver(source, plan)
              : valueResolver(source, plan);
    bySource.set(key, { versions, resolver });
    return resolver;
}

/** Feature id → DataStore row, dropping features with no row. */
export function datasourceRowsByFeatureId(
    resolver: TableRowResolver,
    region: string,
    featureIds: ArrayLike<string>,
    tableRows: ArrayLike<number>,
): Map<string, number> {
    const rows = resolver.resolveRows(region, featureIds, tableRows);
    const rowByFeatureId = new Map<string, number>();
    for (let i = 0; i < rows.length; i++) {
        if (rows[i] >= 0) rowByFeatureId.set(featureIds[i], rows[i]);
    }
    return rowByFeatureId;
}
