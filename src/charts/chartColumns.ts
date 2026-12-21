import type DataStore from "@/datastore/DataStore";
import BaseChart from "./BaseChart";
import type { SerialisedParams } from "./chartConfigUtils";
import type { FieldName } from "./charts";
import { isSerialisedFieldQuery } from "./fieldQueries";

/** A column a chart's config refers to: a field, or a serialised query such as rows as columns. */
type ColumnSpec = SerialisedParams[number];

/**
 * The parts of a chart's config that can name columns. Any other entry can too, if the chart's type
 * lists it in `configEntriesUsingColumns`.
 */
export type ConfigUsingColumns = {
    type: string;
    name?: string;
    param?: SerialisedParams | FieldName;
    /** Older configs' colour column: a field, a serialised query, or `{ column: { field } }`. */
    color_by?: ColumnSpec | { column?: { field: FieldName } };
    color_fields?: unknown;
    tooltip?: { column?: FieldName | FieldName[] };
    background_filter?: { column?: FieldName };
    [entry: string]: unknown;
};

/**
 * Every column a chart's config refers to, by field or as a serialised query: its params, colour,
 * tooltip, background filter, and the config entries its type says hold columns. What must be loaded
 * before the chart is constructed. A single param string is made an array in place, as old configs
 * and generated ones can have one.
 */
export function columnsRequiredForChart(config: ConfigUsingColumns): SerialisedParams {
    const set = new Set<ColumnSpec>();
    const p = config.param;

    if (typeof p === "string") {
        // pretty sure there's nothing in BaseChart.types that would get here - single param is ["string"]
        // but the LLM might still generate a config with a single string, or an old config might have one
        console.error(`Unexpected param string '${p}' for ${config.name} - expected array`);
        set.add(p);
        config.param = [p];
    } else if (p) {
        for (const i of p) {
            set.add(i);
        }
    }
    // no 'parameters' is fine: other config entries can still refer to columns

    // a chart with `color_fields` loads them itself, and keeps `color_by` only for older MDV
    // builds (`withLegacyColorBy`): it needs nothing loaded, and may name a column since removed
    const colorBy = config.color_by;
    if (colorBy && !config.color_fields) {
        // LegacyColorBy - can we nip it in the bud so we can use narrower types elsehwere?
        const spec = typeof colorBy === "string" || isSerialisedFieldQuery(colorBy) ? colorBy : colorBy.column?.field;
        if (spec) set.add(spec);
    }
    const tooltipColumn = config.tooltip?.column;
    if (tooltipColumn) {
        for (const i of Array.isArray(tooltipColumn) ? tooltipColumn : [tooltipColumn]) {
            set.add(i);
        }
    }
    const backgroundColumn = config.background_filter?.column;
    if (backgroundColumn && backgroundColumn !== "__none__") {
        set.add(backgroundColumn);
    }

    //are there any config entries that refer to column(s)
    const t = BaseChart.types[config.type];
    // this will probably be handled differently in the (near) future
    // maybe later we could use a decorator to add this to the config?
    // (not sure it'd be necessary - as long as they have a consistent interface)
    for (const entry of t?.configEntriesUsingColumns ?? []) {
        const e = config[entry];
        if (!e) continue;
        for (const i of Array.isArray(e) ? e : [e]) {
            if (typeof i === "string" || isSerialisedFieldQuery(i)) set.add(i);
        }
    }
    return [...set];
}

/** The fields among `fields` whose column has no data loaded in `dataStore`. */
export function missingColumnData(dataStore: DataStore, fields: readonly unknown[]): string[] {
    return fields.filter((field): field is string => typeof field === "string" && !dataStore.columnIndex[field]?.data);
}
