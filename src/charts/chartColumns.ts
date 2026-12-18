import type DataStore from "@/datastore/DataStore";
import BaseChart from "./BaseChart";

/**
 * Every column a chart's config refers to, by field or as a serialised query: its params, colour,
 * tooltip, background filter, and the config entries its type says hold columns. What must be loaded
 * before the chart is constructed. A single param string is made an array in place, as old configs
 * and generated ones can have one.
 */
export function columnsRequiredForChart(config: any): any[] {
    const set = new Set<any>();
    let p = config.param;

    if (!p) {
        //no 'parameters',
        //*but there could be other config entries / methods that refer to columns*
        // return [];
    } else if (typeof p === "string") {
        // pretty sure there's nothing in BaseChart.types that would get here - single param is ["string"]
        // but the LLM might still generate a config with a single string, or an old config might have one
        console.error(`Unexpected param string '${config.param}' for ${config.name} - expected array`);
        set.add(p);
        p = [p];
        config.param = p;
    } else {
        for (const i of p) {
            set.add(i);
        }
    }
    // a chart with `color_fields` loads them itself, and keeps `color_by` only for older MDV
    // builds (`withLegacyColorBy`): it needs nothing loaded, and may name a column since removed
    if (config.color_by && !config.color_fields) {
        // LegacyColorBy - can we nip it in the bud so we can use narrower types elsehwere?
        if (config.color_by.column) {
            set.add(config.color_by.column.field);
        } else {
            set.add(config.color_by);
        }
    }
    if (config.tooltip) {
        if (config.tooltip.column) {
            if (Array.isArray(config.tooltip.column)) {
                for (const i of config.tooltip.column) {
                    set.add(i);
                }
            } else {
                set.add(config.tooltip.column);
            }
        }
    }
    if (config.background_filter) {
        if (config.background_filter.column && config.background_filter.column !== "__none__") {
            set.add(config.background_filter.column);
        }
    }

    //are there any config entries that refer to column(s)
    const t = BaseChart.types[config.type];
    // this will probably be handled differently in the (near) future
    // maybe later we could use a decorator to add this to the config?
    // (not sure it'd be necessary - as long as they have a consistent interface)
    if (t.configEntriesUsingColumns) {
        t.configEntriesUsingColumns.forEach((x) => {
            let e = config[x];
            if (e) {
                e = Array.isArray(e) ? e : [e];
                for (const i of e) {
                    set.add(i);
                }
            }
        });
    }
    return [...set];
}

/** The fields among `fields` whose column has no data loaded in `dataStore`. */
export function missingColumnData(dataStore: DataStore, fields: readonly unknown[]): string[] {
    return fields.filter((field): field is string => typeof field === "string" && !dataStore.columnIndex[field]?.data);
}
