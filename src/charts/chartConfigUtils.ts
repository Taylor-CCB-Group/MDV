import { action, makeAutoObservable, observable } from "mobx";
import type DataStore from "@/datastore/DataStore";
import type { FieldSpec, FieldSpecs } from "@/lib/columnTypeHelpers";
import { isArray } from "@/lib/utils";
import { logChartValidationError } from "@/lib/validationLogging";
import type { TooltipConfig } from "@/react/scatter_state";
import { getRandomString } from "@/utilities/Utilities";
import type BaseChart from "./BaseChart";
import type { BaseConfig } from "./BaseChart";
import type { ChartHost } from "./chartHost";
import type { FieldName } from "./charts";
import { deserialiseFieldQuery, isSerialisedFieldQuery } from "./fieldQueries";
import { getChartConfigSchema } from "./schemas/ChartConfigRegistry";
import { BaseConfigSchema, type ChartConfig, type SerialisedFieldQuery } from "./schemas/ChartConfigSchema";

/**
 * This is a utility module for handling the serialisation and deserialisation of chart configurations.
 *
 * In particular, with the introduction of dynamic column queries, we need to be able to represent these.
 * There are essentially three lifecycle stages for something that specifies a column in a chart configuration:
 * - A `string` representing a concrete column name (which may have special formatting to indicate it's a linked column)
 * - A live object representing a query that will return observable column (e.g. RowsAsColsQuery)
 * - A serialised object representing the query that can be stored in a JSON object.
 *
 * A lot of existing charts expect strings, and we have mechanisms for instrumenting these to accept a query object -
 * but this requires manual adaptation of the code in a way that can be error-prone.
 *
 * It is hoped that in most cases newer charts based on React will be able to handle the query objects directly,
 * as long as it is clear at what point the configuration object is serialised and deserialised, they should be able
 * to use simple hooks, which will transparently return appropriate column objects (as in, with actual column data)
 * without being too concerned about the serialisation format etc.
 *
 * ! as well as RowsAsColsQuery, I may implement some synthetic mock column types that can be used for testing.
 * ^^ perhaps we could try to design the error-reporting mechanism to describe something that we could reproduce without the original data???
 */

// const ParamSpec = {
//     "linkedDsName": "genes",
//         "maxItems": 10,
//             "type": "RowsAsColsQuery"
// }
// consider having synthetic columns that can be used for testing...
// possibly including things like multi-text columns that automatically mutate over time...
// - maybe serialised if it's loaded from a file, but internally do we allow it to be a live RowAsColsQuery?
type SerialisedColumnParam = FieldName | SerialisedFieldQuery;
export type SerialisedParams = SerialisedColumnParam[];
/** @param dataSources where a live query's linked datasource is looked up (see `RowsAsColsQuery.fromSerialized`) */
export function deserialiseParam(ds: DataStore, param: SerialisedColumnParam, dataSources?: ChartHost["dataSources"]) {
    //! should we consider making this whole thing async so that we can know that whatever is needed is loaded?
    // this may not be the best place to do that, but it's a thought...
    const result = typeof param === "string" ? param : deserialiseFieldQuery(ds, param, dataSources);
    if (!result) {
        // this happens with unexpected array...
        throw new Error(`Failed to deserialise param: ${JSON.stringify(param)}`);
    }
    return result;
}

export function getConcreteFieldNames(fieldSpec: FieldSpec | FieldSpecs) {
    if (isArray(fieldSpec)) {
        // throw new Error("Not implemented");
        return fieldSpec.flatMap((f) => (typeof f === "string" ? f : f.fields));
    }
    //! nb, previously unused, now changing the signature to return string array
    //(I've had it with checking for array or string)
    return typeof fieldSpec === "string" ? [fieldSpec] : fieldSpec.fields;
}

/**
 * We use this only as an intermediate step in AddChartDialogReact, as of this writing.
 */
export function serialiseConfig(config: any) {
    // we should find any mapped column queries and replace relevant values with a representation of that
    //the idea is that anywhere we previously had a column name, we can have a query object
    // Is this enough?
    // (as long as we don't have some vanilla chart with column query nonsense in it...)
    // n.b. now using `toJSON()` in favour of `toString()` where possible - but there isn't a default `toJSON()`
    // for arbitrary objects, so still using stringification here.
    const serialized = JSON.parse(JSON.stringify(config));

    //! pending more generic approach to serialising queries...
    //in principle, react-based charts shouldn't have any trouble with the above...
    // if (config.color_by) {
    //     serialized.color_by = getConcreteFieldName(config.color_by);
    // }
    return serialized;
}
/**
 *
 * ! this may be precisely the kind of place where zod would be appropriate.
 * not currently used
 *
 * @returns resulting `config` object if there were no errors, otherwise an object with
 *  the potentially compromised result, and a list of err
 */
/**
 * Recursively deserializes a value, handling strings, objects that need deserialization, arrays, and nested objects.
 */
function deserialiseValueRecursive(ds: DataStore, value: any): any {
    // Handle null/undefined
    if (value == null) {
        return value;
    }

    // Handle primitives (string, number, boolean)
    if (typeof value !== "object") {
        return value;
    }

    // Handle arrays - recursively deserialize each element
    if (isArray(value)) {
        return value.map((item) => deserialiseValueRecursive(ds, item));
    }

    // Handle saved queries (e.g. RowsAsColsQuery), whatever their type
    if (isSerialisedFieldQuery(value)) {
        return deserialiseParam(ds, value);
    }

    // Handle plain objects - recursively deserialize all properties
    const result: any = {};
    for (const key in value) {
        if (Object.prototype.hasOwnProperty.call(value, key)) {
            result[key] = deserialiseValueRecursive(ds, value[key]);
        }
    }
    return result;
}

export function deserialiseConfig(ds: DataStore, serialConfig: any) {
    // we need to know which DataSource this is associated with to be able to deserialize
    const exceptions: { error: Error | unknown; key: string; value: any }[] = [];
    const config = JSON.parse(serialConfig, (key, value) => {
        if (isSerialisedFieldQuery(value)) {
            try {
                return deserialiseParam(ds, value);
            } catch (error) {
                exceptions.push({
                    error,
                    key,
                    value,
                });
                return value;
            }
        }
        return value;
    });
    return exceptions.length ? { config, exceptions } : config;
}

/**
 * This will be called by the chart constructor to set up the config object, as well as properties on the chart object
 * for observing changes to the config object.
 *
 * Implementation notes in progress:
 * - with the addition of zod schema passing in here, we should be associating the resulting return-type more formally
 *   with generic `C`
 * - should we have functions that only operate on config objects?
 *   (in future we might not even need Chart objects, just config objects and components that can render them)
 * - is the config.set property safe?
 * - we should definitely have clearer expression of the notion of SerialisedConfig vs RuntimeConfig types.
 *
 * @param originalConfig
 * @param chart
 */
export function initialiseChartConfig<C extends BaseConfig, T extends BaseChart<C>>(originalConfig: C, chart: T) {
    let config: C = JSON.parse(JSON.stringify(originalConfig));
    normalizeLegacyColorLegendConfig(config);
    if (!config.id) {
        // what about when we duplicate a chart?
        config.id = getRandomString();
    }

    // Validate the config using the registered schema for this chart type. This happens before
    // deserialization, on the serialised copy, and after the chart is given an id: a new chart has
    // none until now, and the schema requires one.
    const schema = getChartConfigSchema(config.type, config.version);
    const validate = schema ?? BaseConfigSchema;
    const result = validate.safeParse(config);
    if (!result.success) {
        logChartValidationError(config as unknown as ChartConfig, result.error);
    }

    // Recursively deserialize the entire config object
    config = deserialiseValueRecursive(chart.dataStore, config) as C;

    // Handle special properties that need additional processing beyond deserialization
    if (originalConfig.color_by) {
        const colorBy = (config as any).color_by;
        (config as any).color_by = undefined;
        chart.deferredInit(() => {
            if (!chart.colorByColumn) {
                console.error("chart does not have colorByColumn method, but had color_by in config");
                return;
            }
            // The method itself takes a string - but our decorated version takes what we're giving it...
            (chart.colorByColumn as any)?.(colorBy);
        });
    }

    const configWithTooltip = config as unknown as TooltipConfig;
    const tooltipColumn = configWithTooltip.tooltip?.column;
    if (tooltipColumn) {
        // Convert deserialized tooltip column to concrete field names
        if (isArray(tooltipColumn)) {
            (config as any).tooltip.column = getConcreteFieldNames(tooltipColumn);
        } else {
            const concreteFieldNames = getConcreteFieldNames(tooltipColumn);
            (config as any).tooltip.column = concreteFieldNames[0];
            chart.deferredInit(() => {
                if (chart.setToolTipColumn) chart.setToolTipColumn(tooltipColumn);
            });
        }
    }

    // Handle queries - any methodsUsingColumns that don't have an associated ColumnQueryMapper methodToConfigMap
    // **we need better analysis of conditions under which this is still relevant.**
    chart.deferredInit(
        action(() => {
            const c = config as any;
            const queries = c.queries;
            if (!queries) return;

            for (const method in queries) {
                const sq = queries[method];
                if (!sq) {
                    continue;
                }
                try {
                    //TODO- this may not be correct wrt to adapting to/from array...
                    //BUT IT SEEMS LIKE WE MIGHT ACTUALLY FINALLY BE ABLE TO DROP THIS SECTION ENTIRELY???
                    console.warn(`Applying serialized query '${sq}' via a method we hope to remove...`);
                    (chart as any)[method](sq);
                } catch (e) {
                    console.error("failed to run query", method, config.type, sq, e);
                }
            }
        }),
    );

    // makeAutoObservable(config);
    Object.defineProperty(chart, "config", {
        get: () => config,
        set: (v) => {
            // this will be invoked after initialiseConfig returns in BaseChart constructure,
            // so we no long makeAutoObservable(config) above, but this will apply it there
            config = v; // re-assigning config ref in this closure is not really relevant now;
            //we are using makeAutoObservable and not referring to config directly...
            // - this should be a good place to call a method that will update the chart based on the new config
            // current BaseChart.setParams() should probably be replaced.
            //! - maybe better to have separate methods given that we start need logic like update legend based on color/params
            // this should only happen with config objects that haven't been observed yet...
            // the selection is replaced wholesale on every pointer move while it's edited; deep
            // observability would convert it each time and put every deck.gl read of its
            // coordinates behind a proxy
            makeAutoObservable<typeof config, "selectionFeatureCollection">(config, {
                selectionFeatureCollection: observable.ref,
            });
        },
    });

    //? had some weird issue with chart.deferredInit() here...
    setTimeout(() => {
        // defer this until after the constructor has finished
        chart.mobxAutorun(() => {
            // setTitle also sets config.title - which is what we're observing here...
            // so we got warnings about setTitle mutating config.title 'outside an action' (at least it didn't go into infinite loop).
            // perhaps title.textContent could be a computed value and we may not need this autorun at all...
            // this.title.textContent = config.title;
            // we can now safely call this.setTitle() without warnings as it avoids unnecessary config.title changes.
            chart.setTitle(config.title);
        });
    });
    // note: a previous version of this used makeObservable for keeping track of onDataFiltered...
    // that worked, with extra extraneous number that changed to be observed by the hook...
    // What I have now done is change DataStore to be observable, and added a method for getting filtered indices
    // in a way that can be shared by different charts (react or otherwise).

    return config;
}

type LegacyColorLegendConfig = {
    color_legend?: {
        display?: boolean;
        dsiplay?: boolean;
    };
};

function normalizeLegacyColorLegendConfig(config: LegacyColorLegendConfig) {
    const colorLegend = config.color_legend;
    if (!colorLegend) {
        return;
    }
    // Older Python-generated projects used `dsiplay`; normalize it once so later code only reads `display`.
    if (colorLegend.display === undefined && typeof colorLegend.dsiplay === "boolean") {
        colorLegend.display = colorLegend.dsiplay;
    }
}

/**
 * Runs `use` once every column a chart config refers to has loaded data, where the config may refer to columns
 * through live queries. `use` is where the chart should be constructed.
 *
 * A {@link RowsAsColsQuery}'s `fields` follow the filter/highlight on the linked dataSource, which can settle
 * (asynchronously, e.g. a filter applied by another chart as the view loads) while columns are being loaded. If the
 * fields are read once before loading and again afterwards - as happens when the chart constructor resolves `param`,
 * `tooltip.column` etc. - the second read can name a column that was never loaded. So we resolve every spec, load
 * whatever is missing, and resolve again, until a pass in which nothing was missing.
 *
 * `use` is called in the same synchronous run as that final check, so no event (not even an already-queued promise
 * reaction) can change the queries in between. That is why this takes a callback rather than resolving and leaving
 * the caller to carry on: resuming from an `await` is already too late. `use` must not be async.
 *
 * @param getSpecs every column spec referred to by the config (strings and/or serialised/live queries) - called
 * again on each attempt so that it reflects the current state of the config
 * @param getMissing returns the subset of `fields` that doesn't have loaded data
 * @param load loads data for the given specs (including initialising queries)
 * @param maxLoads how many times to load before giving up; the columns are checked again after the last one
 * @param dataSources where live queries' linked datasources are looked up: the old runtime's by default
 * @returns the result of `use`
 */
export async function withLoadedColumns<T>(
    ds: DataStore,
    getSpecs: () => SerialisedColumnParam[],
    getMissing: (fields: string[]) => string[],
    load: (specs: SerialisedColumnParam[]) => Promise<unknown>,
    use: () => T,
    maxLoads = 5,
    dataSources?: ChartHost["dataSources"],
): Promise<T> {
    for (let loads = 0; loads <= maxLoads; loads++) {
        const specs = getSpecs();
        const params = specs.map((p) => deserialiseParam(ds, p, dataSources));
        // `fields` of a query isn't valid until its link has initialised
        await Promise.all(params.map((p) => (typeof p === "string" ? undefined : p.initialize())));
        // nothing from here to the end of `use()` may be async
        // `use` will read the config as it is now, so if that changed while we waited, start again with what it says
        const current = getSpecs();
        if (current.length !== specs.length || current.some((spec, i) => spec !== specs[i])) continue;
        const fields = params.flatMap(getConcreteFieldNames);
        if (getMissing(fields).length === 0) return use();
        if (loads < maxLoads) await load(specs);
    }
    throw new Error("Column query kept changing while loading data for chart");
}
