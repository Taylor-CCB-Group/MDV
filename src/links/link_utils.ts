import { computed, makeObservable, observable, runInAction } from "mobx";
import type DataStore from "@/datastore/DataStore";
import { isColumnLoaded } from "@/lib/columnTypeHelpers";
import type ChartManager from "../charts/ChartManager";
import { type ChartHost, chartManagerHost, hostForNewChart } from "../charts/chartHost";
import type { ColumnName, DataColumn, DataSource, DataType, FieldName } from "../charts/charts";
import type { loadColumnData } from "../datastore/decorateColumnMethod";
// zod?

export type ChartLink = {
    type: "chart_columnval_link";
    id: string;
    source_chart: string;
    column: ColumnName;
    target_charts: string[];
    set_color: boolean;
    set_title: boolean;
    set_tooltip: boolean;
    set_legend: boolean;
    /** if true, the parm at given parm_index will be set...*/
    set_param: boolean;
    param_index?: number;
};

export type LinkTarget = {
    target_chart: string;
    //maybe we might want to allow for a different column in the source chart to be used to set the target chart's properties...
    //not for now though...
    // source_column: string,
    set_color: boolean;
    set_title: boolean;
    set_tooltip: boolean;
    set_legend: boolean;
    set_param: boolean;
    param_index?: number;
};

export type HighlightColumnLink = {
    type: "highlight_column_link";
    id: string;
    source_ds: string;
    source_column: ColumnName;
    targets: LinkTarget[];
};

/** this is unused, but we may want to review introducing related functionality */
export function addHighlightColumnLink(link: HighlightColumnLink, cm: ChartManager) {
    /// this implementation filled in by copilot & not yet read / used...
    const ds = cm.getDataSource(link.source_ds);
    if (!ds) {
        console.error(`DataStore ${link.source_ds} not found`);
        return;
    }
    const srcCol = ds.columnIndex[link.source_column];
    if (!srcCol) {
        console.error(`Column ${link.source_column} not found in DataStore ${link.source_ds}`);
        return;
    }
    if (!isColumnLoaded(srcCol)) {
        console.error(`${srcCol} not loaded`);
        return;
    }

    async function updateValue(newValue: string) {
        for (const target of link.targets) {
            const targetChart = cm.getChart(target.target_chart);
            if (!targetChart) {
                console.error(`Chart ${target.target_chart} not found`);
                continue;
            }
            if (target.set_color) targetChart.colorByColumn(newValue);
            if (target.set_title) targetChart.setTitle(newValue);
            if (target.set_tooltip) {
                if (targetChart.setToolTipColumn) targetChart.setToolTipColumn(newValue);
                else if (targetChart.config.tooltip) {
                    runInAction(() => (targetChart.config.tooltip.column = newValue));
                }
            }
            if (target.set_param) {
                runInAction(() => {
                    if (target.param_index === undefined) return;
                    targetChart.config.param[target.param_index] = newValue;
                });
            }
        }
    }

    ds.addListener(link.id, async (type: string, data: any) => {
        if (type === "data_highlighted") {
            const newValue = srcCol.values[srcCol.data[data.indexes[0]]];
            updateValue(newValue);
        }
    });
}

/**
 * Add a link between two charts. When the source chart is clicked, the target charts will be updated based on the value of the source chart's column.
 * The column should be a categorical/text column in the source_chart, the value of the highlighted item to be used to set properties on target_charts.
 */
export function addChartLink(link: ChartLink, cm: ChartManager) {
    const chart = cm.charts[link.source_chart];
    if (!chart) {
        console.error(`Chart ${link.source_chart} not found`);
        return;
    }
    const ds = chart.dataSource.dataStore;
    const srcCol = ds.columnIndex[link.column];
    if (!srcCol) {
        console.error(`"chart_columnval_link" link column "${link.column}" not found in dataStore "${ds.name}"`);
        return;
    }
    if (!isColumnLoaded(srcCol)) {
        console.error(`${srcCol} not loaded`);
        return;
    }

    async function updateValue(newValue: string) {
        await cm._getColumnsAsync(ds.name, [link.column]); //may not be necessary as `colorByColumn` is 'decorated' to load column
        // ^^ also, what about the column for the destination chart/ds?
        for (const cid of link.target_charts) {
            const target = cm.getChart(cid);
            if (link.set_color) target.colorByColumn(newValue);
            if (link.set_title) target.setTitle(newValue);
            // if (link.set_legend) chart.setLegend(newValue); //todo
            if (link.set_tooltip) {
                if (target.setToolTipColumn) target.setToolTipColumn(link.column);
                else if (target.config.tooltip) {
                    runInAction(() => (target.config.tooltip.column = newValue));
                }
            }
            if (link.set_param) {
                runInAction(() => {
                    if (link.param_index === undefined) return;
                    if (target.setParamAt) {
                        target.setParamAt(link.param_index, newValue);
                        return;
                    }
                    target.config.param[link.param_index] = newValue;
                    //not sure what the most appropriate way to update non-react charts is... needs some work
                    if (target.config.type === "table_chart") {
                        // good luck setting grid columns etc...
                        // const cols = target.grid.getColumns();
                        // const oldCol = cols[link.param_index];
                        // cols.splice[link.param_index] = { name: newValue, field: newValue, id: newValue, sortable: true, ...oldCol };
                        // target.grid.setColumns(cols);
                        // target.grid.invalidate();
                        // // target.dataModel.setColumns(target.config.param);
                        // target.dataModel.createColumn(newValue);
                        // target.dataModel.removeColumn(oldCol.field, true, true);
                    }
                });
            }
        }
    }

    chart.chart.addListener(link.id, async (type: string, data: any) => {
        if (type === "cell_clicked") {
            // this is specific to HeatMap cells...
            updateValue(data.row);
        }
        if (type === "data_highlighted" && srcCol) {
            const newValue = srcCol.values[srcCol.data[data.indexes[0]]];
            updateValue(newValue);
        }
    });
}

interface IRowAsColumn {
    /** Index of the row in the target data-store, from which other properties can be derived */
    index: number;
    /** Human-readable form of column name */
    name: ColumnName;
    /**
     * Unique identifier for the column, in the form of `"subgroup|name (subgroup)|index"`,
     * used internally for querying the associated column in the parent {@link DataStore}.
     * Defaults to the link's first subgroup key (see {@link fieldNameForSubgroup} for other subgroups).
     */
    fieldName: FieldName;
    /**
     * The actual {@link DataColumn} instance, which will be added to the parent {@link DataStore} when accessed.
     * It should be possible for consumers to access this property directly in order to have an object that can be used
     * for accessing the column (meta)data.
     */
    column: DataColumn<DataType>;
    fieldNameForSubgroup(subgroupKey: string): FieldName;
    columnForSubgroup(subgroupKey: string): DataColumn<DataType>;
}

export type RowsAsColslink = {
    name_column: string;
    name: string;
    subgroups: {
        [sgName: string]: {
            name: string;
            label: string;
            type: string;
        };
    };
    /**
     * added at runtime, observable array corresponding to currently selected/highlighted items.
     * In order to support multiple subgroups, should this be Map<string, IRowAsColumn[]> (or Record, not important)
     */
    observableFields: IRowAsColumn[];
    //^^ what if it was iterator instead of Array? and/or `column` can be a computed value?
    // observableColumns: DataColumn<DataType>[]; //computed?
    /**
     * Added at runtime, given a value appearing in `name_column`, the index of a row corresponding to that value.
     * This can be used in the formation of a {@link FieldName}
     * ! note, we should be able to use 'unique' values in the name_column, and would like to do away with this
     * ^^ this is essentially a bug
     * It is now optional to reflect that it will not be available until `initPromise` resolves.
     */
    valueToRowIndex?: Map<string, number>;
    initPromise: Promise<void>;
    /**
     * Added at runtime: resolves once `observableFields` reflects the linked dataSource's filter and highlight as
     * they are when this is called (after a filter changes, the rows that pass it are worked out asynchronously).
     */
    settled?: () => Promise<void>;
    /**
     * Added at runtime: works out `observableFields` afresh. While a view is loading and the linked dataSource
     * does not have that view's filters yet, this leaves the link with no rows until it does.
     */
    refresh?: () => Promise<void>;
};
/**
 * Represents an active query for a set of columns based on the currently highlighted or filtered rows.
 * ? in cases where only a single (virtual) column is needed, we can still use this interface
 * but only access the first element of the `columns` array?
 * probably better to have a distinct interface for that.
 */
export interface MultiColumnQuery {
    columns: DataColumn<DataType>[]; //could have a generic type for this?
    fields: FieldName[];
    /**
     * When the query is first created, it may need to perform some async initialization:
     * in the case of a `RowsAsColsQuery`, it needs to know the values of the `name_column`
     * in the linked dataSource.
     *
     * Implementation note: as far as this interface is concerned, maybe this
     * could be optional - we could have a conformant `MultiColumnQuery`
     * that doesn't need any async initialization. For example, if it was for
     * generating mock data.
     */
    initialize(): Promise<void>;
}

// unused
// export interface ColumnQuery {
//     column: DataColumn<DataType>;
//     field: FieldName;
// }

type RowsAsColsPrefs = {
    //todo: properties for setting the link to pause / choose between highlighted or filtered data.
    //if paused, that implies we might remember the concrete values of the columns.
    //could maybe have a firstIndex as well as maxItems, for pagination
    maxItems: number;
};
export type RowsAsColsQuerySerialized = {
    linkedDsName: string;
    /**
     * Canonical subgroup key under the link’s `subgroups` (same as {@link RowsAsColsQuery.effectiveSubgroupKey}).
     * Always written by {@link RowsAsColsQuery.toJSON}; older saved configs may omit this (treated as first subgroup).
     * TODO: make required in ChartConfigSchema `RowsAsColsQuerySerializedSchema` once legacy configs are migrated.
     */
    subgroupName?: string;
    type: "RowsAsColsQuery";
} & RowsAsColsPrefs;

class DeserializedQueryError extends Error {
    constructor(
        // maybe something more generic or tailored in future
        public readonly serialized: RowsAsColsQuerySerialized,
        public readonly dataStore: DataStore,
        message: string,
    ) {
        super(message);
        this.name = "DeserializedQueryError";
    }

    // Helper to suggest fixes in UI (not really useful but something to maybe build on later)
    getSuggestions() {
        return {
            missingLink: this.serialized.linkedDsName,
            availableAlternatives: getRowsAsColumnsLinks(this.dataStore, chartManagerHost.dataSources.all()),
            // Could even include Levenshtein distance suggestions
        };
    }
}

/**
 * Represents an active query for a set of columns based on the currently highlighted or filtered rows
 * in a linked {@link DataSource}. Can be used in place of a {@link string} representing a column {@link FieldName}
 *
 * Lazily evaluates with side-effects that will add column metadata into the parent {@link DataStore}, up
 * to the number specified by `maxItems`. Loading column data is handled separately as of now - for example with
 * by a {@link loadColumnData} decorator or `methods_using_columns`.
 *
 * @param link - the link configuration object, with observable properties
 * @param maxItems - the maximum number of columns to return
 * @param subgroupName - optional subgroup key under `link.subgroups` (empty = first subgroup)
 */
export class RowsAsColsQuery implements MultiColumnQuery {
    // it may be logical to make this class be the thing that encapsulates a listener,
    // don't want to introduce extra overhead... but it's probably small.
    // perhaps if rather than just link.observableFields, we have two separate arrays (!or iterators!)
    // and the computed properties can choose between them based on config flags.
    // (i.e. for highlighted vs filtered data)
    // Future: "pause" live updates (keep concrete column ids), pagination (firstIndex + maxItems), etc.
    @observable accessor maxItems: number;
    /** Subgroup key under `link.subgroups`; empty string means "first available subgroup". */
    @observable accessor subgroupName: string;
    constructor(
        public link: RowsAsColslink,
        public linkedDsName: string,
        maxItems = 1,
        subgroupName = "",
    ) {
        this.maxItems = maxItems;
        this.subgroupName = subgroupName;
    }
    /** Resolved subgroup key for column resolution and UI. */
    @computed
    get effectiveSubgroupKey(): string {
        const keys = Object.keys(this.link.subgroups);
        if (keys.length === 0) {
            return "";
        }
        if (this.subgroupName && this.link.subgroups[this.subgroupName]) {
            return this.subgroupName;
        }
        return keys[0];
    }
    @computed
    get columns() {
        // how would we pause this? (see class comment — a paused query might freeze on concrete fields)
        // could be kept in some optional `pausedFields` property?
        const sg = this.effectiveSubgroupKey;
        return this.link.observableFields.slice(0, this.maxItems).map((f) => f.columnForSubgroup(sg));
    }
    @computed
    get fields() {
        const sg = this.effectiveSubgroupKey;
        return this.link.observableFields.slice(0, this.maxItems).map((f) => f.fieldNameForSubgroup(sg));
    }
    /**
     * Resolves when `fields` is ready to be used for a chart that is being added.
     *
     * While a view is loading that is not until the linked dataSource has the filters saved with the view (see
     * `viewFilterReadiness.ts`): before then, `fields` names rows that are about to be filtered out, and a chart
     * built on them would load their columns, draw them, and then change.
     */
    async initialize() {
        await this.link.initPromise;
        await window.mdv.chartManager.whenViewFiltersApplied(this.linkedDsName);
        await this.link.settled?.();
    }
    /**
     * JSON serialisation that can be used to recreate the query object.
     * Always includes `subgroupName` as the canonical subgroup key (see {@link effectiveSubgroupKey}).
     */
    toJSON(): RowsAsColsQuerySerialized {
        const canonical = this.effectiveSubgroupKey;
        if (this.subgroupName && !this.link.subgroups[this.subgroupName]) {
            console.warn(
                `RowsAsColsQuery.toJSON: invalid subgroupName ${JSON.stringify(this.subgroupName)} on link; serializing canonical ${JSON.stringify(canonical)}`,
            );
        }
        return {
            linkedDsName: this.linkedDsName,
            maxItems: this.maxItems,
            type: "RowsAsColsQuery",
            subgroupName: canonical,
        };
    }
    /**
     * @internal This should only be called by the `deserialiseParam` factory method.
     * @param dataSources where the linked datasource is looked up: by default, the host of the chart
     * being constructed, or the old runtime's
     */
    static fromSerialized(
        ds: DataStore,
        serialized: RowsAsColsQuerySerialized,
        dataSources: ChartHost["dataSources"] = hostForNewChart().dataSources,
    ) {
        const link = getRowsAsColumnsLinks(ds, dataSources.all()).find(
            (l) => l?.linkedDs.name === serialized.linkedDsName,
        )?.link;
        if (!link) {
            throw new DeserializedQueryError(serialized, ds, `Link not found for ${serialized.linkedDsName}`);
        }
        const raw = serialized.subgroupName;
        const requested = typeof raw === "string" ? raw.trim() : "";
        if (requested === "") {
            return new RowsAsColsQuery(link, serialized.linkedDsName, serialized.maxItems, "");
        }
        if (!link.subgroups[requested]) {
            const avail = Object.keys(link.subgroups).join(", ");
            throw new DeserializedQueryError(
                serialized,
                ds,
                `subgroupName ${JSON.stringify(requested)} not found on link for ${serialized.linkedDsName}. Available: ${avail || "(none)"}`,
            );
        }
        return new RowsAsColsQuery(link, serialized.linkedDsName, serialized.maxItems, requested);
    }
}

export function getFieldName(sg: string, value: string, index: number) {
    return `${sg}|${value} (${sg})|${index}`;
}

/** Subgroup key from a rows-as-columns `FieldName` (`subgroup|value (subgroup)|index`). */
export function subgroupKeyFromFieldName(field: string): string | null {
    if (!field.includes("|")) {
        return null;
    }
    const prefix = field.split("|")[0];
    return prefix.length > 0 ? prefix : null;
}
/** The parts of a {@link DataStore} that {@link createRowSelector} depends on. */
type RowSource = {
    getHighlightedData(): number[] | undefined;
    /** per-row filter state: 0 means the row passes all filters */
    filterArray: Uint8Array;
    getFilteredIndices(): Promise<ArrayLike<number>>;
};

/**
 * Decides which rows a rows-as-columns link should currently expose, and delivers them to `apply`.
 *
 * The rule is: the highlighted rows that pass the current filter, or if there are none, the filtered rows.
 * (A highlight can include rows that are filtered out: it's saved with the view and restored independently of the
 * filters, and nothing clears it when a filter changes.)
 *
 * `refresh()` should be called on any `filtered` or `data_highlighted` event. It deliberately reads the
 * current state of the store rather than any event payload, so the result doesn't depend on the order in which the
 * events arrive. The filtered rows come from a worker, so a result is dropped if `refresh()` has been called again
 * in the meantime - the latest call always wins regardless of the order in which the async parts finish.
 */
export function createRowSelector(source: RowSource, apply: (rows: ArrayLike<number>) => void) {
    let latest = 0;
    let current: Promise<void> = Promise.resolve();
    /** @returns a promise that resolves once the rows for the store's state at the latest call have been applied */
    return function refresh() {
        const id = ++latest;
        const highlighted = source.getHighlightedData() ?? [];
        const visible = highlighted.filter((i) => source.filterArray[i] === 0);
        if (visible.length > 0) {
            apply(visible);
            current = Promise.resolve();
            return current;
        }
        current = source.getFilteredIndices().then((filtered) => {
            // superseded: whoever superseded us will apply their result; wait for that so that callers
            // awaiting `refresh()` can rely on the link reflecting the final state.
            if (id !== latest) return current;
            apply(filtered);
        });
        return current;
    };
}

/**
 * A given rows-as-columns `link` has a single listener; `observableFields` are subgroup-agnostic row picks.
 * Which matrix/subgroup those rows resolve to is chosen per {@link RowsAsColsQuery} (or per `FieldName` prefix in manual link mode).
 */
async function initRacListener(link: RowsAsColslink, ds: DataStore, tds: DataStore) {
    if (link.initPromise !== undefined) return link.initPromise;
    link.initPromise = new Promise<void>((resolve, reject) => {
        initRacListenerImpl(link, ds, tds).then(resolve, reject);
    });
    return link.initPromise;
}
async function initRacListenerImpl(link: RowsAsColslink, ds: DataStore, tds: DataStore) {
    // didn't want to re-indent this block, so it's only valid to call once as in the above function.
    if (link.initPromise !== undefined) throw new Error("initPromise already set");
    const cm = window.mdv.chartManager;
    const nameCol = tds.columnIndex[link.name_column];
    if (!nameCol) {
        console.error(`Column ${link.name_column} not found in DataStore ${ds.name}`);
        return;
    }
    // make sure this happens before any async stuff so the check above is valid and subsequent calls return early.
    link.observableFields = []; //this will be populated by setFieldsFromFilter below
    makeObservable(link, { observableFields: true });
    await cm.loadColumnSetAsync([link.name_column], tds.name);
    if (!isColumnLoaded(nameCol)) {
        throw new Error(`Column ${link.name_column} not loaded`);
    }

    /**
     * Shared helper to get the name_column value for a given row index.
     * Returns the full unstripped value (e.g., `source#id` for unique columns),
     * matching what `RAColumn.name` uses via `tds.getRowText()`.
     */
    function getNameColumnValue(rowIndex: number): string {
        return tds.getRowText(rowIndex, link.name_column) as string;
    }

    function getValueToRowIndex() {
        const valueToRowIndex = new Map<string, number>();
        // Build the map by iterating all rows and using the shared helper,
        // ensuring keys match what RAColumn.name / rowValueOk will use.
        for (let rowIndex = 0; rowIndex < tds.size; rowIndex++) {
            const value = getNameColumnValue(rowIndex);
            if (valueToRowIndex.has(value)) {
                console.warn(`Multiple rows with the same value '${value}' in column '${link.name_column}'`);
                // Last occurrence wins (overwrite) - preserves existing behavior from non-unique branch
            }
            valueToRowIndex.set(value, rowIndex);
        }
        return valueToRowIndex;
    }

    // we should also add a data structure mapping each name_column value (string) to the index of the corresponding row
    // which seems to assume a 1:1 mapping between name_column values and rows? Or not?
    // While we're here, check for anything that may be inconsistent with our assumptions.
    // Maybe we can have a lot of rows with the same name_column value, returning equivalent rows_as_columns data?
    link.valueToRowIndex = getValueToRowIndex();
    // `IRowAsColumn.fieldName` / `.column` default to the first subgroup for backward compatibility;
    // consumers that care about another subgroup use `fieldNameForSubgroup` / `columnForSubgroup`.
    const firstSubgroupKey = Object.keys(link.subgroups)[0] ?? "";
    if (!firstSubgroupKey) {
        console.error("No subgroups found for link", link);
    }
    /**
     * Ephemeral object for one highlighted/filtered row in a rows-as-columns link.
     * Accessing `column` / `fieldName` (first subgroup) or `*ForSubgroup(sg)` adds/resolves metadata on the parent {@link DataStore}.
     */
    class RAColumn implements IRowAsColumn {
        constructor(public index: number) {}
        @computed
        get name() {
            return getNameColumnValue(this.index);
        }
        fieldNameForSubgroup(subgroupKey: string): FieldName {
            return getFieldName(subgroupKey, this.name, this.index);
        }
        columnForSubgroup(subgroupKey: string): DataColumn<DataType> {
            //https://mobx.js.org/computeds.html
            //"They should not have side effects or update other observables."
            //this will have side effects - I think it's ok, subsequent calls will be idempotent
            //(not sure idempotent is right, thanks copilot, but it will find the columnIndex
            //and return the same DataColumn instance each time)
            //"Avoid creating and returning new observables." - ok
            //"They should not depend on non-observable values."
            return ds.addColumnFromField(this.fieldNameForSubgroup(subgroupKey));
        }
        @computed
        get fieldName(): FieldName {
            return this.fieldNameForSubgroup(firstSubgroupKey);
        }
        @computed
        get column(): DataColumn<DataType> {
            return this.columnForSubgroup(firstSubgroupKey);
        }
    }
    const getField = (index: number) => {
        return new RAColumn(index);
    };
    //! this Array.from could be suboptimal for large numbers of indices
    //at risk of overthinking, but we could have a lazy filteredIndices iterator...
    const refreshFields = createRowSelector(tds, (rows) => {
        // An event that leaves the rows as they were (a highlight announced again, a filter that excludes none of
        // them) must not look like a change: everything observing the link would load and apply its fields again.
        const current = link.observableFields;
        if (current.length === rows.length && current.every((field, i) => field.index === rows[i])) return;
        const vals = Array.from(rows).map(getField);
        runInAction(() => {
            link.observableFields = vals;
        });
    });
    // While a view is loading, the rows that pass the linked dataSource's filter are not the ones the view is
    // going to show until that dataSource's charts have applied the filters saved with them (see
    // viewFilterReadiness.ts). Until then the link exposes no rows at all, so that nothing observing it loads
    // columns for - and draws - rows that are about to be filtered out; it then resolves once, to what is settled.
    let held: Promise<void> | undefined;
    const refresh = (): Promise<void> => {
        if (cm.areViewFiltersApplied(tds.name)) return refreshFields();
        if (!held) {
            if (link.observableFields.length > 0) {
                runInAction(() => {
                    link.observableFields = [];
                });
            }
            held = cm.whenViewFiltersApplied(tds.name).then(() => {
                held = undefined;
                // (not `refreshFields`: another view may have started loading in the meantime)
                return refresh();
            });
        }
        return held;
    };
    let lastRefresh = Promise.resolve();
    link.settled = () => lastRefresh;
    link.refresh = () => {
        lastRefresh = refresh();
        return lastRefresh;
    };
    // both events mean "the answer to which rows we expose may have changed" - see createRowSelector
    // The id has to be unique among the links *to* `tds`: several dataSources can link to it under the same link
    // name (e.g. cells and a grid of spots, both to genes), and a listener added with an id that is already in
    // use replaces the earlier one, which left every link but the last to initialise frozen on its first fields.
    tds.addListener(`rows_as_columns:${ds.name}:${link.name}`, (type) => {
        if (type === "data_highlighted" || type === "filtered") {
            link.refresh?.();
        }
    });
    console.log("settings initial fields for link...", link);
    // if rows are highlighted this sets the fields before it returns; otherwise they follow from a worker
    const initialised = link.refresh();
    if (link.observableFields.length === 0 && !held) {
        runInAction(() => {
            //initial population so sync callers will have something to work with
            link.observableFields = [getField(0)];
        });
    }
    await initialised;
    console.log("link initialized", link);
}
/** `dataStore`'s rows-as-columns links, to datasources found in `dataSources`. */
export function getRowsAsColumnsLinks(dataStore: DataStore, dataSources: readonly DataSource[]) {
    if (dataStore.links) {
        return Object.keys(dataStore.links).flatMap((linkedDsName) => {
            if (!dataStore.links) throw "unreachable";
            const links = dataStore.links[linkedDsName];
            if (links.rows_as_columns) {
                // first pass... there can be only one or zero.
                // how often will users actually want to link multiple dataSources in this way?
                // perhaps not often - but let's handle it so we don't have to change it later or have bugs.
                // There are also multiple subgroups within a single linked dataSource - also important to support.
                // UI should be simpler for the common case with a single linked dataSource/sg.
                // Are there any crazy edge cases we should consider - like indirect links? links to self?
                // !! this should be ok now, but we should test with multiple links.
                const linkedDs = dataSources.find((ds) => ds.name === linkedDsName);
                // not loaded, e.g. written by a newer MDV: queries on it fail on their own (`Link not found`)
                if (!linkedDs) return [];
                // todo make sure the link is reasonably typed
                const link = links.rows_as_columns as RowsAsColslink;
                // we could be lazier about this, especially if we have a lot of links.
                initRacListener(link, dataStore, linkedDs.dataStore);
                return [{ linkedDs, link }];
            }
            return [];
        });
    }
    return [];
}
