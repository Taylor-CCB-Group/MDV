import { action, autorun } from "mobx";
import type React from "react";
import { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from "react";
import type { BaseConfig } from "@/charts/BaseChart";
import type Dimension from "@/datastore/Dimension";
import type RangeDimension from "@/datastore/RangeDimension";
import { type CategoryFilterColumn, compileCategoryFilter, getCategoryFilterIndices } from "@/lib/categoryFilterUtils";
import {
    allColumnsLoaded,
    type FieldSpec,
    type FieldSpecs,
    flattenFields,
    isColumnLoaded,
} from "@/lib/columnTypeHelpers";
import {
    type FilterArrayLike,
    getOwnerVisibleRows,
    isRowFilteredByOtherOwner,
    type RowScopePredicate,
    rowsInMask,
    scopeMaskOf,
} from "@/lib/filterOwnership";
import { isArray, notEmpty, parseDelimitedString } from "@/lib/utils";
import type { CategoricalDataType, ColumnName, DataColumn, DataType, LoadedDataColumn } from "../charts/charts";
import { getProjectURL } from "../dataloaders/DataLoaderUtil";
import { getRandomString } from "../utilities/Utilities";
import { useChartManagerContext } from "./chartManagerContext";
import type { SelectionDialogConfig } from "./components/SelectionDialogReact";
import type { VivRoiConfig } from "./components/VivMDVReact";
import { useChart, useDataStore } from "./context";
import { shouldRefreshFilteredIndices } from "./filteredIndicesUtils";
import { useRegionScale } from "./scatter_state";

/** Region constraint for `filterPoly` — restricts the polygon filter to rows in a specific region. */
export type FilterPolyRegionOpts = { regionField: string; regionValue: string };
type ChartScopeCategoryFilter = {
    column: ColumnName;
    category?: string | string[] | null;
};
type ChartScopeConfig = {
    background_filter?: ChartScopeCategoryFilter;
    category_filters?: ChartScopeCategoryFilter[];
    grid?: { by: string } | null;
};

let nextFilteredIndicesListenerId = 0;

function isAllCategoryFilter(category?: string | string[] | null) {
    if (category == null) return true;
    if (isArray(category)) return category.length === 0 || category.includes("all");
    return category === "" || category === "all";
}

export function getActiveChartScopeFilters(config: ChartScopeConfig) {
    const filters: ChartScopeCategoryFilter[] = [];
    // A chart with a cell per region shows every region; each cell narrows to its own rows.
    const backgroundFilter = config.grid?.by === "region" ? undefined : config.background_filter;
    if (
        backgroundFilter?.column &&
        backgroundFilter.column !== "__none__" &&
        !isAllCategoryFilter(backgroundFilter.category)
    ) {
        filters.push(backgroundFilter);
    }

    for (const filter of config.category_filters ?? []) {
        if (!isAllCategoryFilter(filter.category)) {
            filters.push(filter);
        }
    }
    return filters;
}

function getChartScopeFilterKey(filters: ChartScopeCategoryFilter[]) {
    return JSON.stringify(filters.map(({ column, category }) => ({ column, category })));
}

function isChartScopeFilterColumn(column: unknown): column is CategoryFilterColumn {
    if (typeof column !== "object" || column === null) return false;
    if (!("datatype" in column) || !("values" in column) || !("data" in column)) {
        return false;
    }
    const datatype = column.datatype;
    return (
        (datatype === "text" || datatype === "text16" || datatype === "multitext") &&
        Array.isArray(column.values) &&
        column.data != null
    );
}

/**
 * Get the chart's config.
 *
 * Must be used within a ChartContext.
 *
 * Provided type parameter is not checked - in future it could probably
 * be inferred from the chart type.
 */
export function useConfig<T>() {
    const { config } = useChart();
    return config as T & BaseConfig; //todo: strict/inferred typing
}
export function useChartManager() {
    const chartManager = useChartManagerContext();
    const globalChartManager = typeof window !== "undefined" ? window.mdv?.chartManager : undefined;
    const resolvedChartManager = chartManager ?? globalChartManager;
    if (!resolvedChartManager) {
        throw new Error("ChartManager is not available yet.");
    }
    return resolvedChartManager;
}
export function useViewManager() {
    return useChartManager().viewManager;
}
export function useChartSize() {
    const chart = useChart();
    // return chart.config.size; // not so well behaved?
    const div = chart.contentDiv;
    const [size, setSize] = useState([div.clientWidth, div.clientHeight]);
    useLayoutEffect(() => {
        const resize = () => {
            setSize([div.clientWidth, div.clientHeight]);
        };
        const observer = new ResizeObserver(resize);
        observer.observe(div);
        return () => observer.unobserve(div);
    }, [div]);
    return size;
}

//this method works in popout windows and has debouncing
// to avoid excessive updates when resizing is expensive
export function useDebouncedChartSize(delay: number = 300) {
    const chart = useChart();
    const div = chart.contentDiv;
    const [size, setSize] = useState([div.clientWidth, div.clientHeight]);
    const timeoutRef = useRef<number | null>(null);

    useLayoutEffect(() => {
        const win = chart.__doc__.defaultView;
        if (!win) return;
        const resize = () => {
            if (timeoutRef.current !== null) {
                win.clearTimeout(timeoutRef.current);
            }
            timeoutRef.current = win.setTimeout(() => {
                setSize([div.clientWidth, div.clientHeight]);
                timeoutRef.current = null;
            }, delay);
        };
        const observer = new ResizeObserver(resize);
        observer.observe(div);
        win.addEventListener("resize", resize);
        return () => {
            if (timeoutRef.current !== null) {
                win.clearTimeout(timeoutRef.current);
            }
            observer.unobserve(div);
            win.removeEventListener("resize", resize);
        };
    }, [div, chart.observable.container, delay]);
    return size;
}

/**
 * Get the chart's ID.
 *
 * Must be used within a ChartContext.
 */
export function useChartID(): string {
    const chart = useChart();
    if (!chart.config.id) {
        // we were hitting this because of the way BaseReactChart was still using original config
        // after super constructor had used a copy of it to set up the chart...
        console.assert(chart.config.id, "chart.config.id should not be undefined");
        action(() => {
            chart.config.id = getRandomString();
        })();
    }
    return chart.config.id;
}

/** Get the document the chart is currently assigned to, which changes when popped-out.
 * Used for mouse events etc that were previously on `window` to allow dragging out of the chart itself.
 * @deprecated - use `useOuterContainer` instead.
 */
export function useChartDoc() {
    const chart = useChart();
    return chart.__doc__;
}

/**
 * Get the theme of the app
 * @returns mode of theme (dark/light)
 */
export function useTheme() {
    const chartManager = useChartManager();
    const [theme, setTheme] = useState<"dark" | "light">(chartManager.theme);

    useEffect(() => {
        const disposer = autorun(() => {
            setTheme(chartManager.theme);
        });

        return () => disposer();
    }, [chartManager]);

    return theme;
}

/**
 * Returns the columns associated with with the chart's `config.param` property.
 *
 * This will be used in the context of an initialized chart -
 * which means that we assert that all columns are loaded, so consumers of this hook
 * should be off-the-hook in terms of checking the `data` property.
 *
 * **this assertion is tested internally and we throw an exception if not true**
 *
 *  but the underlying logic should be evaluated, particularly with regard to
 *  - 'live virtual column queries'
 *  - in general, anything that involves changing `config.param` during the life of a chart.
 *  - the notion that columns may be lazy, such that we could indeed return unloaded column and let chart decide when the data is needed.
 *
 * The current intention is to implement such features in a way that
 * by the time `param` is mutated, the new columns are loaded;
 * this should help check that, or highlight whether that logic should be altered.
 */
export function useParamColumns(): LoadedDataColumn<DataType>[] {
    const chart = useChart();
    const { columnIndex } = chart.dataStore;
    const columns = useMemo(() => {
        const param = chart.config.param;
        if (!param) return [];
        if (typeof param === "string") return [columnIndex[param]];
        // we could make sure they are loaded as well...
        if (!isArray(param)) {
            //must be a query object...
            //!no - in that case, it should be a one-element array with a query object
            // return param.columns;
            throw new Error("config.param should always be an array");
        }
        // const param = chart.config.param as FieldName[]; // up for review with query objects etc.
        //@ts-expect-error non-string 'name' as index; if we had 'concrete fieldName' version of config.param?
        return param.map((name) => columnIndex[name]);
    }, [chart.config.param, columnIndex]) as DataColumn<DataType>[];
    // note that columns is 'any' here as of this writing
    // - so this isn't an exhaustive check and ts will have limited capacity to help us.
    // but we should be fairly safe to assume that once we get past here, we have `LoadedDataColumn`s
    if (!allColumnsLoaded(columns)) {
        throw new Error(
            "we always expect that param columns are loaded by the time we try to use them... this shouldn't happen",
        );
    }
    return columns;
}

/**
 * Given field specs from a config object, return the (loaded) columns associated with it.
 * If the spec is for some active column that changes at runtime, this will set up appropriate
 * (re)loading.
 */
export function useFieldSpecs(specs?: FieldSpecs | FieldSpec) {
    const chart = useChart();
    const chartManager = useChartManager();
    // consider different loading strategies, lazy vs eager column data
    //todo generic type with corresponding check when loaded
    const [columns, setColumns] = useState<DataColumn<any>[]>([]);
    //I'm dubious about this...
    useEffect(() => {
        if (!specs) {
            setColumns([]);
            return;
        }
        // a load can finish after a later one (or after this effect is gone): only the latest
        // request, while the effect is active, may set the columns
        let active = true;
        let latestRequest = 0;
        const dispose = autorun(() => {
            const request = ++latestRequest;
            const fieldNames = flattenFields(specs);
            if (!fieldNames) {
                setColumns([]);
                return;
            }
            // if this is less efficient than it could be with already loaded columns,
            // we could fix it upstream - although there'll always be some async...
            // but then that's generally the case with setState etc
            // console.log("loading columns", fieldNames);
            chartManager.loadColumnSet(fieldNames, chart.dataStore.name, () => {
                if (!active || request !== latestRequest) return;
                const { columnIndex } = chart.dataStore;
                const columns = fieldNames.map((f) => columnIndex[f]).filter(notEmpty);
                setColumns(columns);
            });
        });
        return () => {
            active = false;
            dispose();
        };
    }, [specs, chart.dataStore, chartManager]);
    return columns;
}
export function useFieldSpec(spec?: FieldSpec) {
    const fieldSpecs = useMemo(() => (spec ? [spec] : []), [spec]);
    const arr = useFieldSpecs(fieldSpecs);
    if (!arr) return undefined;
    if (arr.length === 0) return undefined;
    return arr[0];
}

/** version of {@link useParamColumns} that only returns columns once they've been loaded */
export function useParamColumnsExperimental(): LoadedDataColumn<DataType>[] {
    const chart = useChart();
    const chartManager = useChartManager();
    const { columnIndex } = chart.dataStore;
    const [columns, setColumns] = useState<LoadedDataColumn<DataType>[]>([]);
    // const columns = useMemo(() => {
    useEffect(() => {
        return autorun(() => {
            const param = chart.config.param;
            if (!isArray(param)) throw "config.param should always be an array";
            const dsName = chart.dataStore.name;
            if (!param || param.length === 0) {
                setColumns([]);
                return;
            }
            const renderedParam = param.flatMap((p) => (typeof p === "string" ? p : p.fields));
            chartManager.loadColumnSet(renderedParam, dsName, () => {
                const cols = renderedParam.map((name) => columnIndex[name]).filter(notEmpty);
                if (!allColumnsLoaded(cols)) throw "bad column state";
                setColumns(cols);
            });
            return;
        });
    }, [chart.config.param, columnIndex, chart.dataStore, chartManager]);
    return columns;
}

/**
 * version of {@link useParamColumns} which returns a sorted column array based on config.order
 */
export function useOrderedParamColumns<
    T extends { order?: Record<string, number> } = SelectionDialogConfig,
>(): LoadedDataColumn<DataType>[] {
    const chart = useChart();
    const chartManager = useChartManager();
    const { columnIndex } = chart.dataStore;
    const config = useConfig<T>();
    const [orderedParams, setOrderedParams] = useState<LoadedDataColumn<DataType>[]>([]);

    useEffect(() => {
        const disposer = autorun(() => {
            const param = config.param;
            if (!isArray(param)) throw "config.param should always be an array";
            const dsName = chart.dataStore.name;
            if (!param || param.length === 0) {
                setOrderedParams([]);
                return;
            }
            const renderedParam = param.flatMap((p) => (typeof p === "string" ? p : p.fields));
            chartManager.loadColumnSet(renderedParam, dsName, () => {
                // Get the loaded columns
                const cols = renderedParam.map((name) => columnIndex[name]).filter(notEmpty);
                if (!allColumnsLoaded(cols)) throw "bad column state";

                // Sort the columns based on config.order if it exists
                const orderMap = config.order;
                if (orderMap) {
                    const sortedCols = [...cols].sort((a, b) => {
                        const orderA = orderMap[a.field];
                        const orderB = orderMap[b.field];
                        const valA = orderA === undefined ? Number.MAX_SAFE_INTEGER : orderA;
                        const valB = orderB === undefined ? Number.MAX_SAFE_INTEGER : orderB;
                        return valA - valB;
                    });
                    setOrderedParams(sortedCols);
                } else {
                    setOrderedParams(cols);
                }
            });
            return;
        });

        // Cleanup the disposer
        return () => disposer();
    }, [config.param, config.order, columnIndex, chart.dataStore, chartManager]);

    return orderedParams;
}

/** If the chart in current context has an associated region, referred to by the key `config.region`, this should return it
 * such that relevant information (like image URL, associated geojson layers...) can be retrieved.
 */
export function useRegion() {
    const config = useConfig<VivRoiConfig>();
    const { regions } = useDataStore();
    const region = useMemo(() => {
        if (!regions) return undefined;
        //we could add a dash of zod here?
        //at the moment, this just returns 'any'.
        return regions.all_regions[config.region];
    }, [config.region, regions]);
    return region;
}

/**
 * Exposes datastore filtered-row invalidations as a simple React state dependency.
 *
 * `DataStore#getFilteredIndices()` caches a promise on the store, and many hooks need
 * a React-visible signal when that cache is invalidated by filtering or data edits.
 * The returned counter increments on the datastore events that can change the set of
 * rows available to downstream filtered-index consumers.
 */
function useFilteredIndicesRefreshVersion() {
    const dataStore = useDataStore();
    const listenerKeyRef = useRef<string | null>(null);
    let listenerKey = listenerKeyRef.current;
    if (listenerKey === null) {
        listenerKey = `filtered-indices-${nextFilteredIndicesListenerId++}`;
        listenerKeyRef.current = listenerKey;
    }
    const [refreshVersion, setRefreshVersion] = useState(0);

    useEffect(() => {
        const listener = (type: string) => {
            if (!shouldRefreshFilteredIndices(type)) {
                return;
            }
            setRefreshVersion((version) => version + 1);
        };

        dataStore.addListener(listenerKey, listener);
        return () => dataStore.removeListener(listenerKey);
    }, [dataStore, listenerKey]);

    return refreshVersion;
}

export function useChartScopeFilterPredicate() {
    const dataStore = useDataStore();
    const chartManager = useChartManager();
    const config = useConfig<ChartScopeConfig>();
    const activeFilters = getActiveChartScopeFilters(config);
    const filterKey = getChartScopeFilterKey(activeFilters);
    const [loadedFilterKey, setLoadedFilterKey] = useState("");

    useEffect(() => {
        if (activeFilters.length === 0) {
            setLoadedFilterKey(filterKey);
            return;
        }

        let cancelled = false;
        const filterColumns = activeFilters.map(({ column }) => column);
        const columnPromise = chartManager._getColumnsAsync(dataStore.name, filterColumns);

        if (!columnPromise) {
            setLoadedFilterKey(filterKey);
            return;
        }

        columnPromise
            .then(() => {
                if (!cancelled) setLoadedFilterKey(filterKey);
            })
            .catch((error: unknown) => {
                console.warn("failed to load chart-scope filter columns", error);
                if (!cancelled) setLoadedFilterKey("");
            });

        return () => {
            cancelled = true;
        };
    }, [chartManager, dataStore.name, filterKey]);

    const predicate = useMemo<RowScopePredicate | null>(() => {
        if (activeFilters.length === 0) {
            return null;
        }
        if (loadedFilterKey !== filterKey) {
            return null;
        }

        const filtersWithColumns = activeFilters.flatMap((filter) => {
            const column = dataStore.columnIndex[filter.column];
            if (!isColumnLoaded(column) || !isChartScopeFilterColumn(column)) {
                return [];
            }
            return [{ filter, column }];
        });

        if (filtersWithColumns.length !== activeFilters.length) {
            console.warn("chart-scope filter columns were not loaded");
            return null;
        }

        // compiled once per filter change: the per-row test must not read (observable) config
        const matchers = filtersWithColumns.map(({ filter, column }) =>
            compileCategoryFilter(column, filter.category ?? null),
        );
        if (matchers.length === 1) return matchers[0];
        return (rowIndex: number) => {
            for (const matches of matchers) {
                if (!matches(rowIndex)) return false;
            }
            return true;
        };
    }, [dataStore.columnIndex, filterKey, loadedFilterKey]);

    return {
        predicate,
        ready: activeFilters.length === 0 || (loadedFilterKey === filterKey && predicate !== null),
        /** Changes when a scope column's values are edited in place, which the predicate reads live. */
        version: activeFilters.map(({ column }) => dataStore.columnVersion(column)).join(":"),
    };
}

/**
 * The chart-scope predicate evaluated once per row (null without one), so that each filter change
 * tests a byte per row rather than calling the predicate: the scope rarely changes, the filter
 * often does.
 */
export function useChartScopeMask({ predicate, ready, version }: ReturnType<typeof useChartScopeFilterPredicate>) {
    const ds = useDataStore();
    const size = ds.size;
    return useMemo(() => {
        // the predicate keeps its identity when a scope column is edited in place; `version` does not
        version;
        return ready && predicate ? scopeMaskOf(predicate, size) : null;
    }, [predicate, ready, size, version]);
}

function useScopedFilteredIndices(
    chartScope: ReturnType<typeof useChartScopeFilterPredicate>,
    scopeMask: Uint8Array | null,
) {
    const simpleFilteredIndices = useSimplerFilteredIndices();
    const { predicate, ready } = chartScope;
    return useMemo(() => {
        if (!ready) return new Uint32Array(0);
        if (!predicate || !scopeMask) return simpleFilteredIndices;
        return rowsInMask(simpleFilteredIndices, scopeMask);
    }, [predicate, ready, scopeMask, simpleFilteredIndices]);
}

/**
 * Get a {Uint32Array} of the currently filtered indices.
 * When the selection changes, this will asynchronously update.
 * All users of the same data store (on a per-chart basis) share a reference to the same array.
 * -- change properties/settings so that we can more dynamically select.
 */
export function useFilteredIndices() {
    const chartScope = useChartScopeFilterPredicate();
    const scopeMask = useChartScopeMask(chartScope);
    return useScopedFilteredIndices(chartScope, scopeMask);
}

/**
 * The implementation of useFilteredIndices in `scatter_state` presuposes that the config
 * will have a `background_filter`, which is used for filtering to image region... and then we also
 * added `category_filters` as an extra feature... but it adds up to returning zero-length arrays here
 * where we don't have those filters... and actually, now I'm thinking of a more general way of charts having
 * local filters.
 *
 * Additionally, I want to change the approach for how we use filtered indices in deck.gl so that rather than
 * only rendering those points, we render all points, but with a filter that makes them invisible and allows for transitions.
 * n.b. I don't really mean that we render all points either, we also need to consider cases where we have a large number of points
 */
export function useSimplerFilteredIndices() {
    const ds = useDataStore();
    const refreshVersion = useFilteredIndicesRefreshVersion();
    const [filteredIndices, setFilteredIndices] = useState<Uint32Array>(new Uint32Array(0));
    useEffect(() => {
        ds._filteredIndicesPromise; //referencing this so it's a dependency
        ds.getFilteredIndices().then((i) => setFilteredIndices(i));
    }, [refreshVersion, ds._filteredIndicesPromise, ds.getFilteredIndices]);
    return filteredIndices;
}

export function useFilterArray() {
    const ds = useDataStore();
    //not what we really want here - would be good to check if we end up with multiple copies of the data
    const data = useSimplerFilteredIndices();
    return useMemo(() => {
        data; //referencing this so it's a dependency
        return ds.filterArray;
    }, [ds.filterArray, data]);
}

export type FilterOwner = {
    getLocalFilter: () => FilterArrayLike;
    bgfArray?: unknown;
    filterMethod?: unknown;
};

/**
 * Returns a function that hands back the rows it was last given while their contents are
 * unchanged. The owner's own filter never changes which rows it draws (rows only it excludes
 * stay visible), so while a selection is being edited every refresh would otherwise produce an
 * equal but new array, and deck.gl regenerates every attribute when `data` changes identity.
 */
function createRowsStabilizer() {
    let last: Uint32Array | null = null;
    return (rows: Uint32Array) => {
        if (last && sameRows(last, rows)) return last;
        last = rows;
        return rows;
    };
}

function sameRows(a: Uint32Array, b: Uint32Array) {
    if (a.length !== b.length) return false;
    for (let i = 0; i < a.length; i++) {
        if (a[i] !== b[i]) return false;
    }
    return true;
}

/**
 * What a chart that owns a filter needs to work out which rows it draws, without working it out:
 * the aggregate filtered rows (in its scope), the store's filter and its own local filter. For a
 * layer that draws every row and filters on the GPU (see `writeOwnerVisibility`); charts that
 * want the rows themselves use {@link useOwnedFilteredIndices}.
 */
export function useOwnedFilterState(filterOwner?: FilterOwner | null) {
    const chartScope = useChartScopeFilterPredicate();
    const scopeMask = useChartScopeMask(chartScope);
    const aggregateFilteredRows = useScopedFilteredIndices(chartScope, scopeMask);
    const globalFilter = useFilterArray();
    const localFilter = filterOwner?.getLocalFilter() ?? null;
    const localFilterIsActive = Boolean(filterOwner?.filterMethod || filterOwner?.bgfArray);
    const { predicate, ready } = chartScope;

    const isExternallyFiltered = useCallback(
        (rowIndex: number) => ready && isRowFilteredByOtherOwner(rowIndex, globalFilter, localFilter, predicate),
        [globalFilter, localFilter, predicate, ready],
    );

    return {
        aggregateFilteredRows,
        globalFilter,
        localFilter,
        localFilterIsActive,
        predicate,
        scopeMask,
        ready,
        isExternallyFiltered,
    };
}

export function useOwnedFilteredIndices(filterOwner?: FilterOwner | null) {
    const state = useOwnedFilterState(filterOwner);
    const { aggregateFilteredRows, globalFilter, localFilter, localFilterIsActive, predicate, ready } = state;
    const [keepIfUnchanged] = useState(createRowsStabilizer);

    const ownerVisibleRows = useMemo(() => {
        if (!ready) return keepIfUnchanged(new Uint32Array(0));
        return keepIfUnchanged(
            getOwnerVisibleRows({
                aggregateRows: aggregateFilteredRows,
                globalFilter,
                localFilter,
                localFilterIsActive,
                scopePredicate: predicate,
            }),
        );
    }, [keepIfUnchanged, aggregateFilteredRows, globalFilter, localFilter, localFilterIsActive, predicate, ready]);

    return {
        aggregateFilteredRows,
        ownerVisibleRows,
        isExternallyFiltered: state.isExternallyFiltered,
    };
}

export function useCategoryFilterIndices(
    contourParameter?: DataColumn<CategoricalDataType>,
    category?: string | string[] | null,
) {
    //might seem like we should be using a CategoryDimension...
    //but at the moment that will end up being (often much) slower
    //because it always passes through all rows, which this doesn't.
    const data = useFilteredIndices();
    const categorySnapshot = isArray(category) ? [...category] : category;
    const categoryKey = isArray(categorySnapshot) ? categorySnapshot.join("\u0000") : (categorySnapshot ?? "");
    const filteredIndices = useMemo(() => {
        return getCategoryFilterIndices(data, contourParameter, categorySnapshot);
    }, [data, contourParameter, categoryKey]);
    return filteredIndices;
}

/**
 * This assumes that the current chart context has a `config.region` key that refers to a region with `viv_image` in the data store.
 */
export function useImgUrl(): string {
    const region = useRegion();
    const avivator = useDataStore().regions?.avivator;
    const url = useMemo(() => {
        // if (config.imageURL) return config.imageURL; //deprecated
        const i = region.viv_image;
        if (avivator.base_url?.startsWith("http")) {
            const url = new URL(i.url || i.file, avivator.base_url);
            return url.href;
        }
        // todo - this is a bit of a mess, and should be cleaned up / better documented.
        const url = i.url ? i.url : getProjectURL(avivator.base_url) + i.file;
        return url;
    }, [region, avivator]);
    return url;
}

/**
 * Returns a list of `dataSources` that are currently available.
 * This is *not* `observable` because we had bugs when we did that. then we'd need to be very careful about using `action` when modifying it,
 * which will require more careful consideration (as of this writing it's mostly ChartManager._init() that mutates dataSources).
 */
export function useDataSources() {
    return useChartManager().dataSources;
}

/**
 * Creates a {Dimension} of the given type owned by the calling component, destroying it on unmount.
 *
 * Created in an effect rather than during render so that each mount owns a live, registered
 * dimension. Under StrictMode the simulated unmount destroys the first one (removing it from
 * `ds.dimensions`, and for a RangeDimension terminating its worker); if the remount kept filtering
 * through that instance, `removeAllFilters` would no longer see it, leaving stale local filter
 * state that corrupts the parent filter on the next transition.
 *
 * Returns `undefined` until the effect has run, so callers should only use it inside effects/callbacks.
 */
function useOwnedDimension<T extends Dimension = Dimension>(dimensionType: string) {
    const ds = useDataStore();
    const [dim, setDim] = useState<T>();
    useEffect(() => {
        //! `getDimension` is untyped JS - the caller vouches for `dimensionType` matching `T`.
        const d = ds.getDimension(dimensionType) as T;
        setDim(d);
        return () => d.destroy();
    }, [ds, dimensionType]);
    return dim;
}

/**
 * Gets a {Dimension} object for filtering a column in the current data store context
 * and removes the filter when the component unmounts.
 *
 * `undefined` until the owning effect has created it - see {@link useOwnedDimension}.
 */
export function useDimensionFilter<K extends DataType>(column: DataColumn<K>) {
    // it might be good to have something better for isTextLike, some tests for this...
    const isTextLike = column.values !== undefined || column.datatype === "unique";
    const dimension_type = isTextLike ? "category_dimension" : "range_dimension";
    return useOwnedDimension(dimension_type);
}

export function useLazyDimensionFilter<K extends DataType>(column: DataColumn<K>) {
    const ds = useDataStore();
    const isTextLike = column.values !== undefined || column.datatype === "unique";
    const dimension_type = isTextLike ? "category_dimension" : "range_dimension";
    const dimRef = useRef<Dimension | null>(null);
    const getDimension = useCallback(() => {
        if (!dimRef.current) {
            dimRef.current = ds.getDimension(dimension_type);
        }
        return dimRef.current;
    }, [ds, dimension_type]);
    useEffect(() => {
        return () => {
            if (dimRef.current) {
                dimRef.current.destroy();
                dimRef.current = null;
            }
        };
    }, []);
    return getDimension;
}

export function useRangeDimension2D() {
    const s = useRegionScale();
    const rangeDimension = useOwnedDimension<RangeDimension>("range_dimension");
    // encapsulating a bit more of the Dimension API here so I'm less likely to forget it.
    const { param } = useConfig();
    if (!isArray(param)) throw "expecting param to be array";
    const cols = useMemo(() => [param[0], param[1]], [param]); //todo: 3d...
    const filterPoly = useCallback(
        (coords: [number, number][], region?: FilterPolyRegionOpts) => {
            if (!rangeDimension) return;
            // Apply coordinate scaling if required (e.g. image vs data coordinate systems).
            const points = s === 1 ? coords : (coords.map((c) => c.map((v) => v * s)) as [number, number][]);

            if (region) {
                // Region-scoped: pass `{ points, regionField, regionValue }` so that
                // RangeDimension.filterPoly restricts the filter to that region's rows.
                rangeDimension.filter("filterPoly", [...cols, region.regionField] as string[], {
                    points,
                    regionField: region.regionField,
                    regionValue: region.regionValue,
                });
            } else {
                //@ts-expect-error cols is string | MultiColumnQuery[], filter expects string[]
                rangeDimension.filter("filterPoly", cols, points);
            }
        },
        [rangeDimension, cols, s],
    );
    const removeFilter = useCallback(() => rangeDimension?.removeFilter(), [rangeDimension]);
    return { filterPoly, removeFilter, rangeDimension };
}

export const useCloseOnIntersection = (ref: React.RefObject<HTMLElement | null>, onClose: () => void) => {
    useEffect(() => {
        if (!ref.current) return;
        // Observer to observe the an element and close it when it intersects the parent element (most likely while scrolling)
        const observer = new IntersectionObserver(
            (entries) => {
                entries.forEach((entry) => {
                    // If less than half of the element is intersecting, call onClose
                    if (entry.intersectionRatio < 0.2) {
                        onClose();
                    }
                });
            },
            { threshold: 0.2 },
        );
        observer.observe(ref.current);
        return () => {
            if (ref.current) observer.unobserve(ref.current);
            observer.disconnect();
        };
    }, [ref.current, onClose]);
};

export type PasteHandlerType<T, V = T> = {
    options: T[];
    getLabel: (option: T) => string;
    getValue: (option: T) => V;
    multiple: boolean;
    currentValue: V | V[] | null;
    setValue: (v: V | V[] | null) => void;
};

/**
 * Hook that provides onPaste handler for Autocomplete components.
 * Handles parsing delimited strings and matching them against available options.
 */
export const usePasteHandler = <T, V = T>({
    options,
    multiple,
    currentValue,
    setValue,
    getLabel,
    getValue,
}: PasteHandlerType<T, V>) => {
    return useCallback(
        (e: React.ClipboardEvent<HTMLInputElement>) => {
            const text = e.clipboardData.getData("text");
            // Parse the string to extract the pasted items
            const items = parseDelimitedString(text);
            if (items.length === 0) return;

            if (!multiple) {
                const itemLower = items[0]?.toLowerCase();

                // Find the option which matches the pasted text
                const matched = options.find((option) => {
                    const optionLower = getLabel(option).toLowerCase();
                    return itemLower === optionLower;
                });

                if (matched) {
                    // Preventing default paste behaviour
                    e.preventDefault();
                    // Set the value with extracted value from matched option
                    setValue(getValue(matched));
                }
            } else {
                const itemLower = items.map((item) => item.toLowerCase());
                // Filters the options to get the options which match the pasted text
                const matched = options.filter((option) =>
                    itemLower.some((item) => {
                        const optionLower = getLabel(option).toLowerCase();
                        return item === optionLower;
                    }),
                );

                if (matched.length > 0) {
                    // Preventing default paste behaviour
                    e.preventDefault();
                    const matchedValues = matched.map(getValue);
                    const currentValues = Array.isArray(currentValue) ? currentValue : [];
                    // Create a set for unique values
                    const uniqueMatched = Array.from(new Set([...matchedValues, ...currentValues]));
                    // Update the value with the unique values
                    setValue(uniqueMatched);
                }
                // Nothing matched, proceed as normal
            }
        },
        [multiple, getLabel, options, setValue, getValue, currentValue],
    );
};

/**
 * Hook that provides the resize logic for a drawer
 */
export const useResizeDrawer = (
    dialogRef: React.RefObject<HTMLDivElement | null>,
    defaultDrawerWidth: number,
    minDrawerWidth: number,
    maxDrawerWidth: number,
) => {
    const [drawerWidth, setDrawerWidth] = useState(defaultDrawerWidth);
    const [resizing, setResizing] = useState(false);
    const initialMouseX = useRef(0);
    const initialDrawerWidth = useRef(defaultDrawerWidth);

    // Calculate the new width of the drawer when resizing
    const handleMouseMove = useCallback(
        (e: MouseEvent) => {
            const offset = e.clientX - initialMouseX.current;
            const newWidth = Math.max(minDrawerWidth, Math.min(initialDrawerWidth.current + offset, maxDrawerWidth));
            setDrawerWidth(newWidth);
        },
        [maxDrawerWidth, minDrawerWidth],
    );

    // Setting resize to false after releasing the mouse
    const handleMouseUp = useCallback(() => {
        setResizing(false);
    }, []);

    // Store the initial width and clientX and setResizing to true
    const onMouseDown = useCallback(
        (e: React.MouseEvent<HTMLDivElement, MouseEvent>) => {
            setResizing(true);
            initialMouseX.current = e.clientX;
            initialDrawerWidth.current = drawerWidth;
        },
        [drawerWidth],
    );

    useEffect(() => {
        // Use the owner document if it exists (valid when the dialog is popped out)
        const doc = dialogRef.current?.ownerDocument ?? document;

        if (!resizing) return;

        doc.addEventListener("mousemove", handleMouseMove);
        doc.addEventListener("mouseup", handleMouseUp);
        return () => {
            doc.removeEventListener("mousemove", handleMouseMove);
            doc.removeEventListener("mouseup", handleMouseUp);
        };
    }, [resizing, dialogRef.current, handleMouseMove, handleMouseUp]);

    return {
        drawerWidth,
        onMouseDown,
    };
};
