import type DataStore from "@/datastore/DataStore";
import BaseChart from "./BaseChart";
import { columnsRequiredForChart, missingColumnData } from "./chartColumns";
import { deserialiseParam, getConcreteFieldNames, type SerialisedParams, withLoadedColumns } from "./chartConfigUtils";
import { type AnyChart, type ChartHost, constructWithHost } from "./chartHost";
import type { DataSource } from "./charts";
import { ensureLazyChartTypeRegistered } from "./lazyChartRegistrations";
import { allSettledWithin, STORED_FILTERS_TIMEOUT_MS } from "./viewFilterReadiness";

/** A chart's size while its element has none, as in an element not yet in the page. */
const DEFAULT_SIZE = [300, 300] as const;

export type BuildChartOptions = {
    /** What the chart asks for datasources, columns and other charts, from its constructor on. */
    host: ChartHost;
    dataSource: string;
    /** The chart's config: changed as the chart is built, as `ChartManager.addChart` changes it. */
    config: any;
    /** The element the chart is built in: its own, which the chart fills and removing it removes. */
    element: HTMLDivElement;
};

/**
 * Build a chart from its config into `element`, without a pane or `ChartManager`: load the columns
 * its config refers to, construct it with `host` as its host, and wait for its deferred setup and the
 * filters saved with it. Rejects if the type is unknown, the datasource missing, or construction fails.
 *
 * What `ChartManager._addChart` does, less the pane: no placeholder, no drag and resize, and no
 * title bar icons for popping out and removing, which the card provides.
 */
export async function buildChart({ host, dataSource, config, element }: BuildChartOptions): Promise<AnyChart> {
    if (!BaseChart.types[config.type]) await ensureLazyChartTypeRegistered(config.type);
    const type = BaseChart.types[config.type];
    // e.g. a chart type added by a newer MDV than this one
    if (!type) throw new Error(`Unknown chart type '${config.type}'`);
    const ds = host.dataSources.get(dataSource);
    if (!ds) throw new Error(`No datasource '${dataSource}'`);
    const store = ds.dataStore;
    // a workspace view's layout holds each chart's place, so its config may have no size: the chart
    // starts at its element's, which whatever shows it then sizes as it lays it out
    config.size ??= [element.clientWidth || DEFAULT_SIZE[0], element.clientHeight || DEFAULT_SIZE[1]];
    if (typeof config.param === "string") config.param = [config.param];
    config.param ??= [];

    const { chart, originalParam } = await withLoadedColumns(
        store,
        () => columnsRequiredForChart(config),
        (fields) => missingColumnData(store, fields),
        (specs) => host.columns.ensure(dataSource, specs),
        () => {
            const serialised: SerialisedParams = config.param;
            const originalParam = serialised.map((p) => deserialiseParam(store, p, host.dataSources));
            config.param = originalParam.flatMap(getConcreteFieldNames);
            // a chart listens to its store under its id, so a second chart with that id would take the
            // first one's place and removing either would remove the other's. Checked here, with nothing
            // async before the chart is made, so no other build can take the id in between.
            if (store.hasListener(config.id)) {
                throw new Error(`A chart '${config.id}' already listens to '${dataSource}'`);
            }
            const chart: AnyChart = constructWithHost(
                host,
                () => new type.class(store, element, config),
                (partial) => releasePartialChart(partial, store, config.id),
            );
            return { chart, originalParam };
        },
        undefined,
        host.dataSources,
    );
    try {
        // a param that is a live query is resolved once the chart has set itself up
        if (originalParam.some((p) => typeof p !== "string")) {
            chart.deferredInit(() => chart.setParams(originalParam));
        }
        giveAccessToLinkedDataSources(chart, ds, host);
        giveColumnLinks(chart, ds, host);
        await chart.deferredInitsReady();
        await whenStoredFiltersApplied(chart);
        return chart;
    } catch (error) {
        chart.remove();
        throw error;
    }
}

/**
 * Release what a chart whose constructor threw had set up: what `BaseChart` did (its listeners on the
 * store and the document) if it got that far; the subclass's own fields may never have been set, so
 * its `remove` is not called. The store's listener goes regardless, as no other chart has its id.
 */
function releasePartialChart(partial: object | undefined, store: DataStore, id: string) {
    if (partial instanceof BaseChart) {
        try {
            BaseChart.prototype.remove.call(partial);
        } catch (error) {
            console.warn(`Could not release chart '${id}', which failed to build`, error);
        }
    }
    store.removeListener(id);
}

/**
 * A chart that reads rows of another datasource (the genome browser, by `setupLinks`) is given that
 * datasource, and a way to load its columns. The old index links, still in some projects.
 */
function giveAccessToLinkedDataSources(chart: AnyChart, ds: DataSource, host: ChartHost) {
    if (!("setupLinks" in chart) || typeof chart.setupLinks !== "function") return;
    const setupLinks = chart.setupLinks.bind(chart);
    const links: { dataSource: string; index: string }[] = [...ds.dataStore.accessOtherDataStore];
    const indexLink = "index_link_to" in ds ? ds.index_link_to : undefined;
    if (isIndexLink(indexLink)) links.unshift(indexLink);
    for (const { dataSource, index } of links) {
        const other = host.dataSources.get(dataSource);
        if (!other) continue;
        const getData = async (columns: unknown[], callback: () => void) => {
            await host.columns.ensure(dataSource, [...columns, index]);
            callback();
        };
        setupLinks(other.dataStore, index, getData);
    }
}

/** The genome browser colours its wig tracks by a column of the datasource `column_link_to` names. */
function giveColumnLinks(chart: AnyChart, ds: DataSource, host: ChartHost) {
    const columnLink = "column_link_to" in ds ? ds.column_link_to : undefined;
    if (isColumnLink(columnLink) && "createColumnLinks" in chart && typeof chart.createColumnLinks === "function") {
        const other = host.dataSources.get(columnLink.dataSource);
        if (!other) return;
        const getData = async (columns: unknown[], callback: () => void) => {
            await host.columns.ensure(columnLink.dataSource, columns);
            callback();
        };
        chart.createColumnLinks(other.dataStore, columnLink.columns, getData);
    }
}

function isColumnLink(link: unknown): link is { dataSource: string; columns: unknown[] } {
    return (
        typeof link === "object" &&
        link !== null &&
        "dataSource" in link &&
        typeof link.dataSource === "string" &&
        "columns" in link &&
        Array.isArray(link.columns)
    );
}

function isIndexLink(link: unknown): link is { dataSource: string; index: string } {
    return (
        typeof link === "object" &&
        link !== null &&
        "dataSource" in link &&
        typeof link.dataSource === "string" &&
        "index" in link &&
        typeof link.index === "string"
    );
}

/** As `ChartManager._whenStoredFiltersApplied`: a worker that never answers must not stop the chart. */
async function whenStoredFiltersApplied(chart: AnyChart) {
    await chart.storedFilters.whenApplied();
    const pending = chart.dataStore.dimensions.flatMap((d: { pendingFilter?: Promise<unknown> }) =>
        d.pendingFilter ? [d.pendingFilter] : [],
    );
    if (!(await allSettledWithin(pending, STORED_FILTERS_TIMEOUT_MS))) {
        console.warn(`Filters on '${chart.dataStore.name}' did not land in time for chart '${chart.config.id}'`);
    }
}
