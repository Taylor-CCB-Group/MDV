import type BaseChart from "./BaseChart";
import type { DataSource } from "./charts";

/** Any chart: chart classes are invariant in their config, so a specific chart isn't a `BaseChart<BaseConfig>`. */
export type AnyChart = BaseChart<any>;

/**
 * What a chart needs from whatever shows it: the old pane runtime (`ChartManager`), the workspace
 * runtime, or later a host that embeds one chart outside MDV.
 *
 * Charts ask their host (`chart.host`, or `useChartHost()` in React) instead of reaching for
 * `window.mdv.chartManager`. Members are added as chart code moves over, one need at a time; see
 * "What a chart needs from its host" in `docs/design/workspace/chartmanager-audit.md`.
 */
export interface ChartHost {
    /** The charts this host shows. */
    readonly charts: {
        get(id: string): AnyChart | undefined;
        all(): AnyChart[];
    };
    /** The links between this host's charts, as saved with the view. */
    readonly links: readonly unknown[];
    /** The project's datasources, by name. */
    readonly dataSources: {
        get(name: string): DataSource | undefined;
        /** The same list each time while it is unchanged, so it can be an effect dependency. */
        all(): readonly DataSource[];
    };
    /** Loading column data into a datasource's store. */
    readonly columns: {
        /**
         * Load these fields, then call `onLoaded`: at once, before returning, if they are all
         * loaded already. Fields are plain column fields, not links.
         */
        load(dataSource: string, fields: string[], onLoaded: () => void): void;
        /**
         * Load these params, which may include links (rows as columns), and resolve once their
         * columns have data. Rejects with `MissingColumnDataError` if any are still missing.
         */
        ensure(dataSource: string, params: unknown[]): Promise<unknown>;
    };
}

function chartManager() {
    const cm = window.mdv?.chartManager;
    if (!cm) throw new Error("ChartManager is not available yet.");
    return cm;
}

/**
 * The host every chart has unless given another: the old runtime's `ChartManager`, read when asked
 * rather than when the chart is built, as the code it replaces did.
 */
export const chartManagerHost: ChartHost = {
    charts: {
        get: (id) => chartManager().getChart(id) ?? undefined,
        all: () => Object.values(chartManager().charts).map(({ chart }) => chart),
    },
    get links() {
        return window.mdv?.chartManager?.viewData?.links ?? [];
    },
    dataSources: {
        get: (name) => chartManager().dataSources.find((ds) => ds.name === name),
        all: () => chartManager().dataSources,
    },
    columns: {
        load: (dataSource, fields, onLoaded) => chartManager().loadColumnSet(fields, dataSource, onLoaded),
        ensure: (dataSource, params) => chartManager()._getColumnsAsync(dataSource, params),
    },
};

/** The chart `constructWithHost` is constructing: its host, and the chart once `BaseChart` has made it. */
let constructing: { host: ChartHost; chart?: object } | undefined;

/** The host a chart starts with: read by `BaseChart` as it is constructed, before any chart code runs. */
export function hostForNewChart(chart?: object): ChartHost {
    // the first chart made is the one being constructed: any it makes in its constructor are its own
    if (constructing && chart) constructing.chart ??= chart;
    return constructing?.host ?? chartManagerHost;
}

/**
 * Construct a chart with `host` as its host from the start, so code in its constructor that asks
 * for datasources, columns or other charts asks `host`. `make` must construct the chart
 * synchronously. If it throws, `onFailure` is given the chart as far as it was made, if `BaseChart`
 * made it, so what its constructor set up can be released.
 */
export function constructWithHost<T>(host: ChartHost, make: () => T, onFailure?: (partial?: object) => void): T {
    const outer = constructing;
    const frame: { host: ChartHost; chart?: object } = { host };
    constructing = frame;
    try {
        return make();
    } catch (error) {
        constructing = outer;
        onFailure?.(frame.chart);
        throw error;
    } finally {
        constructing = outer;
    }
}
