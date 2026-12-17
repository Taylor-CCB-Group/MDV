import { action, makeObservable, observable } from "mobx";
import { buildChart } from "@/charts/buildChart";
import { type AnyChart, type ChartHost, chartManagerHost } from "@/charts/chartHost";
import { copyChartConfig } from "@/charts/viewChartConfigs";
import { forkChartCopyLayers } from "@/computed/forkNodes";
import type { ComputedGraphRuntime } from "@/computed/graphRuntime";
import { getRandomString } from "@/utilities/Utilities";

/** A chart the registry built, and the datasource it shows. */
export type RegisteredChart = { readonly chart: AnyChart; readonly dataSource: string };

/** A chart that could not be built: its config as it was given, so it can be tried again or saved. */
export type FailedChart = { readonly dataSource: string; readonly config: unknown; readonly error: unknown };

/** What the registry still asks the old runtime for, until the concerns move (runtime-plan.md). */
type Base = Pick<ChartHost, "dataSources" | "columns">;

/**
 * The workspace runtime's charts: built from their configs into elements the workspace gives them,
 * without `ChartManager` knowing of them. Its `host` is what those charts are given: their other
 * charts and links are the registry's, while datasources and column loading still come from the old
 * runtime (`base`).
 *
 * `charts` and `failed` are observable, so the workspace can follow charts being added and removed.
 */
export class ChartRegistry {
    readonly charts = observable.map<string, RegisteredChart>([], { deep: false });
    readonly failed = observable.map<string, FailedChart>([], { deep: false });
    /** The links between these charts, as saved with the view. None until views open here. */
    readonly links: unknown[] = [];
    readonly host: ChartHost;

    constructor(
        base: Base = chartManagerHost,
        private readonly computed?: { runtime: ComputedGraphRuntime },
    ) {
        const charts = this.charts;
        const links = this.links;
        this.host = {
            charts: {
                get: (id) => charts.get(id)?.chart,
                all: () => [...charts.values()].map(({ chart }) => chart),
            },
            links,
            dataSources: base.dataSources,
            columns: base.columns,
        };
        makeObservable<ChartRegistry, "register" | "fail">(this, {
            register: action,
            fail: action,
            remove: action,
        });
    }

    get(chartId: string): RegisteredChart | undefined {
        return this.charts.get(chartId);
    }

    /**
     * Build a chart into `element`, its own element. Resolves with the chart, or undefined if it
     * could not be built: it is then in `failed`, with the config it was given. A config without an
     * id is given one.
     */
    async add(
        dataSource: string,
        config: { id?: string; type: string; [key: string]: unknown },
        element: HTMLDivElement,
    ) {
        config.id ??= getRandomString();
        const id = config.id;
        // building the chart changes its config, so keep it as it was in case the chart fails to build
        const original = copyChartConfig(config);
        try {
            const chart = await buildChart({ host: this.host, dataSource, config, element });
            this.register(id, { chart, dataSource });
            return chart;
        } catch (error) {
            console.error(`Could not build chart '${id}'`, { dataSource, type: config.type, error });
            this.fail(id, { dataSource, config: original, error });
            return undefined;
        }
    }

    /**
     * Copy a chart into `element`. The copy's config is the chart's as it is now, with a new id and
     * title, and computed layers of its own, so editing them leaves the original's alone.
     */
    async copy(chartId: string, element: HTMLDivElement) {
        const source = this.charts.get(chartId);
        if (!source) return undefined;
        const config = JSON.parse(JSON.stringify(source.chart.getConfig()));
        config.id = getRandomString();
        config.title = `${config.title || config.type} copy`;
        const names = this.host.dataSources.all().map(({ name }) => [name, true] as const);
        const forked = forkChartCopyLayers({ computed: this.computed, dsIndex: Object.fromEntries(names) }, config);
        return this.add(source.dataSource, forked, element);
    }

    /** Remove a chart, and its element; or forget one that failed. */
    remove(chartId: string) {
        this.failed.delete(chartId);
        const entry = this.charts.get(chartId);
        if (!entry) return;
        entry.chart.remove();
        entry.chart.getDiv().remove();
        this.charts.delete(chartId);
    }

    private register(id: string, entry: RegisteredChart) {
        this.failed.delete(id);
        this.charts.set(id, entry);
    }

    private fail(id: string, failed: FailedChart) {
        this.failed.set(id, failed);
    }
}
