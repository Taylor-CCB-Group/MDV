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

/** A chart being built: its datasource, whether it was removed meanwhile, and when its build has finished. */
type Build = { readonly dataSource: string; cancelled: boolean; readonly settled: Promise<void> };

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
    /**
     * The build of each id still being built. `remove` cancels it, and it then disposes of its chart;
     * it keeps the id until it has, and a new build of the id waits for it.
     */
    private readonly building = new Map<string, Build>();

    /**
     * @param computed the project's computed graph, which a copy's computed layers are forked in
     */
    constructor(
        private readonly computed: { runtime: ComputedGraphRuntime },
        base: Base = chartManagerHost,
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
            clear: action,
        });
    }

    get(chartId: string): RegisteredChart | undefined {
        return this.charts.get(chartId);
    }

    /**
     * Build a chart into `element`, its own element. Resolves with the chart, or undefined if it
     * could not be built: it is then in `failed`, with the config it was given. A config without an
     * id is given one. Rejects if the id is already the registry's, built or being built; resolves
     * with undefined if the chart is removed while it is being built. An id whose build was removed
     * is built once that build has disposed of its chart.
     */
    async add(
        dataSource: string,
        config: { id?: string; type: string; [key: string]: unknown },
        element: HTMLDivElement,
    ) {
        if (!config.id) config.id = getRandomString();
        const id = config.id;
        const previous = this.building.get(id);
        if (this.charts.has(id) || (previous && !previous.cancelled)) {
            throw new Error(`Chart '${id}' is already in the view`);
        }
        let settle = () => {};
        const build: Build = {
            dataSource,
            cancelled: false,
            settled: new Promise<void>((resolve) => (settle = resolve)),
        };
        this.building.set(id, build);
        // building the chart changes its config, so keep it as it was in case the chart fails to build
        const original = copyChartConfig(config);
        try {
            if (previous) await previous.settled;
            if (build.cancelled) {
                element.remove();
                return undefined;
            }
            const chart = await buildChart({ host: this.host, dataSource, config, element });
            if (build.cancelled) {
                // removed while it was being built
                chart.remove();
                element.remove();
                return undefined;
            }
            this.register(id, { chart, dataSource });
            return chart;
        } catch (error) {
            if (build.cancelled) {
                element.remove();
                return undefined;
            }
            console.error(`Could not build chart '${id}'`, { dataSource, type: config.type, error });
            this.fail(id, { dataSource, config: original, error });
            return undefined;
        } finally {
            if (this.building.get(id) === build) this.building.delete(id);
            settle();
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

    /** Remove a chart, and its element; or forget one that failed; or stop one being built. */
    remove(chartId: string) {
        const build = this.building.get(chartId);
        if (build) build.cancelled = true;
        this.failed.delete(chartId);
        const entry = this.charts.get(chartId);
        if (!entry) return;
        try {
            entry.chart.remove();
        } catch (error) {
            // as `ChartManager.removeAllCharts` does: a chart that fails to clean up after itself (a
            // WebGL chart whose context the browser took back, say) is still removed, and the view
            // can still be changed
            console.error(`Chart '${chartId}' failed to remove itself`, error);
        }
        entry.chart.getDiv().remove();
        this.charts.delete(chartId);
    }

    /**
     * Removes every chart and forgets every failed one, and stops every build, including those
     * started to add, copy, retry or rebuild a chart, which only the registry knows of.
     */
    clear() {
        for (const build of this.building.values()) build.cancelled = true;
        for (const id of [...this.charts.keys(), ...this.failed.keys()]) this.remove(id);
    }

    /** Resolves once the charts being built on `dataSource` now have been built, failed or stopped. */
    async settled(dataSource: string): Promise<void> {
        const builds = [...this.building.values()].filter((build) => build.dataSource === dataSource);
        await Promise.all(builds.map(({ settled }) => settled));
    }

    private register(id: string, entry: RegisteredChart) {
        this.failed.delete(id);
        this.charts.set(id, entry);
    }

    private fail(id: string, failed: FailedChart) {
        this.failed.set(id, failed);
    }
}
