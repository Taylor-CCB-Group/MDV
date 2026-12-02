/** Where a chart was in its pane, noted by a host that shows it somewhere else (the workspace preview). */
export type PaneGeometry = { readonly position: [number, number]; readonly size?: [number, number] };

/** The parts of a chart that saving a view needs. */
export type SavableChart = {
    readonly chart: {
        getConfig(): Record<string, unknown>;
        getDiv(): { offsetLeft: number; offsetTop: number };
        readonly paneGeometry?: PaneGeometry;
    };
    readonly dataSource: { readonly name: string };
};

/**
 * Appends each chart's config to its datasource's list in `initialCharts`, followed by the configs of the charts that
 * failed to build. Returns the errors from charts whose config could not be read; those charts are left out.
 */
export function appendChartConfigs(
    initialCharts: Record<string, unknown[]>,
    charts: Record<string, SavableChart>,
    failedCharts: FailedCharts,
    usesGridstack: (dataSource: string) => boolean,
): unknown[] {
    const chartErrors: unknown[] = [];
    for (const chid in charts) {
        const { chart, dataSource } = charts[chid];
        try {
            // as of now, some charts throw errors when calling getConfig()
            // in particular, if they haven't finished loading properly
            const config = chart.getConfig();
            // a chart shown outside its pane saves the pane's geometry, not that of where it is shown
            const pane = chart.paneGeometry;
            if (pane?.size) config.size = [...pane.size];
            // with gridstack the position is kept in the config already
            if (!usesGridstack(dataSource.name)) {
                const div = chart.getDiv();
                config.position = pane ? [...pane.position] : [div.offsetLeft, div.offsetTop];
            }
            initialCharts[dataSource.name].push(config);
        } catch (error) {
            console.error(`chart ${chid} failed to getConfig - ${error instanceof Error ? error.message : error}`);
            chartErrors.push(error);
        }
    }
    failedCharts.appendTo(initialCharts);
    return chartErrors;
}

/**
 * Charts in the current view that failed to build, kept so that saving the view does not delete them.
 *
 * A chart can fail for a reason that is temporary or comes from the environment - a column that did not load, or a
 * datasource it links to that this runtime left out - and its config is still the user's. Each entry holds the
 * config as it was before ChartManager.addChart() started on it (which mutates the config it is given), and is
 * written back to its datasource's `initialCharts` until the user removes the chart.
 */
export type FailedChart = {
    readonly dataSource: string;
    readonly config: unknown;
    /** the error placeholder shown in the chart's place */
    readonly element?: { remove(): void };
};

export class FailedCharts {
    private readonly entries = new Set<FailedChart>();

    add(dataSource: string, config: unknown, element?: FailedChart["element"]): FailedChart {
        const entry = { dataSource, config, element };
        this.entries.add(entry);
        return entry;
    }

    remove(entry: FailedChart) {
        this.entries.delete(entry);
    }

    /** Forgets the failed chart with this id, returning it. */
    take(id: string): FailedChart | undefined {
        for (const entry of this.entries) {
            if (chartId(entry.config) === id) {
                this.entries.delete(entry);
                return entry;
            }
        }
        return undefined;
    }

    /** Forgets every failed chart, or only those on the given datasources. */
    clear(dataSources?: readonly string[]) {
        if (!dataSources) {
            this.entries.clear();
            return;
        }
        for (const entry of this.entries) {
            if (dataSources.includes(entry.dataSource)) this.entries.delete(entry);
        }
    }

    /** Appends a copy of each failed chart's config to its datasource's list. */
    appendTo(initialCharts: Record<string, unknown[]>) {
        for (const { dataSource, config } of this.entries) {
            initialCharts[dataSource] ??= [];
            initialCharts[dataSource].push(copyChartConfig(config));
        }
    }
}

/** A deep copy of a chart config, or the config itself if it cannot be copied. */
export function copyChartConfig(config: unknown): unknown {
    try {
        return structuredClone(config);
    } catch {
        return config;
    }
}

function chartId(config: unknown): unknown {
    return typeof config === "object" && config !== null && "id" in config ? config.id : undefined;
}
