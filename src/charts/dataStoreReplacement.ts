import type DataStore from "@/datastore/DataStore";

/** A datasource as ChartManager registers it: a name with the store behind it now. */
export type ReplaceableDataSource = { readonly name: string; dataStore: DataStore };

type HostedChart = {
    readonly chart: {
        getConfig(): Record<string, unknown>;
        getDiv(): HTMLElement;
        remove(): void;
    };
    readonly dataSource: ReplaceableDataSource;
    readonly win?: Window | null;
};

/** The parts of ChartManager that replacing a store uses: see `ChartManager.replaceDataStore`. */
export type DataStoreReplacementHost = {
    readonly dsIndex: Record<string, ReplaceableDataSource | undefined>;
    readonly charts: Record<string, HostedChart>;
    readonly viewData?: {
        dataSources?: Record<string, { layout?: string } | undefined>;
        links?: { source_chart?: string }[];
    };
    /** Hook a store into the app: listeners, gates. Called for the new store before charts are built on it. */
    _attachDataStore(ds: ReplaceableDataSource): void;
    addChart(dataSource: string, config: Record<string, unknown>): Promise<unknown>;
    _setUpLink(link: { source_chart?: string }): void;
};

/**
 * Swap the store behind datasource `name` for `next`, which may have a different number of rows,
 * and rebuild the charts bound to it against the new one.
 *
 * Charts hold their store, its dimensions and its row indices, none of which survive a change in
 * size, so each chart on the datasource is read back as config (as saving the view would read
 * it), removed, and added again by name. The datasource's record, pane and layout stay, so the
 * charts come back where they were. Links whose source is a rebuilt chart are set up again; links
 * targeting one find it by id. Nothing is reported as a chart removed or added, so the view does
 * not count the rebuild as an edit.
 *
 * Filters and selections on the old store are not carried over: its rows are not the new rows.
 */
export async function replaceDataStore(host: DataStoreReplacementHost, name: string, next: DataStore): Promise<void> {
    const ds = host.dsIndex[name];
    if (!ds) throw new Error(`No datasource "${name}" to replace`);
    if (ds.dataStore === next) return;
    const gridstack = host.viewData?.dataSources?.[name]?.layout === "gridstack";

    const rebuilt: { id: string; config: Record<string, unknown> }[] = [];
    for (const [id, entry] of Object.entries(host.charts)) {
        if (entry.dataSource !== ds) continue;
        const config = entry.chart.getConfig();
        if (!gridstack) {
            const div = entry.chart.getDiv();
            config.position = [div.offsetLeft, div.offsetTop];
        }
        rebuilt.push({ id, config });
    }
    for (const { id } of rebuilt) {
        const { chart, win } = host.charts[id];
        try {
            win?.close();
            chart.remove();
            chart.getDiv().remove();
        } catch (error) {
            console.error(`Error removing chart "${id}" to rebuild it`, error);
        }
        delete host.charts[id];
    }

    ds.dataStore = next;
    host._attachDataStore(ds);

    const results = await Promise.allSettled(rebuilt.map(({ config }) => host.addChart(name, config)));
    for (const [i, r] of results.entries()) {
        if (r.status === "rejected") console.error(`Chart "${rebuilt[i].id}" could not be rebuilt`, r.reason);
    }
    const ids = new Set(rebuilt.map((r) => r.id));
    for (const link of host.viewData?.links ?? []) {
        if (link.source_chart && ids.has(link.source_chart) && host.charts[link.source_chart]) host._setUpLink(link);
    }
}
