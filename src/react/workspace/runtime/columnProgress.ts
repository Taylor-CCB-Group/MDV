/**
 * PROTOTYPE — counts the columns the workspace runtime's charts are loading, so the workspace can
 * show their progress as the old runtime does ("Loading columns 30/77"). The old runtime shows its
 * own count in an alert of its own, which the workspace covers.
 */
import type { ChartHost } from "@/charts/chartHost";

type Columns = ChartHost["columns"];

/** Columns asked for since the last time none were loading: how many have data, and how many came without. */
export type ColumnProgressState = {
    readonly loaded: number;
    readonly total: number;
    readonly failed: number;
    /** none are loading now: the next column asked for starts a new count */
    readonly done: boolean;
};

/**
 * Wraps the column loading charts are given. A field counts from when a chart asks for it, if its
 * store has no data for it yet, until the store has; or, if its request finishes without it, as
 * failed. Columns arrive in batches that nothing announces, so while any are loading their stores
 * are looked at every `interval` ms. Links (rows as columns) are loaded but not counted: which
 * fields they are is not known until they are resolved.
 */
export class ColumnProgress {
    readonly columns: Columns;
    /**
     * fields loading, by datasource, with how many requests for each are unfinished: two charts can
     * ask for a field at once, and it has only failed once neither brought it
     */
    private readonly waiting = new Map<string, Map<string, number>>();
    private loaded = 0;
    private total = 0;
    private failed = 0;
    private timer: ReturnType<typeof setInterval> | undefined;

    /**
     * @param withData the fields a datasource's store has data for
     * @param report told each time the count changes
     */
    constructor(
        base: Columns,
        private readonly withData: (dataSource: string) => readonly string[] | undefined,
        private readonly report: (state: ColumnProgressState) => void,
        private readonly interval = 250,
    ) {
        this.columns = {
            load: (dataSource, fields, onLoaded) => {
                const requested = this.begin(dataSource, fields);
                base.load(dataSource, fields, () => {
                    this.end(dataSource, requested);
                    onLoaded();
                });
            },
            ensure: (dataSource, params) => {
                const fields = params.filter((param): param is string => typeof param === "string");
                const requested = this.begin(dataSource, fields);
                return base.ensure(dataSource, params).finally(() => this.end(dataSource, requested));
            },
        };
    }

    /** Stops looking at the stores. */
    dispose() {
        this.stop();
    }

    /**
     * Counts the fields asked for that have no data and are not counted already, and notes the
     * request as unfinished for each field without data; returns those.
     */
    private begin(dataSource: string, fields: readonly string[]): string[] {
        const has = new Set(this.withData(dataSource) ?? []);
        const loading = this.waiting.get(dataSource) ?? new Map<string, number>();
        const requested: string[] = [];
        let added = 0;
        for (const field of new Set(fields)) {
            if (has.has(field)) continue;
            const requests = loading.get(field);
            if (requests === undefined) added++;
            loading.set(field, (requests ?? 0) + 1);
            requested.push(field);
        }
        if (!requested.length) return requested;
        this.waiting.set(dataSource, loading);
        if (!added) return requested;
        this.total += added;
        this.timer ??= setInterval(() => {
            if (this.sweep()) this.send();
        }, this.interval);
        this.send();
        return requested;
    }

    /** A request finished: those of its fields still without data, which no other request is loading, failed. */
    private end(dataSource: string, requested: readonly string[]) {
        if (!requested.length) return;
        let changed = this.sweep();
        const loading = this.waiting.get(dataSource);
        for (const field of requested) {
            const requests = loading?.get(field);
            if (requests === undefined) continue;
            if (requests > 1) {
                loading?.set(field, requests - 1);
                continue;
            }
            loading?.delete(field);
            this.failed++;
            changed = true;
        }
        if (loading && !loading.size) this.waiting.delete(dataSource);
        // its fields were all counted already, as another request's sweep found them
        if (changed) this.send();
    }

    /** Counts the fields whose data has arrived. Returns whether any had. */
    private sweep(): boolean {
        let arrived = false;
        for (const [dataSource, loading] of this.waiting) {
            const has = new Set(this.withData(dataSource) ?? []);
            for (const field of loading.keys()) {
                if (!has.has(field)) continue;
                loading.delete(field);
                this.loaded++;
                arrived = true;
            }
            if (!loading.size) this.waiting.delete(dataSource);
        }
        return arrived;
    }

    private send() {
        const done = this.waiting.size === 0;
        this.report({ loaded: this.loaded, total: this.total, failed: this.failed, done });
        if (!done) return;
        this.stop();
        this.loaded = 0;
        this.total = 0;
        this.failed = 0;
    }

    private stop() {
        if (this.timer !== undefined) clearInterval(this.timer);
        this.timer = undefined;
    }
}
