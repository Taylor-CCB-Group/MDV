import { observable, runInAction } from "mobx";
import type DataStore from "@/datastore/DataStore";
import type { RebuildOutcome } from "./dataStoreReplacement";

/**
 * Where a datasource's rows come from. Only these two exist today; tables read from a SpatialData
 * store join as a third (`docs/design/workspace/datasource-model.md`, change 1).
 */
export type DataSourceOrigin =
    /** one of the project's own tables */
    | { readonly kind: "stored" }
    /** made by a computed-graph node; its store is replaced when a recompute changes the row count */
    | { readonly kind: "derived" };

/** One of the project's datasources. */
export interface DataSourceEntry {
    readonly name: string;
    readonly origin: DataSourceOrigin;
    /** The store behind it now. Observable: read it in a reaction to follow a replacement. */
    readonly dataStore: DataStore;
    /**
     * While charts are rebuilt on a replaced store, the promise of the outcome. It is set before the
     * store changes, so a reaction to `dataStore` can await it. See `replaceDataStore`.
     */
    readonly rebuilding: Promise<RebuildOutcome> | undefined;
    /**
     * Why a derived datasource is incomplete: some of the nodes writing it failed, so the store
     * holds their columns empty. Set by a failed `compute`, or by whatever holds it now; cleared by
     * a `compute` that succeeds. Undefined for a stored datasource.
     */
    readonly error: string | undefined;
}

/**
 * A derived datasource the computed graph defines that nothing has computed yet. Derived
 * datasources are computed on demand (a view, a layer or `compute` needs one), so until then it
 * has a name and columns but no store and no rows.
 */
export interface UncomputedDataSource {
    readonly name: string;
    readonly columnCount: number;
    /**
     * Computed one sample at a time, for the samples views show (`SamplePulls`), never all at
     * once unasked: `compute` refuses it, since it would register no rows.
     */
    readonly perSample: boolean;
}

/**
 * The project's datasources, which the workspace watches instead of asking `ChartManager`.
 * `dataSources` and `uncomputed` are observable: a datasource registered, removed or defined later
 * arrives through a reaction. Together they are every datasource the project has.
 * Writes stay where they are for now (`DerivedDataSourceHost`, the upload path).
 */
export interface ProjectData {
    /** The datasources with a store: the project's own, and the derived ones computed so far. */
    readonly dataSources: readonly DataSourceEntry[];
    /** The derived datasources the computed graph defines that are not computed yet. */
    readonly uncomputed: readonly UncomputedDataSource[];
    get(name: string): DataSourceEntry | undefined;
    /**
     * Compute a derived datasource, so it is registered with its rows and moves from `uncomputed`
     * to `dataSources`. The store stays registered afterwards. Rejects if any node writing it fails,
     * even when the others made a table: that table stays registered, with the failure as its
     * entry's `error`, and calling `compute` again retries. Rejects for a table computed per sample.
     */
    compute(name: string): Promise<void>;
}

/** A datasource record as `ChartManager` keeps it: only the parts `ProjectData` reads. */
type DataSourceRecord = {
    readonly name: string;
    readonly dataStore: DataStore;
    readonly derived?: boolean;
    readonly rebuilding?: Promise<RebuildOutcome>;
};

/** `ChartManager`'s computed graph (`ProjectComputed`): only the parts `ProjectData` reads. */
type ComputedSource = {
    readonly runtime: {
        readonly derived: {
            has(name: string): boolean;
            get(name: string): { readonly columns: readonly unknown[] } | undefined;
            keys(): Iterable<string>;
        };
    };
    acquire(name: string): { binding: ComputedBinding; release: () => void };
    binding(name: string): ComputedBinding | undefined;
    /** Defined for a table computed per sample (its samples, given each region's); see `samplesOf`. */
    samplesOf(name: string, regionsOf: (datasource: string) => readonly string[]): readonly string[] | undefined;
};

/** A `DerivedDataSourceBinding`: what `compute` reads of it. */
type ComputedBinding = {
    readonly ready: Promise<void>;
    readonly status: "computing" | "ready" | "error";
    readonly error: string | undefined;
};

const STORED: DataSourceOrigin = { kind: "stored" };
const DERIVED: DataSourceOrigin = { kind: "derived" };

/** Reads through to the record, so a replaced store or a rebuild in progress is seen as it happens. */
class RecordEntry implements DataSourceEntry {
    constructor(
        private readonly record: DataSourceRecord,
        private readonly errorOf: (name: string) => string | undefined,
    ) {}
    get error() {
        return this.record.derived ? this.errorOf(this.record.name) : undefined;
    }
    get name() {
        return this.record.name;
    }
    get origin() {
        return this.record.derived ? DERIVED : STORED;
    }
    get dataStore() {
        return this.record.dataStore;
    }
    get rebuilding() {
        return this.record.rebuilding;
    }
}

const projects = new WeakMap<object, ProjectData>();

/**
 * `ProjectData` backed by `ChartManager`'s own datasource list, which it keeps observable. This
 * backing is short-term: the target is datasources held outside `ChartManager`, and swapping to it
 * changes nothing that reads `ProjectData`. One per `ChartManager`, and each datasource keeps one
 * entry object, so entries can be compared and used as effect dependencies.
 */
export function chartManagerProjectData(cm: {
    readonly dataSources: readonly DataSourceRecord[];
    readonly computed?: ComputedSource;
}): ProjectData {
    let project = projects.get(cm);
    if (project) return project;
    /** The last `compute` of each derived datasource that failed. */
    const failures = observable.map<string, string>();
    const errorOf = (name: string) => {
        const live = cm.computed?.binding(name);
        return failures.get(name) ?? (live?.status === "error" ? live.error : undefined);
    };
    const perSample = (name: string) => cm.computed?.samplesOf(name, () => []) !== undefined;
    const entries = new WeakMap<DataSourceRecord, DataSourceEntry>();
    const entryOf = (record: DataSourceRecord) => {
        let entry = entries.get(record);
        if (!entry) {
            entry = new RecordEntry(record, errorOf);
            entries.set(record, entry);
        }
        return entry;
    };
    project = {
        get dataSources() {
            return cm.dataSources.map(entryOf);
        },
        get uncomputed() {
            const derived = cm.computed?.runtime.derived;
            if (!derived) return [];
            const registered = new Set(cm.dataSources.map(({ name }) => name));
            return [...derived.keys()]
                .filter((name) => !registered.has(name))
                .map((name) => ({
                    name,
                    columnCount: derived.get(name)?.columns.length ?? 0,
                    perSample: perSample(name),
                }));
        },
        get(name) {
            const record = cm.dataSources.find((ds) => ds.name === name);
            return record && entryOf(record);
        },
        async compute(name) {
            const computed = cm.computed;
            if (!computed?.runtime.derived.has(name)) throw new Error(`No derived datasource "${name}"`);
            if (perSample(name)) {
                throw new Error(`"${name}" is computed per sample, for the samples a view shows`);
            }
            // held only until it is registered: a registered store stays, with its rows
            const { binding, release } = computed.acquire(name);
            try {
                // rejects when the base node fails: nothing is registered, so nothing is remembered
                await binding.ready;
                // registered, but a writer other than the base failed: its columns are empty
                const failed = binding.status === "error" ? (binding.error ?? "Some columns failed") : undefined;
                runInAction(() => (failed ? failures.set(name, failed) : failures.delete(name)));
                if (failed) throw new Error(failed);
            } finally {
                release();
            }
        },
    };
    projects.set(cm, project);
    return project;
}
