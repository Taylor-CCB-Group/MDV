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
}

/**
 * A derived datasource the computed graph defines that nothing has computed yet. Derived
 * datasources are computed on demand (a view, a layer or `compute` needs one), so until then it
 * has a name and columns but no store and no rows.
 */
export interface UncomputedDataSource {
    readonly name: string;
    readonly columnCount: number;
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
     * to `dataSources`. Rejects if its node fails. The store stays registered afterwards.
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
    acquire(name: string): { binding: { readonly ready: Promise<void> }; release: () => void };
};

const STORED: DataSourceOrigin = { kind: "stored" };
const DERIVED: DataSourceOrigin = { kind: "derived" };

/** Reads through to the record, so a replaced store or a rebuild in progress is seen as it happens. */
class RecordEntry implements DataSourceEntry {
    constructor(private readonly record: DataSourceRecord) {}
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
    const entries = new WeakMap<DataSourceRecord, DataSourceEntry>();
    const entryOf = (record: DataSourceRecord) => {
        let entry = entries.get(record);
        if (!entry) {
            entry = new RecordEntry(record);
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
                .map((name) => ({ name, columnCount: derived.get(name)?.columns.length ?? 0 }));
        },
        get(name) {
            const record = cm.dataSources.find((ds) => ds.name === name);
            return record && entryOf(record);
        },
        async compute(name) {
            if (!cm.computed?.runtime.derived.has(name)) throw new Error(`No derived datasource "${name}"`);
            // held only until it is registered: a registered store stays, with its rows
            const { binding, release } = cm.computed.acquire(name);
            try {
                await binding.ready;
            } finally {
                release();
            }
        },
    };
    projects.set(cm, project);
    return project;
}
