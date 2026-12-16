import { action, comparer, makeObservable, observable, reaction, runInAction, when } from "mobx";
import type DataStore from "@/datastore/DataStore";
import type {
    AnalysisEntry,
    AnalysisLoad,
    AnalysisStore,
    ReloadResult,
    RevertResult,
    SaveResult,
} from "./analysisStore";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedGraph,
    type ComputedNodeSpec,
    type DerivedDataSource,
    evaluationOrder,
    outputTable,
    parseComputedGraph,
    stableJSON,
} from "./computedSpec";
import {
    baseNode,
    concatDerivedTables,
    type DerivedTable,
    derivedDataStore,
    isDerivedTable,
    joinDerivedTable,
    updateDerivedDataStore,
} from "./derivedTable";
import { specKey } from "./executor";
import type { ComputedGraphRuntime } from "./graphRuntime";
import { GraphViewState } from "./graphViewState";

/** Where derived datasources are registered: ChartManager, or a fake in tests. */
export type DerivedDataSourceHost = {
    /** The store registered under `name`, if any. */
    derivedDataStore(name: string): DataStore | undefined;
    /** Register a new datasource, so views and charts can name it. */
    addDerivedDataSource(store: DataStore): void;
    /** Swap the store behind `name` for one with other rows, rebuilding the charts on it. */
    replaceDataStore(name: string, store: DataStore): Promise<void>;
    /** Unregister a derived datasource whose node is gone, so its name is free again. */
    removeDerivedDataSource(name: string): void;
};

export type DerivedStatus = "computing" | "ready" | "error";

/** What `ProjectComputed` uses of the analysis store. */
export type AnalysesStore = Pick<AnalysisStore, "save" | "reload" | "revert" | "analyses" | "hasChanges">;

/** What the analyses notice shows. */
export type AnalysisNotices = {
    analyses: AnalysisEntry[];
    /** The project has `computed_graph.json` from before analyses, and no analyses. */
    legacyNotice: boolean;
    /** Why the analyses couldn't be loaded, if they couldn't. */
    error?: string;
};

/**
 * Bumped each time this runtime registers or removes a derived datasource, so a lookup by name can
 * observe registration without the host's datasource list being observable. A stand-in until the
 * project-level datasource model (`ProjectData`, docs/design/workspace/datasource-model.md) makes
 * the datasources themselves observable.
 */
const registrations = observable.box(0);
const registered = action(() => registrations.set(registrations.get() + 1));

/** Read inside a reaction to re-run it when a derived datasource is registered or removed. */
export function observeDerivedRegistrations(): number {
    return registrations.get();
}

/**
 * Every writer of the table settled: their results by node, and the key of the combination.
 * `errors` are other nodes than the base that failed; their columns are left empty.
 */
type Settled = {
    key: string;
    results: Map<string, unknown>;
    ds: DerivedDataSource;
    base: string;
    errors: string[];
    /**
     * For a partitioned base, each computed sample's results by node, in sample order; the table
     * stacks them. `results` is then empty.
     */
    samples?: [string, Map<string, unknown>][];
    /** Samples whose rows are from before an edit: kept on screen until they recompute. */
    stale?: string[];
};

/** Where one sample's rows are in a partitioned table, and the base node's result they came from. */
export type AppliedSample = { offset: number; size: number; result: DerivedTable };

/**
 * Keeps one derived datasource's DataStore in step with the nodes that make it, while bound.
 *
 * - **Several nodes may write one table**, joined on its key (`joinDerivedTable`): the node that
 *   outputs the key column makes the rows, and the others add columns to them, as zonal stats
 *   adds columns to a patch table. The store is written once every writer has settled, so it
 *   never shows new rows with columns computed for old ones. A writer other than the base that
 *   fails leaves its columns empty and reports the error.
 * - The first settled result registers the store; `ready` resolves then (or rejects, if the node
 *   fails first).
 * - A later result of the **same size** is written into the store as a data change, so charts on
 *   it redraw. One of **another size** replaces the store, and the charts on it are rebuilt.
 * - Results arrive faster than charts rebuild while a param is dragged. Only the newest waiting
 *   result is applied after a rebuild finishes; intermediate ones are dropped.
 */
export class DerivedDataSourceBinding {
    status: DerivedStatus = "computing";
    error: string | undefined = undefined;
    /**
     * The result the registered store now holds: what reads the node's other outputs alongside
     * the store, such as an element's geometry, should read, so the two never disagree.
     */
    applied: DerivedTable | undefined = undefined;
    /**
     * A partitioned table's samples, as the registered store holds them (in its order): where each
     * sample's rows are, and the result that sample's geometry is read from.
     */
    appliedSamples: ReadonlyMap<string, AppliedSample> = new Map();
    /** Samples in `appliedSamples` whose rows are from before the last edit. */
    staleSamples: ReadonlySet<string> = new Set();
    /**
     * The store `appliedSamples` index. A new sample changes the table's size, so the registered
     * store is replaced, and its charts rebuilt, before the offsets are; what draws a sample's rows
     * reads this store, so its rows and offsets always agree.
     */
    appliedStore: DataStore | undefined = undefined;
    private readonly readiness = Promise.withResolvers<void>();
    /** Resolves when the store is first registered; rejects if the node fails before that. */
    readonly ready = this.readiness.promise;
    private readonly stops: (() => void)[] = [];
    private latest: Settled | undefined;
    /** A drain is running; cleared in the same turn its loop ends, so no result waits unapplied. */
    private applying = false;
    private disposed = false;
    /** Failures reported so far: one during an apply supersedes that apply's result. */
    private failures = 0;

    constructor(
        private readonly runtime: ComputedGraphRuntime,
        private readonly host: DerivedDataSourceHost,
        readonly name: string,
    ) {
        // nobody need wait on it to avoid an unhandled rejection: `status` reports the failure too
        this.ready.catch(() => {});
        makeObservable<DerivedDataSourceBinding, "setStatus" | "setApplied">(this, {
            status: observable,
            error: observable,
            applied: observable.ref,
            appliedSamples: observable.ref,
            staleSamples: observable.ref,
            appliedStore: observable.ref,
            setStatus: action,
            setApplied: action,
        });
        try {
            this.start();
        } catch (e) {
            this.fail(e instanceof Error ? e.message : String(e));
        }
    }

    private setApplied(
        table: DerivedTable | undefined,
        samples: ReadonlyMap<string, AppliedSample> = new Map(),
        stale: ReadonlySet<string> = new Set(),
    ) {
        this.applied = table;
        this.appliedSamples = samples;
        this.staleSamples = stale;
        this.appliedStore = this.host.derivedDataStore(this.name);
    }

    private setStatus(status: DerivedStatus, error?: string) {
        this.status = status;
        this.error = error;
    }

    /** Report an error; rejects `ready` if nothing has settled it yet (a no-op once it has). */
    private fail(error: string) {
        this.failures++;
        this.setStatus("error", error);
        this.readiness.reject(new Error(error));
    }

    /** Whether the node making the rows runs per sample. Its table is then the samples pulled so far. */
    private partitioned(ds: DerivedDataSource): boolean {
        try {
            return this.runtime.spec(baseNode(ds))?.partition !== undefined;
        } catch {
            return false;
        }
    }

    private start() {
        const ds = this.runtime.derived.get(this.name);
        if (!ds) throw new Error(`No derived datasource "${this.name}"`);
        if (this.partitioned(ds)) {
            this.startSamples();
            return;
        }
        // every node writing the table, followed as nodes are added to it or removed
        const observed = new Map<string, () => void>();
        const writers = observable.box(0);
        this.stops.push(
            reaction(
                () => [...(this.runtime.derived.get(this.name)?.nodes ?? [])],
                (nodes) => {
                    const ids = new Set(nodes);
                    for (const id of ids) if (!observed.has(id)) observed.set(id, this.runtime.observe(id));
                    for (const [id, release] of observed) {
                        if (ids.has(id)) continue;
                        release();
                        observed.delete(id);
                    }
                    // the runs exist now: let the join below read them
                    runInAction(() => writers.set(writers.get() + 1));
                },
                { fireImmediately: true, equals: comparer.structural },
            ),
            () => {
                for (const release of observed.values()) release();
                observed.clear();
            },
        );
        this.stops.push(
            reaction(
                (): Settled | string | undefined => {
                    writers.get();
                    const current = this.runtime.derived.get(this.name);
                    if (!current) return undefined;
                    let base: string;
                    try {
                        base = baseNode(current);
                    } catch (e) {
                        return e instanceof Error ? e.message : String(e);
                    }
                    const results = new Map<string, unknown>();
                    const keys: string[] = [];
                    const errors: string[] = [];
                    for (const id of current.nodes) {
                        const run = this.runtime.run(id);
                        // wait for every writer, so a table never mixes columns from old and new rows
                        if (!run || run.status === "running" || run.status === "idle") return undefined;
                        if (run.status === "error") {
                            if (id === base) return run.error ?? "failed";
                            errors.push(`"${id}": ${run.error ?? "failed"}`);
                            keys.push(`${id}!`);
                            continue;
                        }
                        if (!run.key) return undefined;
                        results.set(id, run.result);
                        keys.push(run.key.key);
                    }
                    return { key: keys.join("|"), results, ds: current, base, errors };
                },
                (s) => {
                    if (s === undefined) return;
                    if (typeof s === "string") {
                        // a store from an earlier binding keeps its last rows, but this binding's
                        // first result failed all the same: `fail` settles `ready` either way (a
                        // no-op once it has resolved), so whoever waits on it can report the error
                        this.fail(s);
                        return;
                    }
                    this.enqueue(s);
                },
                {
                    fireImmediately: true,
                    equals: (a, b) => a === b || (isSettled(a) && isSettled(b) && a.key === b.key),
                },
            ),
        );
    }

    /** Each sample's last settled results, kept while one of its writers recomputes. */
    private settledSamples = new Map<string, { key: string; results: Map<string, unknown> }>();

    /**
     * A partitioned table: pulls nothing itself. Its rows are every sample whose base run has a
     * result for the current spec (or is recomputing for someone, so its old rows stay on screen
     * until the new ones are in). Each sample is updated once all its writers have settled, so
     * its rows never mix columns from old and new patches. Rebuilt as samples arrive.
     */
    private startSamples() {
        this.stops.push(
            reaction(
                (): Settled | string | undefined => {
                    const current = this.runtime.derived.get(this.name);
                    if (!current) return undefined;
                    let base: string;
                    try {
                        base = baseNode(current);
                    } catch (e) {
                        return e instanceof Error ? e.message : String(e);
                    }
                    const spec = this.runtime.spec(base);
                    if (!spec?.partition) return undefined; // no longer partitioned: re-bound by its holder
                    const runs = new Map(current.nodes.map((id) => [id, new Map(this.runtime.sampleRuns(id))]));
                    const samples: [string, Map<string, unknown>][] = [];
                    const keys: string[] = [];
                    const errors: string[] = [];
                    const stale: string[] = [];
                    const sampleNames = [...(runs.get(base)?.keys() ?? [])].sort();
                    const next = new Map<string, { key: string; results: Map<string, unknown> }>();
                    for (const sample of sampleNames) {
                        const baseRun = runs.get(base)?.get(sample);
                        if (!baseRun) continue;
                        const live = this.runtime.isObserved(base, sample);
                        const settling = current.nodes.some((id) => {
                            const st = runs.get(id)?.get(sample)?.status;
                            return st === "running" || (st === "idle" && this.runtime.isObserved(id, sample));
                        });
                        const kept = this.settledSamples.get(sample);
                        // any writer covering the sample whose result is not for its current spec
                        const outdated = current.nodes.some((id) => {
                            const spec = this.runtime.spec(id);
                            if (spec?.partition?.only && !spec.partition.only.includes(sample)) return false;
                            const run = runs.get(id)?.get(sample);
                            if (!spec || !run) return true;
                            if (run.status === "error") return false;
                            return run.result === undefined || run.stale || run.resultSpec !== specKey(spec);
                        });
                        const keep = () => {
                            if (!kept) return;
                            next.set(sample, kept);
                            samples.push([sample, kept.results]);
                            keys.push(`${sample}=${kept.key}~`);
                            stale.push(sample);
                        };
                        if (settling || (baseRun.result === undefined && baseRun.status !== "error")) {
                            keep();
                            continue;
                        }
                        if (baseRun.status === "error" || baseRun.result === undefined) {
                            errors.push(`${sample}: ${baseRun.error ?? "failed"}`);
                            continue;
                        }
                        // computed before an edit, and nothing pulls it now: the rows the table had
                        // stay, marked out of date; a binding made since takes them from the runs
                        if (!live && outdated && kept) {
                            keep();
                            continue;
                        }
                        const results = new Map<string, unknown>();
                        const parts: string[] = [];
                        for (const id of current.nodes) {
                            const run = runs.get(id)?.get(sample);
                            if (run?.status === "error" && id !== base) errors.push(`${sample} "${id}": ${run.error}`);
                            if (run?.result === undefined || run.status === "error") {
                                parts.push(`${id}!`);
                                continue;
                            }
                            results.set(id, run.result);
                            parts.push(run.key?.key ?? "?");
                        }
                        const key = parts.join(",");
                        next.set(sample, { key, results });
                        samples.push([sample, results]);
                        const old = outdated;
                        if (old) stale.push(sample);
                        keys.push(`${sample}=${key}${old ? "~" : ""}`);
                    }
                    this.settledSamples = next;
                    return { key: keys.join("|"), results: new Map(), ds: current, base, errors, samples, stale };
                },
                (s) => {
                    if (s === undefined) return;
                    if (typeof s === "string") {
                        this.fail(s);
                        return;
                    }
                    this.enqueue(s);
                },
                {
                    fireImmediately: true,
                    // a failure, or one cleared, changes no rows but must still be reported
                    equals: (a, b) =>
                        a === b ||
                        (isSettled(a) &&
                            isSettled(b) &&
                            a.key === b.key &&
                            a.errors.join("\0") === b.errors.join("\0")),
                },
            ),
        );
    }

    /** How many samples the registered table holds. */
    get samplesApplied(): number {
        return this.appliedSamples.size;
    }

    private enqueue(s: Settled) {
        this.latest = s;
        if (this.applying) return;
        this.applying = true;
        void this.drain();
    }

    private async drain() {
        try {
            while (this.latest && !this.disposed) {
                const s = this.latest;
                this.latest = undefined;
                const failures = this.failures;
                try {
                    await this.apply(s);
                    // a writer failed while this was applied: its error stands until a newer result
                    if (this.failures !== failures) continue;
                    if (s.errors.length) this.setStatus("error", `Some columns failed: ${s.errors.join("; ")}`);
                    else this.setStatus("ready");
                    this.readiness.resolve();
                } catch (e) {
                    const message = e instanceof Error ? e.message : String(e);
                    console.error(`Derived datasource "${this.name}":`, e);
                    this.fail(message);
                }
            }
        } finally {
            // in the turn the loop sees nothing waiting, so a result enqueued after starts a drain
            this.applying = false;
        }
    }

    private async apply({ results, ds, base, samples, stale }: Settled) {
        let table: DerivedTable;
        let applied: Map<string, AppliedSample> | undefined;
        if (samples) {
            applied = new Map();
            const parts: DerivedTable[] = [];
            let offset = 0;
            for (const [sample, sampleResults] of samples) {
                const own = sampleResults.get(base);
                if (!isDerivedTable(own)) continue;
                const part = joinDerivedTable(ds, sampleResults);
                applied.set(sample, { offset, size: part.size, result: own });
                parts.push(part);
                offset += part.size;
            }
            table = concatDerivedTables(
                parts,
                ds.columns.map((c) => c.field),
            );
        } else {
            table = joinDerivedTable(ds, results);
        }
        const store = this.host.derivedDataStore(this.name);
        if (!store) {
            this.host.addDerivedDataSource(derivedDataStore(ds, table));
            registered();
        } else if (!updateDerivedDataStore(store, ds, table)) {
            await this.host.replaceDataStore(this.name, derivedDataStore(ds, table));
        }
        // the base node's own result: what an element's geometry is read from
        if (applied) {
            this.setApplied(undefined, applied, new Set(stale));
            return;
        }
        const own = results.get(base);
        if (isDerivedTable(own)) this.setApplied(own);
    }

    /**
     * Stop following the node. The registered store stays, with its last rows. A binding stopped
     * before its first result rejects `ready`, so a caller waiting on it is not left waiting.
     */
    dispose() {
        this.disposed = true;
        for (const stop of this.stops.splice(0)) stop();
        this.readiness.reject(new Error(`Derived datasource "${this.name}" was removed before it was computed`));
    }
}

function isSettled(v: Settled | string | undefined): v is Settled {
    return typeof v === "object";
}

/**
 * The project's computed graph and the derived datasources it makes, registered with a host
 * (ChartManager). Derived datasources are computed on demand: when a view that uses one is
 * loaded (`prepareView`), or when one is created; not when the project opens.
 */
export class ProjectComputed {
    /** Observable, so a reader that looks up a binding before it exists re-renders when it does. */
    private readonly bindings = observable.map<string, { binding: DerivedDataSourceBinding; refs: number }>(undefined, {
        deep: false,
    });
    /** What the current view holds, released when the next view no longer uses it. */
    private readonly viewHolds = new Map<string, () => void>();
    /** The graph view's open state and selection: what "Show in graph" sets. */
    readonly graphView = new GraphViewState();

    /** Where the analyses are saved, once attached; undefined in static builds and in tests. */
    private store: AnalysesStore | undefined;
    /** Why the analyses couldn't be loaded, if they couldn't: then they aren't saved either. */
    private storeError: string | undefined;
    /** The graph captured with a view being saved, until its save settles. */
    private submitted: ComputedGraph | undefined;
    /** How the stored analyses stand, and whether to show the old-file notice: for the notice UI. */
    analysisNotices: AnalysisNotices = { analyses: [], legacyNotice: false };

    constructor(
        readonly runtime: ComputedGraphRuntime,
        private readonly host: DerivedDataSourceHost,
    ) {
        makeObservable<ProjectComputed, "applyNodes">(this, { analysisNotices: observable.ref, applyNodes: action });
    }

    isDerived(name: string) {
        return this.runtime.derived.has(name);
    }

    /**
     * Save the analyses to `store` from now on. `load` is how they loaded (its graph is already in
     * the runtime); `error` says why they couldn't be, in which case nothing is saved.
     */
    attachAnalyses(store: AnalysesStore | undefined, load: AnalysisLoad, error?: string) {
        this.store = store;
        this.storeError = error;
        runInAction(() => {
            this.analysisNotices = { analyses: load.analyses, legacyNotice: load.legacyNotice, error };
        });
    }

    /** Whether a save would write any analysis. */
    hasUnsavedAnalyses() {
        const graph = this.runtime.toJSON();
        // submitted with a view and still saving: as the view, it counts as saved until it fails
        if (this.submitted && stableJSON(graph) === stableJSON(this.submitted)) return false;
        return this.store?.hasChanges(graph) ?? false;
    }

    /**
     * Take the graph as a view is submitted for saving: the next `saveAnalyses` commits it, so the
     * analyses saved are the ones the view was captured with.
     */
    captureForSave() {
        this.submitted = this.runtime.toJSON();
    }

    /**
     * Commit the analyses that changed. Undefined when there's nowhere to save them (a static
     * build) and nothing would be lost; an error when they couldn't be loaded, since a save
     * could then clash with what's stored.
     */
    async saveAnalyses(): Promise<SaveResult | undefined> {
        const graph = this.submitted ?? this.runtime.toJSON();
        this.submitted = undefined;
        if (this.runtime.loadError || this.storeError) {
            if (graph.nodes.length === 0) return undefined;
            return { ok: false, kind: "error", message: this.runtime.loadError ?? this.storeError ?? "" };
        }
        if (!this.store) return undefined;
        const result = await this.store.save(graph);
        if (result.ok) this.refreshNotices();
        return result;
    }

    /**
     * Discard my changes to these analyses, with my unsaved nodes joined to them, and take the
     * stored versions. Refused, changing nothing, when other nodes I have depend on what it removes.
     */
    async reloadAnalyses(ids: string[]): Promise<ReloadResult> {
        if (!this.store) return { ok: true };
        const result = await this.store.reload(ids, this.runtime.toJSON(), (remove, add) =>
            this.applyReload(remove, add),
        );
        this.refreshNotices();
        return result;
    }

    /** Put a reload into the runtime if the graph it leaves checks; else say why not. */
    private applyReload(remove: string[], add: ComputedNodeSpec[]): string | undefined {
        const replaced = new Set([...remove, ...add.map((n) => n.id)]);
        const nodes = [...this.runtime.toJSON().nodes.filter((n) => !replaced.has(n.id)), ...add];
        const parsed = parseComputedGraph({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
        if (!parsed.ok) {
            const why = parsed.reason === "invalid" ? parsed.error.message : "unexpected schema version";
            return `Other changes of yours depend on these analyses (${why})`;
        }
        return this.applyNodes(remove, add);
    }

    /** Revert an invalid analysis to its last valid version, and load it. */
    async revertAnalysis(id: string): Promise<RevertResult | undefined> {
        if (!this.store) return undefined;
        const result = await this.store.revert(id);
        if (result.ok) this.applyNodes([], result.nodes);
        this.refreshNotices();
        return result;
    }

    private refreshNotices() {
        if (!this.store) return;
        const analyses = this.store.analyses();
        runInAction(() => {
            // the old-file notice stands until the repository has analyses of its own
            const legacyNotice = this.analysisNotices.legacyNotice && analyses.length === 0;
            this.analysisNotices = { ...this.analysisNotices, analyses, legacyNotice };
        });
    }

    /**
     * Take nodes out of the runtime, downstream first, unregistering the tables nothing writes any
     * more (those `add` writes again keep their store and binding); then put others in, upstream
     * first. Returns why, if a node couldn't be taken out.
     */
    private applyNodes(remove: string[], add: ComputedNodeSpec[]): string | undefined {
        const removing = remove.flatMap((id) => this.runtime.spec(id) ?? []);
        const order = evaluationOrder(removing)
            .map((spec) => spec.id)
            .reverse();
        const kept = new Set(add.flatMap((n) => outputTable(n)?.name ?? []));
        if (this.removeNodes(order, kept).length < order.length) return "Some nodes couldn't be taken out";
        for (const spec of evaluationOrder(add)) {
            if (this.runtime.spec(spec.id)) this.runtime.replaceNode(spec);
            else this.runtime.addNode(spec);
        }
        return undefined;
    }

    /**
     * Keep a derived datasource computed and its store in step, until `release` is called. Holds
     * are counted: a view, a layer drawing an element's table, a dialog. The last release stops
     * following the node; the registered store stays, with its last rows.
     */
    acquire(name: string): { binding: DerivedDataSourceBinding; release: () => void } {
        let held = this.bindings.get(name);
        if (!held) {
            const created = { binding: new DerivedDataSourceBinding(this.runtime, this.host, name), refs: 0 };
            runInAction(() => this.bindings.set(name, created));
            held = created;
        }
        const entry = held;
        entry.refs++;
        let released = false;
        const release = () => {
            if (released) return;
            released = true;
            entry.refs--;
            if (entry.refs > 0 || this.bindings.get(name) !== entry) return;
            entry.binding.dispose();
            runInAction(() => this.bindings.delete(name));
        };
        return { binding: entry.binding, release };
    }

    binding(name: string): DerivedDataSourceBinding | undefined {
        return this.bindings.get(name)?.binding;
    }

    /**
     * The samples a partitioned table can hold: its base node's `only`, else every region of its
     * partition's datasource. Undefined for a table that is not partitioned.
     */
    samplesOf(name: string, regionsOf: (datasource: string) => readonly string[]): readonly string[] | undefined {
        const ds = this.runtime.derived.get(name);
        if (!ds) return undefined;
        let base: string;
        try {
            base = baseNode(ds);
        } catch {
            return undefined;
        }
        const partition = this.runtime.spec(base)?.partition;
        if (!partition) return undefined;
        return partition.only ?? regionsOf(partition.datasource);
    }

    /**
     * Compute one sample of a partitioned table until `release`: every node writing it that
     * covers the sample, so its rows arrive with all their columns. Nothing else pulls a sample.
     */
    pull(name: string, sample: string): () => void {
        // the writers as they are while it is held: one added (statistics), removed, or whose
        // scope changes is observed or released as it happens
        const held = new Map<string, () => void>();
        const stop = reaction(
            () =>
                (this.runtime.derived.get(name)?.nodes ?? []).filter((id) => {
                    const only = this.runtime.spec(id)?.partition?.only;
                    return !only || only.includes(sample);
                }),
            (writers) => {
                for (const id of writers) if (!held.has(id)) held.set(id, this.runtime.observe(id, sample));
                for (const [id, release] of held) {
                    if (writers.includes(id)) continue;
                    release();
                    held.delete(id);
                }
            },
            { fireImmediately: true, equals: comparer.structural },
        );
        return () => {
            stop();
            for (const release of held.values()) release();
            held.clear();
        };
    }

    /**
     * Before a view's charts are built: compute the derived datasources it uses, so they are
     * registered with their rows, and release those the previous view held that this one does
     * not. One that fails is left unregistered, and the view leaves it out with its charts, as
     * for any missing datasource.
     */
    async prepareView(dataSources: Iterable<string>): Promise<void> {
        const used = new Set([...dataSources].filter((n) => this.isDerived(n)));
        for (const name of used) {
            if (!this.viewHolds.has(name)) this.viewHolds.set(name, this.acquire(name).release);
        }
        for (const [name, release] of this.viewHolds) {
            if (used.has(name)) continue;
            release();
            this.viewHolds.delete(name);
        }
        await Promise.all(
            [...used].map((name) =>
                this.binding(name)?.ready.catch((e) =>
                    console.error(`Derived datasource "${name}" is unavailable:`, e),
                ),
            ),
        );
    }

    /**
     * Remove nodes, downstream first (`unusedNodes` gives that order), and the derived datasources
     * left with no node writing them: their bindings stop and their stores are unregistered.
     * Returns the ids removed; stops at the first that cannot be removed, leaving the rest.
     */
    removeNodes(
        ids: readonly string[],
        /** Tables about to be written again: their stores and bindings stay. */
        keep: ReadonlySet<string> = new Set(),
    ): string[] {
        const removed: string[] = [];
        const tables = new Set<string>();
        for (const id of ids) {
            const spec = this.runtime.spec(id);
            if (!spec) continue;
            const table = outputTable(spec)?.name;
            try {
                this.runtime.removeNode(id);
            } catch (e) {
                console.error(`Computed node "${id}" was not removed:`, e);
                break;
            }
            removed.push(id);
            if (table) tables.add(table);
        }
        this.dropUnwritten(tables, keep);
        return removed;
    }

    /**
     * Replace a node's spec. When it writes another table than before (a patch grid renamed after
     * its new cells), that one is the node's from now on: a layer holding the node acquires it,
     * and the old one, if nothing writes it any more, goes as a removed node's would.
     */
    replaceNode(spec: ComputedNodeSpec) {
        const before = this.runtime.spec(spec.id);
        const table = before && outputTable(before)?.name;
        this.runtime.replaceNode(spec);
        if (table && table !== outputTable(spec)?.name) this.dropUnwritten([table]);
    }

    /**
     * Stop and unregister the tables of `names` that no node writes, so their names are free;
     * those in `keep`, about to be written again, stay.
     */
    private dropUnwritten(names: Iterable<string>, keep: ReadonlySet<string> = new Set()) {
        for (const name of names) {
            if (this.isDerived(name) || keep.has(name)) continue;
            this.viewHolds.get(name)?.();
            this.viewHolds.delete(name);
            const held = this.bindings.get(name);
            if (held) {
                held.binding.dispose();
                runInAction(() => this.bindings.delete(name));
            }
            this.host.removeDerivedDataSource(name);
            registered();
        }
    }

    /**
     * Add a node to the graph and compute the derived datasource (or element table) it outputs.
     * The caller holds it until `release`.
     */
    async create(
        spec: ComputedNodeSpec,
        /** For a partitioned node: the sample to compute first, held until `release`. */
        sample?: string,
    ): Promise<{ binding: DerivedDataSourceBinding; release: () => void }> {
        const table = outputTable(spec);
        if (!table) throw new Error(`Node "${spec.id}" does not output a table`);
        this.runtime.addNode(spec);
        const held = this.acquire(table.name);
        const pulled = spec.partition && sample !== undefined ? this.pull(table.name, sample) : undefined;
        const release = () => {
            pulled?.();
            held.release();
        };
        try {
            await held.binding.ready;
            if (pulled && sample !== undefined) {
                // the sample's first result, or its error: a node that never made it is not kept
                await when(() => {
                    const run = this.runtime.run(spec.id, sample);
                    return held.binding.appliedSamples.has(sample) || run?.status === "error";
                });
                const run = this.runtime.run(spec.id, sample);
                if (run?.status === "error") throw new Error(run.error ?? "failed");
            }
        } catch (e) {
            release();
            // a node that never made its table is not kept: a retry starts clean
            this.removeNodes([spec.id]);
            throw e;
        }
        return { binding: held.binding, release };
    }

    dispose() {
        for (const { binding } of this.bindings.values()) binding.dispose();
        runInAction(() => this.bindings.clear());
        this.viewHolds.clear();
        this.runtime.dispose();
    }
}
