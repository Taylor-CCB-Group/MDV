import { action, computed, makeObservable, observable, reaction, runInAction } from "mobx";
import type { z } from "zod";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedGraph,
    type ComputedGraphParse,
    type ComputedNodeSpec,
    type DerivedDataSource,
    parseComputedGraph,
} from "./computedSpec";
import { ComputedNodeRun } from "./executor";
import { type ImageRef, type InputEnv, imageSource } from "./inputs";
import { getOp, missingOp } from "./opRegistry";
import type { AnyComputedOp } from "./ops";
import { upgradeNodes } from "./opUpgrades";

type Entry = {
    id: string;
    /** The sample this run is for, when the node is partitioned. */
    sample: string | undefined;
    /** The datasource whose region `sample` is: the node's partition's when the run was made. */
    partitionOf?: string;
    run: ComputedNodeRun<z.ZodObject, unknown>;
    observers: number;
    /** Stops tracking, releases upstream nodes and aborts the run in flight. */
    stop?: () => void;
};

function nodeDeps(spec: ComputedNodeSpec | undefined): string[] {
    if (!spec) return [];
    const ids = Object.values(spec.inputs).flatMap((ref) => (ref.kind === "node" ? [ref.node] : []));
    return [...new Set(ids)].sort();
}

/** A run's entry: a node's, or one sample's of a partitioned node. */
const entryKey = (id: string, sample: string | undefined) => (sample === undefined ? id : `${id}\0${sample}`);

/**
 * The project's computed graph, evaluated: `docs/design/computed-columns.md` § Liveness.
 *
 * - **One evaluation per node**, whoever observes it: two charts on the same node share its run,
 *   its result and any run in flight.
 * - **Nothing unobserved computes.** `observe(id)` is ref-counted. The first observer starts the
 *   node (and, through its `node` inputs, everything upstream of it); the last release stops it,
 *   aborting a run in flight. A stopped node keeps its last result, so observing it again is
 *   free when its key has not changed; the per-op cache covers keys seen before.
 * - **Edges are resolved from upstream results.** A node's `node` inputs read the upstream
 *   node's run, whose key is part of the downstream key, so editing a param re-keys everything
 *   downstream and only observed nodes recompute.
 *
 * - **A partitioned node runs per sample.** `observe(id, sample)` pulls one sample's run, which
 *   reads its inputs for that sample and its upstream nodes' runs for the same sample. Nothing
 *   pulls every sample; what is pulled is what something on screen (or an explicit request) holds.
 *   A sample's run belongs to the partition it was pulled under: once the node's partition moves
 *   to another datasource, or its `only` leaves the sample out, the run is out of scope. It is no
 *   longer one of `sampleRuns`, and is dropped as soon as nothing observes it, unless a pull
 *   under the current partition (a sample of the same name there) takes it over first.
 *
 * The graph is replaced as a whole by `load` and edited by `addNode` / `setParams` /
 * `removeNode`, each checked by `parseComputedGraph` before it is applied, so an invalid edit
 * throws and leaves the graph as it was.
 */
export class ComputedGraphRuntime {
    graph: ComputedGraph = { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [] };
    /** Why the stored graph could not be used, if it could not. */
    loadError: string | undefined = undefined;

    private readonly entries = new Map<string, Entry>();
    private readonly env: InputEnv;
    /** Each sample's input environment: its own `sample`, and edges to the same sample's runs. */
    private readonly sampleEnvs = new Map<string, InputEnv>();
    /** Bumped when a sample's run is created or dropped, so `sampleRuns` can be observed. */
    private readonly runsChanged = observable.box(0);
    /** Bumped when a run gains its first observer or loses its last, so `isObserved` can be observed. */
    private readonly observedChanged = observable.box(0);

    constructor(
        env: InputEnv,
        private readonly ops: (id: string) => AnyComputedOp | undefined = getOp,
    ) {
        // the runs' inputs read other runs through `node`, which is what makes the edges; a
        // derived datasource is named only for its rows (selected by its key)
        this.env = {
            ...env,
            node: (id) => this.entry(id, undefined)?.run,
            derived: (name) => this.derived.get(name),
        };
        makeObservable<ComputedGraphRuntime, "apply">(this, {
            graph: observable.ref,
            loadError: observable,
            byId: computed,
            derived: computed,
            apply: action,
            load: action,
        });
    }

    get byId(): Map<string, ComputedNodeSpec> {
        return new Map(this.graph.nodes.map((n) => [n.id, n]));
    }

    /** Derived datasources by name: the `datasource` outputs of the nodes, assembled. */
    get derived(): Map<string, DerivedDataSource> {
        const parsed = parseComputedGraph(this.graph);
        return parsed.ok ? parsed.derived : new Map();
    }

    spec(id: string): ComputedNodeSpec | undefined {
        return this.byId.get(id);
    }

    /** The samples of a partition's datasource: its region keys. None if it is not loaded. */
    regionsOf(datasource: string): string[] {
        let store: ReturnType<InputEnv["dataStore"]>;
        try {
            store = this.env.dataStore(datasource);
        } catch {
            return [];
        }
        return Object.keys(store.regions?.all_regions ?? {});
    }

    /** The op node `id` runs, if this runtime has it; read without observing the node. */
    opOf(id: string): AnyComputedOp | undefined {
        const spec = this.spec(id);
        return spec && this.ops(spec.op);
    }

    /**
     * Replace the graph with a stored one, its nodes upgraded to their ops' current versions where
     * they can be (`upgradeNodes`). A graph from a newer MDV, or one that does not check, is not
     * used: the runtime keeps an empty graph and says why in `loadError`.
     */
    load(json: unknown): ComputedGraphParse {
        const stored = parseComputedGraph(json);
        // nodes an older op version saved, read as the current one where they can be; checked
        // again, and read as stored if the upgrade does not check
        const upgraded = stored.ok ? parseComputedGraph(upgradeNodes(stored.graph)) : stored;
        const parsed = upgraded.ok ? upgraded : stored;
        if (parsed.ok) {
            this.graph = parsed.graph;
            this.loadError = undefined;
        } else {
            this.graph = { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [] };
            this.loadError =
                parsed.reason === "newer"
                    ? `The computed graph was saved by a newer MDV (schema version ${parsed.schemaVersion})`
                    : `The computed graph is invalid: ${parsed.error.message}`;
        }
        return parsed;
    }

    /**
     * What an image source declares (its channels' labels and its levels), read through the same
     * env its readers use, for the pickers that edit what a node reads of it. A ref with no region
     * is read per sample: `at` names the sample and the partition's datasource.
     */
    async describeImage(
        ref: ImageRef,
        at?: { sample: string; datasource: string },
        signal = new AbortController().signal,
    ): Promise<{ channels: readonly (string | undefined)[]; levelCount: number }> {
        if (!this.env.image) throw new Error("Images are not available here");
        const source = imageSource(ref, at?.sample);
        if (!source) throw new Error(`"${ref.element}" is read per sample, and no sample was given`);
        // a ref with no region is the sample's, from the partition's datasource, as a run reads it
        const { channels, levelCount } = await this.env
            .image(source, ref.region === undefined ? at?.datasource : undefined)
            .load(signal);
        return { channels, levelCount };
    }

    /** The graph as stored: plain JSON. */
    toJSON(): ComputedGraph {
        return this.graph;
    }

    addNode(spec: ComputedNodeSpec) {
        if (this.byId.has(spec.id)) throw new Error(`Computed node "${spec.id}" already exists`);
        this.apply([...this.graph.nodes, spec]);
    }

    /** Merge `params` into a node's params: its key changes, and observed nodes downstream recompute. */
    setParams(id: string, params: Record<string, unknown>) {
        const node = this.byId.get(id);
        if (!node) throw new Error(`No computed node "${id}"`);
        this.replaceNode({ ...node, params: { ...node.params, ...params } });
    }

    replaceNode(spec: ComputedNodeSpec) {
        if (!this.byId.has(spec.id)) throw new Error(`No computed node "${spec.id}"`);
        this.apply(this.graph.nodes.map((n) => (n.id === spec.id ? spec : n)));
    }

    removeNode(id: string) {
        this.apply(this.graph.nodes.filter((n) => n.id !== id));
        // its runs go with it unless something still observes them; see `entry`
        let dropped = false;
        for (const [k, e] of this.entries) {
            if (e.id !== id || e.observers > 0) continue;
            this.entries.delete(k);
            dropped ||= e.sample !== undefined;
        }
        if (dropped) this.bumpRuns();
    }

    private apply(nodes: ComputedNodeSpec[]) {
        const parsed = parseComputedGraph({ ...this.graph, nodes });
        if (!parsed.ok) {
            throw parsed.reason === "invalid" ? parsed.error : new Error("Computed graph: unexpected schema version");
        }
        this.graph = parsed.graph;
        // sample runs the edit took out of scope, that nothing holds
        let dropped = false;
        for (const [k, e] of this.entries) {
            if (e.observers > 0 || this.inScope(e)) continue;
            this.entries.delete(k);
            dropped = true;
        }
        if (dropped) this.bumpRuns();
    }

    /**
     * Whether a sample's run is still one of its node's samples: the node runs per sample of the
     * datasource the run was pulled under, with the sample in scope. A node's own run always is.
     */
    private inScope(e: Entry): boolean {
        if (e.sample === undefined) return true;
        const partition = this.spec(e.id)?.partition;
        if (!partition || partition.datasource !== e.partitionOf) return false;
        return !partition.only || partition.only.includes(e.sample);
    }

    /**
     * A node's evaluation (for a partitioned node, one sample's), if it has been observed. Read
     * its fields from an observer.
     */
    run(id: string, sample?: string): ComputedNodeRun<z.ZodObject, unknown> | undefined {
        return this.entry(id, sample)?.run;
    }

    /**
     * Every sample's run of a partitioned node that has been pulled, observed or not, while it is
     * in scope: the ones that hold a result are what a table of the samples computed so far is
     * made of. Observable.
     */
    sampleRuns(id: string): [string, ComputedNodeRun<z.ZodObject, unknown>][] {
        this.runsChanged.get();
        const out: [string, ComputedNodeRun<z.ZodObject, unknown>][] = [];
        for (const e of this.entries.values()) {
            if (e.id === id && e.sample !== undefined && this.inScope(e)) out.push([e.sample, e.run]);
        }
        return out;
    }

    /**
     * About how long a sample of node `id` takes, in ms: the mean of its samples' last runs that
     * computed. Undefined until one has. Observable.
     */
    estimateMs(id: string): number | undefined {
        let total = 0;
        let n = 0;
        for (const [, run] of this.sampleRuns(id)) {
            if (run.lastRunMs === undefined) continue;
            total += run.lastRunMs;
            n++;
        }
        return n > 0 ? total / n : undefined;
    }

    /** Whether a node (or one sample of it) is computing for someone now. Observable. */
    isObserved(id: string, sample?: string) {
        this.observedChanged.get();
        return (this.entries.get(entryKey(id, sample))?.observers ?? 0) > 0;
    }

    private envFor(sample: string | undefined): InputEnv {
        if (sample === undefined) return this.env;
        let env = this.sampleEnvs.get(sample);
        if (!env) {
            env = { ...this.env, sample, node: (id) => this.entry(id, sample)?.run };
            this.sampleEnvs.set(sample, env);
        }
        return env;
    }

    private entry(id: string, sample: string | undefined, create = false): Entry | undefined {
        const k = entryKey(id, sample);
        let e = this.entries.get(k);
        const spec = this.spec(id);
        // a node re-added under the same id with another op gets a new run, once nothing observes the old one
        if (create && e && e.observers === 0 && spec && spec.op !== e.run.op.name) {
            this.entries.delete(k);
            e = undefined;
        }
        if (!e && create) {
            const op = (spec && this.ops(spec.op)) ?? missingOp(spec?.op ?? id);
            const partitionOf = sample === undefined ? undefined : spec?.partition?.datasource;
            e = { id, sample, partitionOf, run: new ComputedNodeRun(op, this.envFor(sample)), observers: 0 };
            this.entries.set(k, e);
            if (sample !== undefined) this.bumpRuns();
        } else if (create && e && sample !== undefined && !this.inScope(e)) {
            // pulled again under the node's current partition (a sample of the same name in its
            // new datasource) while an earlier holder keeps it: its run follows the current spec,
            // so it is this partition's now, shared as every run is
            const partitionOf = spec?.partition?.datasource;
            if (partitionOf !== undefined && partitionOf !== e.partitionOf) {
                e.partitionOf = partitionOf;
                this.bumpRuns();
            }
        }
        return e;
    }

    /**
     * Keep node `id` evaluated until the returned function is called. Nodes it reads through
     * `node` inputs are observed for as long as it is, following edits to its edges. A
     * partitioned node is observed one `sample` at a time; its upstream nodes for the same sample.
     */
    observe(id: string, sample?: string): () => void {
        const e = this.entry(id, sample, true);
        if (!e) throw new Error(`No computed node "${id}"`);
        e.observers++;
        if (e.observers === 1) {
            e.stop = this.start(id, e);
            this.bumpObserved();
        }
        let released = false;
        return () => {
            if (released) return;
            released = true;
            e.observers--;
            if (e.observers === 0) {
                e.stop?.();
                e.stop = undefined;
                // held past an edit that took it out of scope: nothing will read it again
                const k = entryKey(id, sample);
                if (!this.inScope(e) && this.entries.get(k) === e) {
                    this.entries.delete(k);
                    this.bumpRuns();
                }
                this.bumpObserved();
            }
        };
    }

    private bumpRuns() {
        runInAction(() => this.runsChanged.set(this.runsChanged.get() + 1));
    }

    private bumpObserved() {
        runInAction(() => this.observedChanged.set(this.observedChanged.get() + 1));
    }

    private start(id: string, e: Entry): () => void {
        const upstream = new Map<string, () => void>();
        // upstream first: the node's `node` inputs bind to their runs
        const disposeEdges = reaction(
            () => nodeDeps(this.spec(id)).join("\0"),
            (key) => {
                const ids = new Set(key ? key.split("\0") : []);
                for (const dep of ids) {
                    if (!upstream.has(dep) && this.spec(dep)) upstream.set(dep, this.observe(dep, e.sample));
                }
                for (const [dep, release] of upstream) {
                    if (ids.has(dep)) continue;
                    release();
                    upstream.delete(dep);
                }
            },
            { fireImmediately: true },
        );
        const stopRun = e.run.track(() => {
            const spec = this.spec(id);
            // an op this runtime has not got, or one replaced under the same id, needs a new run
            if (spec && spec.op !== e.run.op.name) throw new Error(`Node "${id}" changed op; it must be re-added`);
            return spec;
        });
        return () => {
            stopRun();
            disposeEdges();
            for (const release of upstream.values()) release();
            upstream.clear();
        };
    }

    /** Stop every node. */
    dispose() {
        for (const e of this.entries.values()) {
            e.stop?.();
            e.stop = undefined;
            e.observers = 0;
        }
        this.bumpObserved();
    }
}
