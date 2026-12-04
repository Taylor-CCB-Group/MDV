import { action, computed, makeObservable, observable, reaction } from "mobx";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedGraph,
    type ComputedGraphParse,
    type ComputedNodeSpec,
    type DerivedDataSource,
    parseComputedGraph,
} from "./computedSpec";
import { ComputedNodeRun } from "./executor";
import type { InputEnv } from "./inputs";
import { getOp, missingOp } from "./opRegistry";
import type { AnyComputedOp } from "./ops";

type Entry = {
    run: ComputedNodeRun<unknown, unknown>;
    observers: number;
    /** Stops tracking, releases upstream nodes and aborts the run in flight. */
    stop?: () => void;
};

function nodeDeps(spec: ComputedNodeSpec | undefined): string[] {
    if (!spec) return [];
    const ids = Object.values(spec.inputs).flatMap((ref) => (ref.kind === "node" ? [ref.node] : []));
    return [...new Set(ids)].sort();
}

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

    constructor(
        env: InputEnv,
        private readonly ops: (id: string) => AnyComputedOp | undefined = getOp,
    ) {
        // the runs' inputs read other runs through `node`, which is what makes the edges; reads
        // of a derived datasource by name read the runs of the nodes that write it
        this.env = {
            ...env,
            node: (id) => this.entry(id)?.run,
            derived: (name) => {
                const ds = this.derived.get(name);
                return ds && { ds, writer: (id) => this.entry(id)?.run };
            },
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

    /**
     * Replace the graph with a stored one. A graph from a newer MDV, or one that does not check,
     * is not used: the runtime keeps an empty graph and says why in `loadError`.
     */
    load(json: unknown): ComputedGraphParse {
        const parsed = parseComputedGraph(json);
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
        // its run goes with it unless something still observes it; see `entry`
        if (this.entries.get(id)?.observers === 0) this.entries.delete(id);
    }

    private apply(nodes: ComputedNodeSpec[]) {
        const parsed = parseComputedGraph({ ...this.graph, nodes });
        if (!parsed.ok) {
            throw parsed.reason === "invalid" ? parsed.error : new Error("Computed graph: unexpected schema version");
        }
        this.graph = parsed.graph;
    }

    /** A node's evaluation, if it has been observed. Read its fields from an observer. */
    run(id: string): ComputedNodeRun<unknown, unknown> | undefined {
        return this.entry(id)?.run;
    }

    /** Whether a node is computing for someone now. */
    isObserved(id: string) {
        return (this.entries.get(id)?.observers ?? 0) > 0;
    }

    private entry(id: string, create = false): Entry | undefined {
        let e = this.entries.get(id);
        const spec = this.spec(id);
        // a node re-added under the same id with another op gets a new run, once nothing observes the old one
        if (create && e && e.observers === 0 && spec && spec.op !== e.run.op.id) {
            this.entries.delete(id);
            e = undefined;
        }
        if (!e && create) {
            const op = (spec && this.ops(spec.op)) ?? missingOp(spec?.op ?? id);
            e = { run: new ComputedNodeRun(op, this.env), observers: 0 };
            this.entries.set(id, e);
        }
        return e;
    }

    /**
     * Keep node `id` evaluated until the returned function is called. Nodes it reads through
     * `node` inputs are observed for as long as it is, following edits to its edges.
     */
    observe(id: string): () => void {
        const e = this.entry(id, true);
        if (!e) throw new Error(`No computed node "${id}"`);
        e.observers++;
        if (e.observers === 1) e.stop = this.start(id, e);
        let released = false;
        return () => {
            if (released) return;
            released = true;
            e.observers--;
            if (e.observers === 0) {
                e.stop?.();
                e.stop = undefined;
            }
        };
    }

    private start(id: string, e: Entry): () => void {
        const upstream = new Map<string, () => void>();
        // upstream first: the node's `node` inputs bind to their runs
        const disposeEdges = reaction(
            () => nodeDeps(this.spec(id)).join("\0"),
            (key) => {
                const ids = new Set(key ? key.split("\0") : []);
                for (const dep of ids) if (!upstream.has(dep) && this.spec(dep)) upstream.set(dep, this.observe(dep));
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
            if (spec && spec.op !== e.run.op.id) throw new Error(`Node "${id}" changed op; it must be re-added`);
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
    }
}
