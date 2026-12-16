import { isPortGroup, OTHER_CATEGORY, type PortDecl } from "intraspatial/graph/descriptor";
import type { z } from "zod";
import {
    type ColumnSpec,
    type ComputedNodeSpec,
    type DerivedDataSource,
    evaluationOrder,
    type InputRef,
    outputTable,
    type Partition,
} from "./computedSpec";
import type { DerivedDataSourceBinding } from "./derivedDataSources";
import type { ComputedNodeRun } from "./executor";
import type { ComputedGraphRuntime } from "./graphRuntime";
import type { AnyComputedOp, PortKind, RunProgress } from "./ops";
import { type ParamField, paramFields } from "./paramFields";

export type GraphViewNode = {
    kind: "node";
    key: string;
    spec: ComputedNodeSpec;
    /** The op the node runs, if this MDV has it. */
    op: AnyComputedOp | undefined;
    /** Its op's category, or `Other` when the op gives none or this MDV doesn't have it. */
    category: string;
    params: ParamField[];
    /**
     * Its inputs by name, each with the key of the item it comes from, and the port its op
     * declares for it, if any (zonal statistics' image inputs have none until port groups).
     */
    inputs: { name: string; ref: InputRef; from: string; port?: PortDecl<PortKind> }[];
    /** The op version the node was saved with, when it is older than the one this MDV runs. */
    olderVersion?: number;
    state: NodeState;
};

/**
 * Why a node is or isn't computing. Only a node something pulls computes (a view holding its
 * table, a layer drawing it), so most nodes in most views are `notPulled`.
 */
export type NodeState =
    /** No run, or a run nothing observes; `kept` when it still holds its last result. */
    | { kind: "notPulled"; kept: boolean }
    /** Pulled, but not started: its inputs are not bound yet. */
    | { kind: "waiting" }
    /** `stale`: the result on screen is for older params or inputs, and stays until this run ends. */
    | { kind: "running"; progress?: RunProgress; stale: boolean }
    | { kind: "done" }
    | { kind: "failed"; error: string; stale: boolean }
    /** A node run per sample (`spec.partition`): each sample pulled, or kept from a pull, with its state. */
    | { kind: "perSample"; samples: { sample: string; state: SampleState }[] }
    | { kind: "cantRun"; reason: "missingOp" | "newerVersion" | "olderVersion" | "invalidParams"; message: string };

/** One sample's run of a node run per sample. */
export type SampleState = Exclude<NodeState, { kind: "perSample" } | { kind: "cantRun" }>;

/** A derived datasource (or an element's table), as the nodes writing it declare it. */
export type GraphViewTable = {
    kind: "table";
    key: string;
    name: string;
    /** The column whose values identify a row. */
    keyColumn: string;
    columns: (ColumnSpec & { node: string })[];
    /** The nodes writing it; the one making the key column makes its rows. */
    writers: string[];
    /** Set while something holds the table (a view, a layer): whether it's ready, and its rows once it is. */
    binding?: { status: DerivedDataSourceBinding["status"]; error?: string; rows?: number };
};

/** Something outside the graph that nodes read: a datasource, an image or labels element, or shapes. */
export type GraphViewSourceItem = {
    kind: "source";
    key: string;
    source: "datasource" | "image" | "shapes";
    title: string;
    /** The region of a SpatialData element. */
    region?: string;
    /** An element read with no region: each sample's own, by a node run per sample. */
    eachSample?: true;
    /** Each input that reads it. */
    reads: { node: string; input: string; ref: InputRef }[];
};

export type GraphViewItem = GraphViewNode | GraphViewTable | GraphViewSourceItem;

/** An arrow from one item to another, labelled with the input it feeds (`input#port` for a port), or `writes`. */
export type GraphViewEdge = { from: string; to: string; label: string };

/**
 * Nodes joined by edges, or by a derived table one writes and another writes or reads: roughly an
 * **Analysis**. Reading the same source doesn't join chains, or every node over one cells table
 * would be one chain.
 */
export type GraphViewChain = {
    key: string;
    /** Its tables, or its nodes when it makes none. */
    title: string;
    /** Node ids, in evaluation order. */
    nodes: string[];
    tables: string[];
};

export type GraphViewModel = {
    /** Why the stored graph couldn't be used, if it couldn't; the graph is then empty. */
    loadError?: string;
    sources: GraphViewSourceItem[];
    nodes: GraphViewNode[];
    tables: GraphViewTable[];
    edges: GraphViewEdge[];
    /** Every item in the project by key, also in one chain's view. */
    byKey: Map<string, GraphViewItem>;
    /** The project's chains, by their first node in evaluation order. */
    chains: GraphViewChain[];
    /** The chain of each node and table, and of each source read by one chain only. */
    chainOf: Map<string, string>;
};

/** What the model reads: the project's computed graph runtime and its derived-datasource bindings. */
export type GraphViewSource = {
    runtime: ComputedGraphRuntime;
    binding(name: string): DerivedDataSourceBinding | undefined;
};

export const nodeKey = (id: string) => `node:${id}`;
export const tableKey = (name: string) => `table:${name}`;
const part = encodeURIComponent;

/**
 * The item a host ref reads: a derived table it names, or a source. An image with no region is
 * each sample's own, so it is one source for each datasource whose samples read it.
 */
function refItem(
    ref: Exclude<InputRef, { kind: "node" }>,
    derived: Map<string, DerivedDataSource>,
    partition: Partition | undefined,
): { key: string; source?: Omit<GraphViewSourceItem, "key" | "reads" | "kind"> } {
    switch (ref.kind) {
        case "image":
            if (ref.region === undefined) {
                return {
                    key: `source:image-each:${part(partition?.datasource ?? "")}/${part(ref.element)}`,
                    source: { source: "image", title: ref.element, eachSample: true },
                };
            }
            return {
                key: `source:image:${part(ref.region)}/${part(ref.element)}`,
                source: { source: "image", title: ref.element, region: ref.region },
            };
        case "raster":
            return {
                key: `source:image:${part(ref.region)}/${part(ref.element)}`,
                source: { source: "image", title: ref.element, region: ref.region },
            };
        case "regions":
            return {
                key: `source:shapes:${part(ref.region)}/${part(ref.element)}`,
                source: { source: "shapes", title: ref.element, region: ref.region },
            };
        default:
            if (derived.has(ref.datasource)) return { key: tableKey(ref.datasource) };
            return {
                key: `source:datasource:${part(ref.datasource)}`,
                source: { source: "datasource", title: ref.datasource },
            };
    }
}

function nodeState(
    runtime: ComputedGraphRuntime,
    spec: ComputedNodeSpec,
    op: AnyComputedOp | undefined,
    paramsError: string | undefined,
): NodeState {
    if (!op)
        return {
            kind: "cantRun",
            reason: "missingOp",
            message: `"${spec.op}" is not available in this version of MDV`,
        };
    if (spec.opVersion > op.version) {
        return {
            kind: "cantRun",
            reason: "newerVersion",
            message: `"${spec.op}" version ${spec.opVersion} was made by a newer MDV (this one has ${op.version})`,
        };
    }
    if (paramsError && spec.opVersion < op.version) {
        // what an earlier MDV saved isn't migrated (#803): its params are only a symptom
        return {
            kind: "cantRun",
            reason: "olderVersion",
            message: `"${spec.op}" version ${spec.opVersion} was made by an earlier MDV: remove it and add it again`,
        };
    }
    if (paramsError) return { kind: "cantRun", reason: "invalidParams", message: paramsError };
    if (spec.partition) {
        const samples = runtime
            .sampleRuns(spec.id)
            .map(([sample, run]) => ({ sample, state: runState(run, runtime.isObserved(spec.id, sample)) }))
            .sort((a, b) => a.sample.localeCompare(b.sample));
        return { kind: "perSample", samples };
    }
    // observed first: a run is created by the first pull, which `run` alone doesn't follow
    const observed = runtime.isObserved(spec.id);
    const run = runtime.run(spec.id);
    return run ? runState(run, observed) : { kind: "notPulled", kept: false };
}

function runState(run: ComputedNodeRun<z.ZodObject, unknown>, observed: boolean): SampleState {
    if (!observed) return { kind: "notPulled", kept: run.result !== undefined };
    switch (run.status) {
        case "idle":
            return { kind: "waiting" };
        case "running":
            return run.progress
                ? { kind: "running", progress: run.progress, stale: run.stale }
                : { kind: "running", stale: run.stale };
        case "done":
            return { kind: "done" };
        case "error":
            return { kind: "failed", error: run.error ?? "Failed", stale: run.stale };
    }
}

/**
 * The graph view's model: `docs/design/computed-columns.md` § Provenance. Read from an observer:
 * it reads the runtime's observable graph and runs, but never observes a node, so seeing a node
 * here does not pull it.
 */
export function graphViewModel(project: GraphViewSource): GraphViewModel {
    const { runtime } = project;
    const derived = runtime.derived;
    const sources = new Map<string, GraphViewSourceItem>();
    const edges: GraphViewEdge[] = [];
    const nodes = evaluationOrder(runtime.graph.nodes).map((spec): GraphViewNode => {
        const key = nodeKey(spec.id);
        const op = runtime.opOf(spec.id);
        const { fields, error } = paramFields(op?.params, spec.params);
        const ports = new Map(op?.inputs.flatMap((d) => (isPortGroup(d) ? [] : [[d.name, d] as const])));
        const inputs = Object.entries(spec.inputs).map(([name, ref]) => {
            const port = ports.get(name);
            if (ref.kind === "node") {
                const from = nodeKey(ref.node);
                edges.push({ from, to: key, label: ref.port ? `${name}#${ref.port}` : name });
                return { name, ref, from, port };
            }
            const item = refItem(ref, derived, spec.partition);
            if (item.source) {
                const source = sources.get(item.key) ?? { kind: "source", key: item.key, ...item.source, reads: [] };
                source.reads.push({ node: spec.id, input: name, ref });
                sources.set(item.key, source);
            }
            edges.push({ from: item.key, to: key, label: name });
            return { name, ref, from: item.key, port };
        });
        const table = outputTable(spec);
        if (table) edges.push({ from: key, to: tableKey(table.name), label: "writes" });
        return {
            kind: "node",
            key,
            spec,
            op,
            category: op?.category ?? OTHER_CATEGORY,
            params: fields,
            inputs,
            olderVersion: op && spec.opVersion < op.version ? spec.opVersion : undefined,
            state: nodeState(runtime, spec, op, error),
        };
    });
    const tables = [...derived.values()].map((ds): GraphViewTable => {
        const b = project.binding(ds.name);
        return {
            kind: "table",
            key: tableKey(ds.name),
            name: ds.name,
            keyColumn: ds.key,
            columns: ds.columns,
            writers: ds.nodes,
            binding: b && {
                status: b.status,
                ...(b.error === undefined ? {} : { error: b.error }),
                // a partitioned table's rows are in its samples: the registered store holds them all
                rows: b.applied?.size ?? b.appliedStore?.size,
            },
        };
    });
    const sourceList = [...sources.values()];
    const byKey = new Map<string, GraphViewItem>([...sourceList, ...nodes, ...tables].map((i) => [i.key, i]));
    const { chains, chainOf } = findChains(nodes, tables, sourceList);
    return { loadError: runtime.loadError, sources: sourceList, nodes, tables, edges, byKey, chains, chainOf };
}

function findChains(nodes: GraphViewNode[], tables: GraphViewTable[], sources: GraphViewSourceItem[]) {
    // union-find over item keys: node edges, and nodes with the tables they write or read
    const parent = new Map<string, string>();
    const root = (k: string): string => {
        const p = parent.get(k) ?? k;
        if (p === k) return k;
        const r = root(p);
        parent.set(k, r);
        return r;
    };
    const join = (a: string, b: string) => parent.set(root(a), root(b));
    for (const node of nodes) {
        root(node.key);
        for (const input of node.inputs) if (!input.from.startsWith("source:")) join(node.key, input.from);
    }
    for (const table of tables) for (const w of table.writers) join(tableKey(table.name), nodeKey(w));
    const byRoot = new Map<string, GraphViewChain>();
    const chainOf = new Map<string, string>();
    for (const node of nodes) {
        const r = root(node.key);
        let chain = byRoot.get(r);
        if (!chain) {
            chain = { key: `chain:${node.spec.id}`, title: "", nodes: [], tables: [] };
            byRoot.set(r, chain);
        }
        chain.nodes.push(node.spec.id);
        chainOf.set(node.key, chain.key);
    }
    for (const table of tables) {
        const chain = byRoot.get(root(tableKey(table.name)));
        if (!chain) continue;
        chain.tables.push(table.name);
        chainOf.set(table.key, chain.key);
    }
    for (const source of sources) {
        const of = new Set(source.reads.map((r) => chainOf.get(nodeKey(r.node))));
        const [only] = of;
        if (of.size === 1 && only) chainOf.set(source.key, only);
    }
    const chains = [...byRoot.values()];
    for (const chain of chains) chain.title = (chain.tables.length ? chain.tables : chain.nodes).join(", ");
    return { chains, chainOf };
}

/** The part of the model one chain draws: its nodes and tables, the sources they read, and the edges among them. */
export function chainView(model: GraphViewModel, chain: string): GraphViewModel {
    const c = model.chains.find((x) => x.key === chain);
    if (!c) return { ...model, sources: [], nodes: [], tables: [], edges: [] };
    const nodes = model.nodes.filter((n) => c.nodes.includes(n.spec.id));
    const tables = model.tables.filter((t) => c.tables.includes(t.name));
    const read = new Set(nodes.flatMap((n) => n.inputs.map((i) => i.from)));
    const sources = model.sources.filter((s) => read.has(s.key));
    const kept = new Set<string>([...nodes, ...tables, ...sources].map((i) => i.key));
    const edges = model.edges.filter((e) => kept.has(e.from) && kept.has(e.to));
    // `byKey` stays whole: the inspector links to items in other chains (a shared source's readers)
    return { ...model, sources, nodes, tables, edges };
}
