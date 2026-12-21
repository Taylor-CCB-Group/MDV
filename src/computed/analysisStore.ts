import { z } from "zod";
import { type AnalysisSummary, AnalysisSummarySchema } from "@/repository/documentKinds";
import type {
    CommitFailure,
    DocumentChange,
    DocumentKept,
    RepositoryDocumentsApi,
    StoredDocument,
} from "@/repository/repositoryDocuments";
import { type AnalysisOrigins, analysisComponents, splitAnalyses } from "./analyses";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedGraph,
    type ComputedNodeSpec,
    ComputedNodeSpecSchema,
    outputTable,
    parseComputedGraph,
    stableJSON,
} from "./computedSpec";
import { getOp } from "./opRegistry";

/**
 * The project's analyses in its repository (ADR-0033, #811): loaded and validated one by one
 * when the project opens, and saved by splitting the runtime's flat graph back into analyses.
 * Only analyses that changed are written, in one commit.
 */

/** How one stored analysis loaded. Only valid analyses are in the graph. */
export type AnalysisEntry = { id: string; nodes: string[]; label?: string } & (
    | { state: "valid" }
    | { state: "invalid"; reason: string }
    /** Saved by a newer MDV: left alone, never written. */
    | { state: "newer"; schemaVersion: number }
);

export type AnalysisLoad = {
    /** The valid analyses, as one graph for the runtime. */
    graph: ComputedGraph;
    analyses: AnalysisEntry[];
    /** `computed_graph.json` exists but the repository has no analyses: its nodes aren't loaded. */
    legacyNotice: boolean;
};

export type SaveResult = { ok: true; committed: boolean } | ({ ok: false } & CommitFailure);

export type RevertResult =
    | { ok: true; nodes: ComputedNodeSpec[] }
    | { ok: false; kind: "no-valid-version"; message: string }
    | ({ ok: false } & CommitFailure);

/** Opens the repository: undefined if the project has none and `create` is false. */
export type RepositoryAccess = { open(create: boolean): Promise<RepositoryDocumentsApi | undefined> };

/** How a reload went: taken into the runtime, or refused with why. */
export type ReloadResult = { ok: true } | { ok: false; message: string };

/** Puts a reload into the runtime: returns why it can't, or undefined once it has. */
export type ApplyReload = (remove: string[], add: ComputedNodeSpec[]) => string | undefined;

export type AnalysisStoreOptions = {
    /** Whether the project still has a `computed_graph.json` (from before analyses). */
    legacyGraphExists: () => Promise<boolean>;
    /** Settles once the ops are registered: node settings are checked against them. */
    opsReady?: () => Promise<unknown>;
    newId?: () => string;
    now?: () => string;
};

const emptyGraph = (): ComputedGraph => ({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [] });

/**
 * What other analyses use: the node ids and derived tables of those accepted, with the analysis
 * owning each table; and every table any stored analysis writes, with its first writer, so reading
 * another analysis's table is refused even when that analysis is invalid.
 */
type Taken = { nodes: Set<string>; tables: Map<string, string>; writers: Map<string, string> };

type Checked =
    | { state: "valid"; nodes: ComputedNodeSpec[] }
    | { state: "invalid"; reason: string; nodes: string[] }
    | { state: "newer"; schemaVersion: number; nodes: string[] };

/** The node ids that can be read from a body that may not validate. */
function bodyIds(json: unknown): string[] {
    const nodes = z.object({ nodes: z.array(z.unknown()) }).safeParse(json).data?.nodes ?? [];
    return nodes.flatMap((n) => {
        const id = z.object({ id: z.string() }).safeParse(n).data?.id;
        return id === undefined ? [] : [id];
    });
}

/** The summary fields that parse; a summary another MDV wrote may lack some. */
function summaryOf(doc: StoredDocument): Partial<AnalysisSummary> {
    return AnalysisSummarySchema.partial().safeParse(doc.summary).data ?? {};
}

/** Derived tables written by a body's nodes, for bodies that may not validate. */
function tablesOf(body: string): string[] {
    try {
        const parsed = z.object({ nodes: z.array(z.unknown()) }).safeParse(JSON.parse(body));
        if (!parsed.success) return [];
        return parsed.data.nodes.flatMap((n) => {
            const node = ComputedNodeSpecSchema.safeParse(n);
            return node.success ? (outputTable(node.data)?.name ?? []) : [];
        });
    } catch {
        return [];
    }
}

/** Validate one analysis's body on its own, then against what analyses loaded before it use. */
function checkAnalysis(id: string, body: string, taken: Taken): Checked {
    let json: unknown;
    try {
        json = JSON.parse(body);
    } catch {
        return { state: "invalid", reason: "Its saved body isn't JSON", nodes: [] };
    }
    const ids = bodyIds(json);
    const invalid = (reason: string): Checked => ({ state: "invalid", reason, nodes: ids });
    // a newer version is recognised before its nodes are parsed: their layout may have changed
    const parsed = parseComputedGraph(json);
    if (!parsed.ok && parsed.reason === "newer")
        return { state: "newer", schemaVersion: parsed.schemaVersion, nodes: ids };
    if (!parsed.ok) return invalid(parsed.error.message);
    const nodes = parsed.graph.nodes;
    const own = new Set(nodes.map((n) => n.id));
    const ownTables = new Set(nodes.flatMap((n) => outputTable(n)?.name ?? []));
    for (const n of nodes) {
        const op = getOp(n.op);
        const params = op?.params.safeParse(n.params);
        if (params && !params.success) {
            return invalid(`Node "${n.id}" has invalid settings: ${params.error.issues[0]?.message ?? "unknown"}`);
        }
        for (const ref of Object.values(n.inputs)) {
            if (ref.kind === "node" && !own.has(ref.node)) {
                return invalid(`Node "${n.id}" reads "${ref.node}", which isn't in this analysis`);
            }
            if (ref.kind !== "column" && ref.kind !== "columns" && ref.kind !== "rows") continue;
            const writer = taken.writers.get(ref.datasource);
            if (writer !== undefined && writer !== id && !ownTables.has(ref.datasource)) {
                return invalid(`Node "${n.id}" reads table "${ref.datasource}" from analysis ${writer}`);
            }
        }
        if (taken.nodes.has(n.id)) return invalid(`Node "${n.id}" is also in another analysis`);
    }
    for (const t of ownTables) {
        const writer = taken.tables.get(t);
        if (writer !== undefined && writer !== id) return invalid(`Table "${t}" is also written by analysis ${writer}`);
    }
    return { state: "valid", nodes };
}

export class AnalysisStore {
    private repo: RepositoryDocumentsApi | undefined;
    /** The body of every stored analysis as last read or written: what a change expects to replace. */
    private readonly bodies = new Map<string, string>();
    /** Valid analyses: their creation time, and which analysis each node came from. */
    private readonly created = new Map<string, string>();
    private readonly nodeAnalysis = new Map<string, string>();
    private entries: AnalysisEntry[] = [];
    private readonly newId: () => string;
    private readonly now: () => string;
    /** Saves, reloads and reverts run one at a time: each starts from what the last one left. */
    private queue: Promise<unknown> = Promise.resolve();

    constructor(
        private readonly access: RepositoryAccess,
        private readonly options: AnalysisStoreOptions,
    ) {
        this.newId = options.newId ?? (() => crypto.randomUUID());
        this.now = options.now ?? (() => new Date().toISOString());
    }

    /** Read every analysis at the tip, validating each in id order. */
    async load(): Promise<AnalysisLoad> {
        this.bodies.clear();
        this.created.clear();
        this.nodeAnalysis.clear();
        this.entries = [];
        const [repo] = await Promise.all([this.access.open(false), this.options.opsReady?.()]);
        this.repo = repo;
        const documents = this.repo ? (await this.repo.read("analysis")).documents : [];
        const graph = emptyGraph();
        const taken: Taken = { nodes: new Set(), tables: new Map(), writers: new Map() };
        // derived tables by the first analysis whose (parseable) body writes them, for the closure check
        for (const doc of documents) {
            for (const name of tablesOf(doc.body)) if (!taken.writers.has(name)) taken.writers.set(name, doc.id);
        }
        for (const doc of documents) {
            this.bodies.set(doc.id, doc.body);
            const summary = summaryOf(doc);
            let checked = checkAnalysis(doc.id, doc.body, taken);
            if (checked.state === "valid") {
                // together with those already loaded, so the runtime's graph always checks
                const together = parseComputedGraph({ ...graph, nodes: [...graph.nodes, ...checked.nodes] });
                if (!together.ok) {
                    const reason = together.reason === "invalid" ? together.error.message : "Unexpected schema version";
                    checked = { state: "invalid", reason, nodes: checked.nodes.map((n) => n.id) };
                }
            }
            const label = summary.label;
            if (checked.state === "valid") {
                this.adopt(doc.id, checked.nodes, summary.created ?? "");
                graph.nodes.push(...checked.nodes);
                for (const n of checked.nodes) {
                    taken.nodes.add(n.id);
                    const t = outputTable(n)?.name;
                    if (t) taken.tables.set(t, doc.id);
                }
                this.entries.push({ id: doc.id, nodes: checked.nodes.map((n) => n.id), label, state: "valid" });
            } else {
                this.entries.push({ id: doc.id, label, ...checked });
            }
        }
        const legacyNotice = documents.length === 0 && (await this.options.legacyGraphExists());
        return { graph, analyses: [...this.entries], legacyNotice };
    }

    private serial<T>(task: () => Promise<T>): Promise<T> {
        const run = this.queue.then(task, task);
        this.queue = run.catch(() => undefined);
        return run;
    }

    /** Commit the analyses of `graph` that changed since they were loaded or last saved. */
    save(graph: ComputedGraph): Promise<SaveResult> {
        return this.serial(() => this.saveNow(graph));
    }

    /** Whether saving `graph` would write or delete any analysis. */
    hasChanges(graph: ComputedGraph): boolean {
        const origins: AnalysisOrigins = { nodeAnalysis: this.nodeAnalysis, created: this.created };
        const split = splitAnalyses(graph.nodes, origins, () => "");
        if (split.deleted.length) return true;
        return split.analyses.some(
            (a) => stableJSON({ schemaVersion: graph.schemaVersion, nodes: a.nodes }) !== this.bodies.get(a.id),
        );
    }

    private async saveNow(graph: ComputedGraph): Promise<SaveResult> {
        const origins: AnalysisOrigins = { nodeAnalysis: this.nodeAnalysis, created: this.created };
        const unused = () => {
            for (;;) {
                const id = this.newId();
                if (!this.bodies.has(id)) return id;
            }
        };
        const split = splitAnalyses(graph.nodes, origins, unused);
        const changes: DocumentChange[] = [];
        // stored analyses kept as they were: someone else may edit them, but not remove them
        const kept: DocumentKept[] = [];
        const created = new Map<string, string>();
        for (const a of split.analyses) {
            const body = stableJSON({ schemaVersion: graph.schemaVersion, nodes: a.nodes });
            const expected = this.bodies.get(a.id) ?? null;
            if (body === expected) {
                kept.push({ kind: "analysis", id: a.id });
                continue;
            }
            const when = this.created.get(a.id) ?? this.now();
            created.set(a.id, when);
            const summary: AnalysisSummary = {
                schemaVersion: graph.schemaVersion,
                nodes: a.nodes.map((n) => n.id),
                tables: [...new Set(a.nodes.flatMap((n) => outputTable(n)?.name ?? []))],
                created: when,
            };
            changes.push({ kind: "analysis", id: a.id, expected, summary, body });
        }
        for (const id of split.deleted) {
            changes.push({ kind: "analysis", id, expected: this.bodies.get(id) ?? null, delete: true });
        }
        if (changes.length === 0 && kept.length === 0) return { ok: true, committed: false };
        this.repo ??= await this.access.open(changes.length > 0);
        if (!this.repo) {
            if (changes.length === 0) return { ok: true, committed: false };
            return { ok: false, kind: "error", message: "The project repository could not be created" };
        }
        const message = `Save analyses: ${changes.map((c) => c.id).join(", ")}`;
        const result = await this.repo.commit(changes, message, kept);
        if (!result.ok) return result;
        if (changes.length === 0) return { ok: true, committed: false };
        for (const id of split.deleted) this.forget(id);
        for (const a of split.analyses) {
            const change = changes.find((c) => c.id === a.id);
            if (change && "body" in change) this.bodies.set(a.id, change.body);
            this.adopt(a.id, a.nodes, created.get(a.id) ?? this.created.get(a.id) ?? "");
        }
        this.entries = [
            ...this.entries.filter((e) => e.state !== "valid"),
            ...split.analyses.map(
                (a): AnalysisEntry => ({ id: a.id, nodes: a.nodes.map((n) => n.id), state: "valid" }),
            ),
        ];
        return { ok: true, committed: true };
    }

    /**
     * Discard my changes to these analyses and take their stored versions. `graph` is what the
     * runtime holds now; `apply` puts the reload into it, or says why it can't. Only once it has
     * are the stored versions taken as what the next save is made against.
     */
    reload(ids: string[], graph: ComputedGraph, apply: ApplyReload): Promise<ReloadResult> {
        return this.serial(() => this.reloadNow(ids, graph, apply));
    }

    private async reloadNow(ids: string[], graph: ComputedGraph, apply: ApplyReload): Promise<ReloadResult> {
        if (!this.repo) return { ok: true };
        const { documents } = await this.repo.read("analysis");
        const selected = new Set(ids);
        // what to take out: the analyses' nodes, and my unsaved nodes joined to them
        const owned = new Set([...this.nodeAnalysis].filter(([, a]) => selected.has(a)).map(([n]) => n));
        const remove = new Set(owned);
        for (const component of analysisComponents(graph.nodes)) {
            if (!component.some((n) => owned.has(n.id))) continue;
            for (const n of component) if (!this.nodeAnalysis.has(n.id)) remove.add(n.id);
        }
        // the stored versions, checked against everything outside the selection, as a load would
        const taken = this.takenExcept(ids);
        const stored = documents.filter((d) => selected.has(d.id));
        for (const doc of stored) {
            for (const t of tablesOf(doc.body)) if (!taken.writers.has(t)) taken.writers.set(t, doc.id);
        }
        const results = stored.map((doc) => {
            const checked = checkAnalysis(doc.id, doc.body, taken);
            if (checked.state === "valid") {
                for (const n of checked.nodes) {
                    taken.nodes.add(n.id);
                    const t = outputTable(n)?.name;
                    if (t) taken.tables.set(t, doc.id);
                }
            }
            return { doc, checked };
        });
        const add = results.flatMap(({ checked }) => (checked.state === "valid" ? checked.nodes : []));
        const refused = apply([...remove], add);
        if (refused !== undefined) return { ok: false, message: refused };

        for (const id of ids) this.forget(id);
        this.entries = this.entries.filter((e) => !selected.has(e.id));
        for (const { doc, checked } of results) {
            const summary = summaryOf(doc);
            this.bodies.set(doc.id, doc.body);
            if (checked.state === "valid") {
                this.adopt(doc.id, checked.nodes, summary.created ?? "");
                this.entries.push({
                    id: doc.id,
                    nodes: checked.nodes.map((n) => n.id),
                    label: summary.label,
                    state: "valid",
                });
            } else {
                this.entries.push({ id: doc.id, label: summary.label, ...checked });
            }
        }
        this.entries.sort((a, b) => (a.id < b.id ? -1 : a.id > b.id ? 1 : 0));
        return { ok: true };
    }

    /**
     * Revert an invalid analysis to its last version that validates now, as a new commit.
     * History is never rewritten.
     */
    revert(id: string): Promise<RevertResult> {
        return this.serial(() => this.revertNow(id));
    }

    private async revertNow(id: string): Promise<RevertResult> {
        const repo = this.repo;
        const expected = this.bodies.get(id);
        if (!repo || expected === undefined) {
            return { ok: false, kind: "no-valid-version", message: `No stored analysis ${id}` };
        }
        const taken = this.takenExcept([id]);
        let found: StoredDocument | undefined;
        let seen = false;
        for (const snapshot of await repo.history()) {
            const doc = await repo.readAt(snapshot, "analysis", id);
            if (!doc) {
                if (seen) break; // before it was created
                continue;
            }
            seen = true;
            if (checkAnalysis(id, doc.body, taken).state === "valid") {
                found = doc;
                break;
            }
        }
        if (!found)
            return { ok: false, kind: "no-valid-version", message: "No earlier version of this analysis is valid" };
        const checked = checkAnalysis(id, found.body, taken);
        if (checked.state !== "valid") return { ok: false, kind: "no-valid-version", message: "Unexpected" };
        const result = await repo.commit(
            [{ kind: "analysis", id, expected, summary: found.summary, body: found.body }],
            `Revert analysis ${id} to its last valid version`,
        );
        if (!result.ok) return result;
        this.bodies.set(id, found.body);
        this.adopt(id, checked.nodes, summaryOf(found).created ?? "");
        this.entries = this.entries.map((e) =>
            e.id === id ? { id, label: e.label, nodes: checked.nodes.map((n) => n.id), state: "valid" } : e,
        );
        return { ok: true, nodes: checked.nodes };
    }

    /** How each stored analysis stands now. */
    analyses(): AnalysisEntry[] {
        return [...this.entries];
    }

    private adopt(id: string, nodes: ComputedNodeSpec[], created: string) {
        this.created.set(id, created);
        for (const n of nodes) this.nodeAnalysis.set(n.id, id);
    }

    private forget(id: string) {
        this.bodies.delete(id);
        this.created.delete(id);
        for (const [n, a] of [...this.nodeAnalysis]) if (a === id) this.nodeAnalysis.delete(n);
    }

    /** What the analyses other than `ids` use: as `load` builds it, from what is held now. */
    private takenExcept(ids: readonly string[]): Taken {
        const taken: Taken = { nodes: new Set(), tables: new Map(), writers: new Map() };
        for (const e of this.entries) {
            if (ids.includes(e.id) || e.state !== "valid") continue;
            for (const n of e.nodes) taken.nodes.add(n);
        }
        for (const [analysis, body] of this.bodies) {
            if (ids.includes(analysis)) continue;
            for (const t of tablesOf(body)) {
                if (!taken.writers.has(t)) taken.writers.set(t, analysis);
                if (this.created.has(analysis)) taken.tables.set(t, analysis);
            }
        }
        return taken;
    }
}
