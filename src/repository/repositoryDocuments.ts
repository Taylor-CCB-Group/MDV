import { Repository, type Session, Storage } from "@earthmover/icechunk/web/init";
import { type DocumentKind, documentKinds } from "./documentKinds";
import { createProxyStorageBackend, repositoryExists, UNCONFIRMED_WRITE } from "./proxyStorage";

/**
 * The project's repository as a store of documents (ADR-0033): each document is one group,
 * `<kind prefix>/<id>`, with its summary as the group's attributes and its body (UTF-8 JSON) as a
 * one-dimensional `uint8` array `body` in a single chunk. Every commit rewrites every group's
 * attributes, so only the small summary goes there (#781).
 *
 * This runs wherever Icechunk does: in the app, the repository Worker; in tests, the test itself.
 * The caller initialises the WASM first. Everything it takes and returns can be posted to a Worker.
 */

const BRANCH = "main";

export type StoredDocument = { kind: DocumentKind; id: string; summary: unknown; body: string };

/**
 * A write or a delete of one document. `expected` is the body the change was made against, or
 * null for a new document: if the tip holds anything else, someone else changed it, and the
 * commit is refused as a conflict instead of overwriting their version.
 */
export type DocumentChange = { kind: DocumentKind; id: string; expected: string | null } & (
    | { summary: unknown; body: string }
    | { delete: true }
);

/** Why a commit didn't land. */
export type CommitFailure =
    /** Someone else changed or removed one of the same documents, or made one that clashes. */
    | { kind: "conflict"; documents: string[]; reason: string }
    /** Icechunk refused the commit's time: the browser's clock is off by `minutes` (server minus local), if known. */
    | { kind: "clock-skew"; minutes?: number; message: string }
    /** The update of `repo` lost its response, and re-reading it failed too: it may have landed. */
    | { kind: "unconfirmed"; message: string }
    | { kind: "error"; message: string };

/** A document a commit relies on without changing: it must still exist. */
export type DocumentKept = { kind: DocumentKind; id: string };

/** A landed commit: its snapshot, or none when it only checked documents and wrote nothing. */
export type CommitResult = { ok: true; snapshot?: string } | ({ ok: false } & CommitFailure);

/** What the main thread calls, directly in tests or through the repository Worker in the app. */
export interface RepositoryDocumentsApi {
    /** Every document of `kind` at the tip of the branch, and the snapshot they were read at. */
    read(kind: DocumentKind): Promise<{ snapshot: string; documents: StoredDocument[] }>;
    /** Snapshot ids of the branch, newest first. */
    history(): Promise<string[]>;
    /** One document as it was at `snapshot`, if it existed then. */
    readAt(snapshot: string, kind: DocumentKind, id: string): Promise<StoredDocument | undefined>;
    /**
     * Apply `changes` as one commit on the tip of the branch, if each changed document still holds
     * the body it `expected`. If the tip moves under the commit, it starts over on the new tip.
     */
    /** Write `changes`, as long as each holds the body it expects and every `kept` document still exists. */
    commit(changes: DocumentChange[], message: string, kept?: DocumentKept[]): Promise<CommitResult>;
}

const encoder = new TextEncoder();
const decoder = new TextDecoder();
/** The binding declares `Buffer` (its Node build); the browser build takes any `Uint8Array`. */
const asBuffer = (data: Uint8Array): Buffer => data as unknown as Buffer;
const bytes = (value: unknown) => asBuffer(encoder.encode(JSON.stringify(value)));

const groupMeta = (attributes: unknown) => bytes({ zarr_format: 3, node_type: "group", attributes });

function bodyMeta(length: number) {
    return bytes({
        zarr_format: 3,
        node_type: "array",
        shape: [length],
        data_type: "uint8",
        chunk_grid: { name: "regular", configuration: { chunk_shape: [Math.max(length, 1)] } },
        chunk_key_encoding: { name: "default", configuration: { separator: "/" } },
        fill_value: 0,
        codecs: [{ name: "bytes" }],
        attributes: {},
    });
}

const groupPath = (kind: DocumentKind, id: string) => `${documentKinds[kind].prefix}/${id}`;
const chunkKey = (kind: DocumentKind, id: string) => `${groupPath(kind, id)}/body/c/0`;

type Store = Session["store"];

async function readDocument(store: Store, kind: DocumentKind, id: string): Promise<StoredDocument | undefined> {
    const meta = await store.get(`${groupPath(kind, id)}/zarr.json`);
    if (!meta) return undefined;
    const chunk = await store.get(chunkKey(kind, id));
    const summary = JSON.parse(decoder.decode(meta)).attributes;
    return { kind, id, summary, body: chunk ? decoder.decode(chunk) : "" };
}

async function documentIds(store: Store, kind: DocumentKind): Promise<string[]> {
    const prefix = documentKinds[kind].prefix;
    if (!(await store.exists(`${prefix}/zarr.json`))) return [];
    return (await store.listDir(prefix)).filter((name) => name !== "zarr.json").sort();
}

async function readAll(store: Store, kind: DocumentKind): Promise<StoredDocument[]> {
    const found: StoredDocument[] = [];
    for (const id of await documentIds(store, kind)) {
        const doc = await readDocument(store, kind, id);
        if (doc) found.push(doc);
    }
    return found;
}

async function writeDocument(store: Store, change: DocumentChange) {
    const prefix = documentKinds[change.kind].prefix;
    const path = groupPath(change.kind, change.id);
    if ("delete" in change) {
        await store.deleteDir(path);
        return;
    }
    if (!(await store.exists(`${prefix}/zarr.json`))) await store.set(`${prefix}/zarr.json`, groupMeta({}));
    const body = encoder.encode(change.body);
    await store.set(`${path}/zarr.json`, groupMeta(change.summary));
    await store.set(`${path}/body/zarr.json`, bodyMeta(body.length));
    await store.set(chunkKey(change.kind, change.id), asBuffer(body));
}

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));
/** Another commit moved the branch between this session starting and committing: start over. */
const isBranchMoved = (m: string) =>
    /branch update conflict|updated after this session started|not on latest|rebase/i.test(m);
const isClockRefusal = (m: string) => /timestamp is invalid|clock/i.test(m);

/** How many times a commit starts over on a tip that moved under it before it gives up. */
const MAX_ATTEMPTS = 8;

export class RepositoryDocuments implements RepositoryDocumentsApi {
    constructor(
        private readonly repo: Repository,
        /** Server time minus local time, in ms, from the latest response; undefined if not seen. */
        private readonly clockOffset: () => number | undefined = () => undefined,
    ) {}

    async read(kind: DocumentKind) {
        const session = await this.repo.readonlySession({ branch: BRANCH });
        return { snapshot: session.snapshotId, documents: await readAll(session.store, kind) };
    }

    async history() {
        return (await this.repo.ancestry({ branch: BRANCH })).map((s) => s.id);
    }

    async readAt(snapshot: string, kind: DocumentKind, id: string) {
        const session = await this.repo.readonlySession({ snapshotId: snapshot });
        return readDocument(session.store, kind, id);
    }

    async commit(changes: DocumentChange[], commitMessage: string, kept: DocumentKept[] = []): Promise<CommitResult> {
        for (let attempt = 0; attempt < MAX_ATTEMPTS; attempt++) {
            const session = await this.repo.writableSession(BRANCH);
            const changed: string[] = [];
            for (const c of changes) {
                const current = await readDocument(session.store, c.kind, c.id);
                if ((current?.body ?? null) !== c.expected) changed.push(c.id);
            }
            const removed: string[] = [];
            for (const k of kept) if (!(await readDocument(session.store, k.kind, k.id))) removed.push(k.id);
            if (changed.length || removed.length) {
                const reasons = [
                    changed.length ? `Changed by someone else since it was loaded: ${changed.join(", ")}` : "",
                    removed.length ? `Removed by someone else: ${removed.join(", ")}` : "",
                ];
                return {
                    ok: false,
                    kind: "conflict",
                    documents: [...changed, ...removed],
                    reason: reasons.filter(Boolean).join("; "),
                };
            }
            if (changes.length === 0) return { ok: true };
            for (const c of changes) await writeDocument(session.store, c);
            for (const kind of new Set(changes.map((c) => c.kind))) {
                const clash = documentKinds[kind].clash(await readAll(session.store, kind));
                if (clash) return { ok: false, kind: "conflict", ...clash };
            }
            try {
                return { ok: true, snapshot: await session.commit(commitMessage) };
            } catch (e) {
                const m = message(e);
                if (isBranchMoved(m)) continue;
                return this.failure(m);
            }
        }
        return {
            ok: false,
            kind: "error",
            message: `The repository kept changing; gave up after ${MAX_ATTEMPTS} attempts`,
        };
    }

    private failure(m: string): CommitResult {
        if (m.includes(UNCONFIRMED_WRITE)) return { ok: false, kind: "unconfirmed", message: m };
        if (isClockRefusal(m)) {
            const offset = this.clockOffset();
            const minutes = offset === undefined ? undefined : Math.round(offset / 60_000);
            return { ok: false, kind: "clock-skew", minutes, message: m };
        }
        return { ok: false, kind: "error", message: m };
    }
}

/**
 * The project's repository at `baseUrl` (its proxy), or undefined if it has none and `create` is
 * false. Creating is safe when two browsers do it at once: the proxy creates `repo` only if absent.
 */
export async function openRepositoryDocuments(
    baseUrl: string,
    options: { fetch?: typeof fetch; create: boolean },
): Promise<RepositoryDocuments | undefined> {
    const fetchFn = options.fetch ?? ((input, init) => fetch(input, init));
    if (!options.create && !(await repositoryExists(baseUrl, fetchFn))) return undefined;
    let offset: number | undefined;
    const storage = Storage.newCustom(
        createProxyStorageBackend(baseUrl, {
            fetch: fetchFn,
            onServerDate: (date) => {
                offset = date.getTime() - Date.now();
            },
        }),
    );
    const repo = options.create ? await Repository.openOrCreate(storage) : await Repository.open(storage);
    return new RepositoryDocuments(repo, () => offset);
}
