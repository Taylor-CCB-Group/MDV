/**
 * Icechunk custom storage over the MDV server's repository proxy (ADR-0033).
 *
 * `Storage.newCustom(createProxyStorageBackend(url))` gives a `@earthmover/icechunk`
 * repository whose objects live in the project's repository folder. The server keeps the
 * one guarantee Icechunk needs from storage: the conditional update of `repo` is atomic.
 * This side maps Icechunk's preconditions onto HTTP and recovers from lost responses,
 * which custom storage otherwise doesn't get.
 *
 * It imports nothing at runtime, so it works with either build of the package, and the
 * Node race test (`scripts/icechunk-race`) runs it unchanged.
 */
import type {
    Storage,
    StorageCopyObjectArgs,
    StorageDeleteBatchArgs,
    StorageDeleteObjectsResult,
    StorageGetModifiedResult,
    StorageGetObjectConditionalArgs,
    StorageGetObjectRangeArgs,
    StorageGetObjectResponse,
    StorageListInfo,
    StoragePutObjectArgs,
    StorageVersionedUpdateResult,
    StorageVersionInfo,
} from "@earthmover/icechunk";

/** The one object Icechunk updates conditionally. */
const REPO_KEY = "repo";
/** Where each `repo` update first backs up the `repo` it replaces. */
const BACKUP_PREFIX = "overwritten";
/** How many of the newest backups lost-response recovery looks through. */
const RECOVERY_BACKUPS = 16;

type CustomBackend = Parameters<typeof Storage.newCustom>[0];
type Bytes = Uint8Array<ArrayBuffer>;

/*
 * What the binding actually passes and accepts. Its declared types describe the Node build: they
 * omit the leading error argument every callback receives (see the package's
 * fetch-storage-backend.mjs), and say `Buffer` where any `Uint8Array` works.
 */
type ObjectResponse = Omit<StorageGetObjectResponse, "data"> & { data: Uint8Array };
type ModifiedResult = Omit<StorageGetModifiedResult, "data"> & { data?: Uint8Array };
type PutObjectArgs = Omit<StoragePutObjectArgs, "data"> & { data: Uint8Array };
export type ProxyBackend = {
    canWrite: () => Promise<boolean>;
    getObjectRange: (err: unknown, args: StorageGetObjectRangeArgs) => Promise<ObjectResponse>;
    getObjectConditional: (err: unknown, args: StorageGetObjectConditionalArgs) => Promise<ModifiedResult>;
    putObject: (err: unknown, args: PutObjectArgs) => Promise<StorageVersionedUpdateResult>;
    copyObject: (err: unknown, args: StorageCopyObjectArgs) => Promise<StorageVersionedUpdateResult>;
    listObjects: (err: unknown, prefix: string) => Promise<StorageListInfo[]>;
    deleteBatch: (err: unknown, args: StorageDeleteBatchArgs) => Promise<StorageDeleteObjectsResult>;
    getObjectLastModified: (err: unknown, path: string) => Promise<Date>;
};

export type ProxyStorageOptions = {
    /** Replaces the global `fetch`, e.g. to add credentials or for tests. */
    fetch?: typeof fetch;
    /** Called with the server's `Date` from each response, so a refused commit can say how far off the clock is. */
    onServerDate?: (date: Date) => void;
};

/**
 * In the message of an error thrown when a `repo` update lost its response and the re-read that
 * would decide its outcome failed too: the commit may or may not have landed.
 */
export const UNCONFIRMED_WRITE = "RepositoryWriteUnconfirmed";

type ListedObject = { id: string; modified: number; size: number };

function isListedObject(value: unknown): value is ListedObject {
    if (typeof value !== "object" || value === null) return false;
    const o: Record<string, unknown> = { ...value };
    return typeof o.id === "string" && typeof o.modified === "number" && typeof o.size === "number";
}

/** The `objects` of a list response, or an error if the body isn't one. */
function listedObjects(body: unknown, url: string): ListedObject[] {
    const objects = typeof body === "object" && body !== null && "objects" in body ? body.objects : undefined;
    if (!Array.isArray(objects) || !objects.every(isListedObject)) {
        throw new Error(`Unexpected list response from ${url}`);
    }
    return objects;
}

const notOnLatest: StorageVersionedUpdateResult = { kind: "not_on_latest_version" };

/** The proxy's ETag for some bytes: `"sha256-<hex>"`, as the server computes it. */
export async function contentEtag(data: Bytes): Promise<string> {
    const digest = await crypto.subtle.digest("SHA-256", data);
    const hex = Array.from(new Uint8Array(digest), (b) => b.toString(16).padStart(2, "0")).join("");
    return `"sha256-${hex}"`;
}

/**
 * Preconditions arrive in three shapes, which mean different things:
 * `undefined` overwrites, `{}` creates only if absent, `{etag}` replaces only if it matches.
 */
function preconditionHeaders(previousVersion: StorageVersionInfo | undefined): Record<string, string> {
    if (previousVersion === undefined) return {};
    if (previousVersion.etag) return { "If-Match": previousVersion.etag };
    if (previousVersion.generation) {
        throw new Error("The repository proxy compares ETags, not generations");
    }
    return { "If-None-Match": "*" };
}

/**
 * The callbacks for `Storage.newCustom`, talking to the repository proxy at `baseUrl`
 * (for example `/project/<id>/repository`).
 */
export function createProxyStorageBackend(baseUrl: string, options: ProxyStorageOptions = {}): CustomBackend {
    // The one place the declared types and the real calling convention meet (see ProxyBackend).
    return createProxyBackend(baseUrl, options) as unknown as CustomBackend;
}

/** The same callbacks, typed as the binding actually calls them. */
export function createProxyBackend(baseUrl: string, options: ProxyStorageOptions = {}): ProxyBackend {
    const base = baseUrl.replace(/\/+$/, "");
    const rawFetch = options.fetch ?? ((input, init) => fetch(input, init));
    const { onServerDate } = options;
    const doFetch: typeof fetch = onServerDate
        ? async (input, init) => {
              const response = await rawFetch(input, init);
              const date = response.headers.get("date");
              if (date) onServerDate(new Date(date));
              return response;
          }
        : rawFetch;
    const urlOf = (path: string) => `${base}/${path}`;

    async function failed(response: Response, url: string): Promise<never> {
        if (response.status === 404) {
            // The binding recognises a missing object by this word in the message.
            throw new Error(`ObjectNotFound: ${url}`);
        }
        const body = await response.text().catch(() => "");
        throw new Error(`HTTP ${response.status} from ${url}: ${body}`);
    }

    function updated(response: Response): StorageVersionedUpdateResult {
        return { kind: "updated", newVersion: { etag: response.headers.get("etag") ?? undefined } };
    }

    async function list(prefix: string): Promise<ListedObject[]> {
        const url = `${base}?prefix=${encodeURIComponent(prefix.replace(/\/+$/, ""))}`;
        const response = await doFetch(url, { cache: "no-store" });
        if (!response.ok) return failed(response, url);
        return listedObjects(await response.json(), url);
    }

    /**
     * A `repo` write whose response was lost may or may not have landed. Re-read `repo`: if it
     * holds exactly the bytes we sent, our write won. If another commit has replaced it since,
     * that commit first backed up the `repo` it replaced, so look for our bytes among the newest
     * backups. Anything else is reported as a failed precondition, so Icechunk re-reads `repo`
     * and either retries or reports a conflict. A conditional write is never retried blindly.
     */
    async function recoverRepoPut(sent: Bytes, cause: unknown): Promise<StorageVersionedUpdateResult> {
        let response: Response;
        try {
            response = await doFetch(urlOf(REPO_KEY), { cache: "no-store" });
        } catch {
            throw new Error(`${UNCONFIRMED_WRITE}: ${cause instanceof Error ? cause.message : String(cause)}`);
        }
        if (!response.ok) return notOnLatest;
        const expected = await contentEtag(sent);
        const landed: StorageVersionedUpdateResult = { kind: "updated", newVersion: { etag: expected } };
        if (response.headers.get("etag") === expected) return landed;
        return (await isBackedUp(expected)) ? landed : notOnLatest;
    }

    /** Whether one of the newest `repo` backups holds the bytes with this ETag. */
    async function isBackedUp(etag: string): Promise<boolean> {
        const newest = (await list(BACKUP_PREFIX)).sort((a, b) => b.modified - a.modified).slice(0, RECOVERY_BACKUPS);
        for (const backup of newest) {
            const response = await doFetch(urlOf(`${BACKUP_PREFIX}/${backup.id}`), { cache: "no-store" });
            if (!response.ok) continue;
            if ((await contentEtag(new Uint8Array(await response.arrayBuffer()))) === etag) return true;
        }
        return false;
    }

    const backend: ProxyBackend = {
        canWrite: async () => true,

        getObjectRange: async (
            _err: unknown,
            { path, rangeStart, rangeEnd }: StorageGetObjectRangeArgs,
        ): Promise<ObjectResponse> => {
            const url = urlOf(path);
            const headers: Record<string, string> = {};
            if (rangeStart != null && rangeEnd != null) {
                headers.Range = `bytes=${rangeStart}-${rangeEnd - 1}`;
            } else if (rangeStart != null) {
                headers.Range = `bytes=${rangeStart}-`;
            }
            const response = await doFetch(url, { headers, cache: "no-store" });
            if (!response.ok) return failed(response, url);
            const data = new Uint8Array(await response.arrayBuffer());
            return {
                data,
                version: { etag: response.headers.get("etag") ?? undefined },
            };
        },

        getObjectConditional: async (
            _err: unknown,
            { path, previousVersion }: StorageGetObjectConditionalArgs,
        ): Promise<ModifiedResult> => {
            const url = urlOf(path);
            const headers: Record<string, string> = {};
            if (previousVersion?.etag) headers["If-None-Match"] = previousVersion.etag;
            const response = await doFetch(url, { headers, cache: "no-store" });
            if (response.status === 304) return { kind: "on_latest_version" };
            if (!response.ok) return failed(response, url);
            const data = new Uint8Array(await response.arrayBuffer());
            return {
                kind: "modified",
                data,
                newVersion: { etag: response.headers.get("etag") ?? undefined },
            };
        },

        putObject: async (
            _err: unknown,
            { path, data, contentType, previousVersion }: PutObjectArgs,
        ): Promise<StorageVersionedUpdateResult> => {
            const url = urlOf(path);
            const body = new Uint8Array(data);
            const headers: Record<string, string> = {
                "Content-Type": contentType ?? "application/octet-stream",
                ...preconditionHeaders(previousVersion),
            };
            let response: Response;
            try {
                response = await doFetch(url, { method: "PUT", headers, body });
            } catch (e) {
                if (path === REPO_KEY && previousVersion !== undefined) return recoverRepoPut(body, e);
                throw e;
            }
            if (response.status === 412) return notOnLatest;
            if (!response.ok) return failed(response, url);
            return updated(response);
        },

        copyObject: async (
            _err: unknown,
            { from, to, version }: StorageCopyObjectArgs,
        ): Promise<StorageVersionedUpdateResult> => {
            const url = urlOf(to);
            const headers: Record<string, string> = { "X-Copy-Source": from };
            if (version?.etag) headers["X-Copy-Source-If-Match"] = version.etag;
            let response: Response;
            try {
                response = await doFetch(url, { method: "PUT", headers });
            } catch (e) {
                // Copies always go to a fresh name, so the destination existing means it landed.
                const check = await doFetch(url, { method: "HEAD", cache: "no-store" }).catch(() => {
                    throw e;
                });
                return check.ok ? { kind: "updated" } : notOnLatest;
            }
            if (response.status === 412) return notOnLatest;
            if (!response.ok) return failed(response, url);
            return updated(response);
        },

        listObjects: async (_err: unknown, prefix: string): Promise<StorageListInfo[]> => {
            return (await list(prefix)).map((o) => ({
                id: o.id,
                createdAt: new Date(o.modified * 1000),
                sizeBytes: o.size,
            }));
        },

        deleteBatch: async (_err: unknown, { prefix, batch }: StorageDeleteBatchArgs) => {
            let deletedObjects = 0;
            let deletedBytes = 0;
            for (const item of batch) {
                const key = prefix ? `${prefix.replace(/\/+$/, "")}/${item.id}` : item.id;
                const url = urlOf(key);
                const response = await doFetch(url, { method: "DELETE" });
                if (!response.ok) return failed(response, url);
                deletedObjects += 1;
                deletedBytes += item.size;
            }
            return { deletedObjects, deletedBytes };
        },

        getObjectLastModified: async (_err: unknown, path: string): Promise<Date> => {
            const url = urlOf(path);
            const response = await doFetch(url, { method: "HEAD", cache: "no-store" });
            if (!response.ok) return failed(response, url);
            const lastModified = response.headers.get("last-modified");
            if (!lastModified) throw new Error(`No Last-Modified header from ${url}`);
            return new Date(lastModified);
        },
    };
    return backend;
}

/** Whether the project has a repository: one `repo` request, without loading Icechunk. */
export async function repositoryExists(baseUrl: string, fetchFn: typeof fetch = fetch): Promise<boolean> {
    const response = await fetchFn(`${baseUrl.replace(/\/+$/, "")}/repo`, { method: "HEAD", cache: "no-store" });
    if (response.status === 404) return false;
    if (!response.ok) throw new Error(`HTTP ${response.status} checking the project repository`);
    return true;
}
