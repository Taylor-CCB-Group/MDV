import { createHash } from "node:crypto";

/**
 * An in-memory stand-in for the repository proxy (ADR-0033), answering `fetch` the way the
 * server does: content-hash ETags on `repo`, `If-None-Match: *` and `If-Match` on PUT, copies
 * conditional on the source, a JSON listing, `Last-Modified` on HEAD and `Date` on everything.
 * The race test (`scripts/icechunk-race`) checks the same adapter against the real server.
 *
 * Tests can skew its clock, and drop the response to the next `repo` update after storing it
 * (optionally failing the re-read that follows).
 */
export type FakeProxy = {
    fetch: typeof fetch;
    /** The server's clock, as an offset from the test's, in ms. */
    skewMs: number;
    /**
     * Store the next `repo` update, then fail its response as a network error. With `failReread`,
     * the GET of `repo` that follows fails too, so the client can't tell whether it landed.
     */
    dropNextRepoResponse(options?: { failReread?: boolean }): void;
    /** Keys currently stored. */
    keys(): string[];
};

type Stored = { data: Uint8Array; modified: number };

const etagOf = (data: Uint8Array) => `"sha256-${createHash("sha256").update(data).digest("hex")}"`;
const networkError = () => new TypeError("Failed to fetch");

export function fakeProxy(base: string): FakeProxy {
    const objects = new Map<string, Stored>();
    let dropRepoResponse = false;
    let failRepoRead = false;
    const proxy: FakeProxy = {
        skewMs: 0,
        dropNextRepoResponse: (options) => {
            dropRepoResponse = true;
            failRepoRead = options?.failReread ?? false;
        },
        keys: () => [...objects.keys()].sort(),
        fetch: async (input, init) => {
            const url = new URL(String(input), "http://fake");
            const method = (init?.method ?? "GET").toUpperCase();
            const headers = new Headers(init?.headers);
            const now = Date.now() + proxy.skewMs;
            const respond = (status: number, body?: BodyInit | null, extra: Record<string, string> = {}) =>
                new Response(status === 204 || status === 304 ? null : (body ?? null), {
                    status,
                    headers: { Date: new Date(now).toUTCString(), ...extra },
                });
            const path = url.pathname;
            if (path === base) {
                const prefix = url.searchParams.get("prefix") ?? "";
                const listed = [...objects.entries()]
                    .filter(([k]) => prefix === "" || k.startsWith(`${prefix}/`))
                    .map(([k, o]) => ({
                        id: prefix ? k.slice(prefix.length + 1) : k,
                        modified: o.modified / 1000,
                        size: o.data.length,
                    }));
                return respond(200, JSON.stringify({ objects: listed }), { "Content-Type": "application/json" });
            }
            if (!path.startsWith(`${base}/`)) return respond(404);
            const key = path.slice(base.length + 1);
            const current = objects.get(key);
            const meta = (o: Stored) => ({ ETag: etagOf(o.data), "Last-Modified": new Date(o.modified).toUTCString() });

            if (method === "GET" || method === "HEAD") {
                if (key === "repo" && method === "GET" && failRepoRead && !dropRepoResponse) {
                    failRepoRead = false;
                    throw networkError();
                }
                if (!current) return respond(404, "no such object");
                if (key === "repo" && headers.get("If-None-Match") === etagOf(current.data)) {
                    return respond(304, null, meta(current));
                }
                let data = current.data;
                const range = headers.get("Range")?.match(/^bytes=(\d+)-(\d*)$/);
                if (range) {
                    const start = Number(range[1]);
                    const end = range[2] ? Number(range[2]) + 1 : data.length;
                    data = data.slice(start, end);
                }
                return respond(range ? 206 : 200, method === "HEAD" ? null : new Uint8Array(data), {
                    ...meta(current),
                    "Cache-Control": "no-store",
                });
            }
            if (method === "DELETE") {
                if (key === "repo") return respond(403);
                objects.delete(key);
                return respond(204);
            }
            if (method !== "PUT") return respond(405);

            const copySource = headers.get("X-Copy-Source");
            if (copySource) {
                const source = objects.get(copySource);
                if (!source) return respond(404);
                const ifMatch = headers.get("X-Copy-Source-If-Match");
                if (ifMatch && ifMatch !== etagOf(source.data)) return respond(412);
                if (current) return respond(412);
                const copy = { data: source.data, modified: now };
                objects.set(key, copy);
                return respond(201, null, { ETag: etagOf(copy.data) });
            }
            const data = new Uint8Array(await new Response(init?.body ?? null).arrayBuffer());
            // check and swap with no await between them, as the server does under its lock
            const latest = objects.get(key);
            const ifNoneMatch = headers.get("If-None-Match");
            const ifMatch = headers.get("If-Match");
            if (ifNoneMatch === "*" && latest) return respond(412);
            if (ifMatch && (!latest || ifMatch !== etagOf(latest.data))) return respond(412);
            if (key === "repo" && !ifNoneMatch && !ifMatch) return respond(428);
            objects.set(key, { data, modified: now });
            if (key === "repo" && dropRepoResponse && latest) {
                dropRepoResponse = false;
                throw networkError();
            }
            return respond(200, null, { ETag: etagOf(data) });
        },
    };
    return proxy;
}
