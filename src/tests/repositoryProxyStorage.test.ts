import { describe, expect, test } from "vitest";
import { contentEtag, createProxyBackend } from "@/repository/proxyStorage";

type Stored = { data: Uint8Array<ArrayBuffer>; modified: number };

/**
 * An in-memory repository proxy. `onRepoPut` runs after a `repo` PUT is stored (or instead of
 * storing it, if it returns "lost"), so a test can drop the response or let another writer in.
 */
function fakeProxy(onRepoPut: (objects: Map<string, Stored>, sent: Uint8Array<ArrayBuffer>) => "stored" | "lost") {
    const objects = new Map<string, Stored>();
    let clock = 0;
    const fetchFn: typeof fetch = async (input, init) => {
        const url = new URL(String(input), "http://proxy.test");
        const key = url.pathname.replace(/^\/repository\/?/, "");
        const method = init?.method ?? "GET";
        if (method === "PUT") {
            const sent = new Uint8Array(await new Response(init?.body).arrayBuffer());
            if (key === "repo") {
                const outcome = onRepoPut(objects, sent);
                if (outcome === "lost") throw new TypeError("fetch failed");
            }
            objects.set(key, { data: sent, modified: ++clock });
            return new Response(null, { status: 200, headers: { etag: await contentEtag(sent) } });
        }
        if (key === "") {
            const prefix = `${url.searchParams.get("prefix")}/`;
            const listed = [...objects]
                .filter(([k]) => k.startsWith(prefix))
                .map(([k, o]) => ({ id: k.slice(prefix.length), modified: o.modified, size: o.data.length }));
            return Response.json({ objects: listed });
        }
        const object = objects.get(key);
        if (!object) return new Response(null, { status: 404 });
        return new Response(object.data, { headers: { etag: await contentEtag(object.data) } });
    };
    return { objects, backend: createProxyBackend("/repository", { fetch: fetchFn }), tick: () => ++clock };
}

const bytes = (text: string) => new TextEncoder().encode(text);

function putRepo(backend: ReturnType<typeof createProxyBackend>, data: Uint8Array<ArrayBuffer>) {
    return backend.putObject(null, { path: "repo", data, metadata: [], previousVersion: { etag: '"sha256-old"' } });
}

describe("recovering a repo write whose response was lost", () => {
    test("reports success when repo still holds the write", async () => {
        const { backend } = fakeProxy((objects, sent) => {
            objects.set("repo", { data: sent, modified: 1 });
            return "lost";
        });
        const ours = bytes("repo from A");
        expect(await putRepo(backend, ours)).toEqual({
            kind: "updated",
            newVersion: { etag: await contentEtag(ours) },
        });
    });

    test("reports success when another commit has since replaced repo and backed up the write", async () => {
        const fake = fakeProxy((objects, sent) => {
            // A's write lands; B then backs it up and replaces it, before A re-reads repo.
            objects.set("overwritten/repo.0002.B", { data: sent, modified: fake.tick() });
            objects.set("repo", { data: bytes("repo from B"), modified: fake.tick() });
            return "lost";
        });
        fake.objects.set("overwritten/repo.0001.older", { data: bytes("an older repo"), modified: fake.tick() });
        const ours = bytes("repo from A");
        expect(await putRepo(fake.backend, ours)).toEqual({
            kind: "updated",
            newVersion: { etag: await contentEtag(ours) },
        });
    });

    test("reports a failed precondition when the write never landed", async () => {
        const fake = fakeProxy(() => "lost");
        fake.objects.set("repo", { data: bytes("repo from B"), modified: fake.tick() });
        fake.objects.set("overwritten/repo.0001.older", { data: bytes("an older repo"), modified: fake.tick() });
        expect(await putRepo(fake.backend, bytes("repo from A"))).toEqual({ kind: "not_on_latest_version" });
    });
});
