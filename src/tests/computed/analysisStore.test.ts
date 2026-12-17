// @vitest-environment node
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { initSync } from "@earthmover/icechunk/web/init";
import { beforeAll, describe, expect, test } from "vitest";
import { z } from "zod";
import { AnalysisStore } from "@/computed/analysisStore";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedGraph,
    type ComputedNodeSpec,
    type InputRef,
} from "@/computed/computedSpec";
import { forkComputedLayers } from "@/computed/forkNodes";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { registerOps } from "@/computed/opRegistry";
import { openRepositoryDocuments } from "@/repository/repositoryDocuments";
import { type FakeProxy, fakeProxy } from "../repository/fakeProxy";
import { testOp } from "./testOp";

const BASE = "/project/p/repository";

beforeAll(() => {
    const require = createRequire(import.meta.url);
    initSync({ module: readFileSync(require.resolve("@earthmover/icechunk/web/icechunk_js_bg.wasm")) });
    registerOps(
        testOp({
            name: "storeTest",
            version: 1,
            params: z.object({ n: z.number() }),
            run: { main: async (_ctx, _inputs, p) => p.n },
        }),
    );
});

/** A node that makes derived table `table` (or a value), reading `from` through a `node` edge. */
function node(id: string, opts: { from?: string; table?: string; n?: unknown } = {}): ComputedNodeSpec {
    const inputs: Record<string, InputRef> = opts.from ? { in: { kind: "node", node: opts.from } } : {};
    return {
        id,
        op: "storeTest",
        opVersion: 1,
        inputs,
        params: { n: opts.n ?? 1 },
        output: opts.table
            ? { kind: "datasource", name: opts.table, key: "k", columns: [{ field: "k", datatype: "integer" }] }
            : { kind: "value", type: "number" },
    };
}

const graph = (...nodes: ComputedNodeSpec[]): ComputedGraph => ({
    schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
    nodes,
});
const nodeIds = (g: ComputedGraph) => g.nodes.map((n) => n.id).sort();

/** One project's repository behind a fake proxy; each `open` is another person's browser. */
function project(options: { legacyFile?: boolean } = {}) {
    const proxy = fakeProxy(BASE);
    let ids = 0;
    const open = () =>
        new AnalysisStore(
            { open: (create) => openRepositoryDocuments(BASE, { fetch: proxy.fetch, create }) },
            { legacyGraphExists: async () => options.legacyFile ?? false, newId: () => `a${++ids}` },
        );
    return { proxy, open };
}

/** Commit analyses' bodies directly, as another (or an older, or a newer) MDV might have. */
async function writeRaw(proxy: FakeProxy, docs: Record<string, unknown>) {
    const repo = await openRepositoryDocuments(BASE, { fetch: proxy.fetch, create: true });
    if (!repo) throw new Error("no repository");
    const existing = new Map((await repo.read("analysis")).documents.map((d) => [d.id, d.body]));
    const result = await repo.commit(
        Object.entries(docs).map(([id, body]) => ({
            kind: "analysis" as const,
            id,
            expected: existing.get(id) ?? null,
            summary: { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [], tables: [], created: "2026-01-01" },
            body: typeof body === "string" ? body : JSON.stringify(body),
        })),
        "raw",
    );
    expect(result.ok).toBe(true);
}

/** Keys of what a save wrote, minus Icechunk's own objects. */
const committed = (proxy: FakeProxy) => proxy.keys().filter((k) => k === "repo" || k.startsWith("snapshots/")).length;

describe("loading analyses", () => {
    test("a project with no repository has no analyses", async () => {
        const { open, proxy } = project();
        const loaded = await open().load();
        expect(loaded.graph.nodes).toEqual([]);
        expect(loaded.analyses).toEqual([]);
        expect(loaded.legacyNotice).toBe(false);
        expect(proxy.keys()).toEqual([]);
    });

    test("saved analyses load in another browser", async () => {
        const { open } = project();
        const mine = open();
        await mine.load();
        const saved = await mine.save(
            graph(node("grid", { table: "patches" }), node("stats", { from: "grid" }), node("other")),
        );
        expect(saved).toEqual({ ok: true, committed: true });

        const loaded = await open().load();
        expect(nodeIds(loaded.graph)).toEqual(["grid", "other", "stats"]);
        expect(loaded.analyses.map((a) => [a.id, a.state, a.nodes])).toEqual([
            ["a1", "valid", ["grid", "stats"]],
            ["a2", "valid", ["other"]],
        ]);
    });
});

describe("validating analyses one by one", () => {
    test("an invalid analysis is blanked on its own, with its reason", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, {
            a1: graph(node("good")),
            a2: graph(node("bad", { n: "not a number" })),
            a3: graph(node("orphan", { from: "missing" })),
        });
        const loaded = await open().load();
        expect(nodeIds(loaded.graph)).toEqual(["good"]);
        expect(loaded.analyses.map((a) => [a.id, a.state])).toEqual([
            ["a1", "valid"],
            ["a2", "invalid"],
            ["a3", "invalid"],
        ]);
        const reasons = loaded.analyses.map((a) => (a.state === "invalid" ? a.reason : ""));
        expect(reasons[1]).toMatch(/"bad" has invalid settings/);
        expect(reasons[2]).toMatch(/"orphan" reads missing/);
    });

    test("an analysis saved by a newer MDV is left alone, and saving never touches it", async () => {
        const { open, proxy } = project();
        const future = JSON.stringify({ schemaVersion: 99, nodes: [{ id: "future" }] });
        await writeRaw(proxy, { a1: future });
        const mine = open();
        const loaded = await mine.load();
        expect(loaded.graph.nodes).toEqual([]);
        expect(loaded.analyses).toEqual([{ id: "a1", nodes: ["future"], state: "newer", schemaVersion: 99 }]);

        expect((await mine.save(graph(node("mine")))).ok).toBe(true);
        const again = await open().load();
        expect(again.analyses.map((a) => [a.id, a.state])).toEqual([
            ["a1", "newer"],
            ["a2", "valid"],
        ]);
    });

    test("a newer analysis is newer whatever its nodes look like; a version that isn't whole is invalid", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, {
            a1: JSON.stringify({ schemaVersion: 99, nodes: [null] }),
            a2: JSON.stringify({ schemaVersion: 99.5, nodes: [] }),
        });
        const loaded = await open().load();
        expect(loaded.analyses.map((a) => [a.id, a.state])).toEqual([
            ["a1", "newer"],
            ["a2", "invalid"],
        ]);
    });

    test("settings are checked against ops registered while the project loads", async () => {
        const { proxy } = project();
        await writeRaw(proxy, { a1: graph({ ...node("late"), op: "lateTest", params: { n: "not a number" } }) });
        const opsReady = new Promise<void>((resolve) =>
            setTimeout(() => {
                registerOps(
                    testOp({
                        name: "lateTest",
                        version: 1,
                        params: z.object({ n: z.number() }),
                        run: { main: async () => 0 },
                    }),
                );
                resolve();
            }, 10),
        );
        const store = new AnalysisStore(
            { open: (create) => openRepositoryDocuments(BASE, { fetch: proxy.fetch, create }) },
            { legacyGraphExists: async () => false, opsReady: () => opsReady },
        );
        const loaded = await store.load();
        expect(loaded.analyses.map((a) => [a.id, a.state])).toEqual([["a1", "invalid"]]);
    });

    test("an invalid analysis doesn't keep a valid one from writing the same table", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, {
            a1: graph(node("bad", { table: "patches", n: "not a number" })),
            a2: graph(node("good", { table: "patches" })),
        });
        const loaded = await open().load();
        expect(loaded.analyses.map((a) => [a.id, a.state])).toEqual([
            ["a1", "invalid"],
            ["a2", "valid"],
        ]);
    });

    test("an analysis that reuses a node id or table of an earlier one is invalid", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, {
            a1: graph(node("grid", { table: "patches" })),
            a2: graph(node("grid")),
            a3: graph(node("other", { table: "patches" })),
        });
        const loaded = await open().load();
        expect(loaded.analyses.map((a) => [a.id, a.state])).toEqual([
            ["a1", "valid"],
            ["a2", "invalid"],
            ["a3", "invalid"],
        ]);
    });
});

describe("analyses saved at an older schema version", () => {
    /** A single-region patch grid, as schema version 1 wrote it. */
    const v1Grid = {
        id: "grid",
        op: "patchGrid",
        opVersion: 1,
        inputs: {
            x: { kind: "column", datasource: "cells", field: "x" },
            y: { kind: "column", datasource: "cells", field: "y" },
            regionColumn: { kind: "column", datasource: "cells", field: "sample" },
            frame: { kind: "frame", datasource: "cells", region: "R" },
        },
        params: { size: 300, minCells: 10, region: "R" },
        output: {
            kind: "element",
            elementType: "shapes",
            name: "patches",
            coordinates: { datasource: "cells", region: "R" },
            table: { name: "patches", key: "patch_id", columns: [{ field: "patch_id", datatype: "unique" }] },
        },
    };

    test("load converted, and the next save writes them at the current version", async () => {
        const { proxy, open } = project();
        await writeRaw(proxy, { a1: { schemaVersion: 1, nodes: [v1Grid] } });
        const mine = open();
        const loaded = await mine.load();
        expect(loaded.analyses).toEqual([{ id: "a1", nodes: ["grid"], state: "valid" }]);
        expect(loaded.graph.nodes[0]?.partition).toEqual({ kind: "samples", datasource: "cells", only: ["R"] });
        expect(mine.hasChanges(loaded.graph)).toBe(true);
        expect((await mine.save(loaded.graph)).ok).toBe(true);

        const theirs = await open().load();
        expect(theirs.graph).toEqual(loaded.graph);
        expect(mine.hasChanges(loaded.graph)).toBe(false);
    });
});

describe("reading a copied repository from a static host", () => {
    /** Serves the proxy's objects as plain files: GET and HEAD only, no listing, opaque ETags. */
    const staticHost =
        (proxy: FakeProxy): typeof fetch =>
        async (input, init) => {
            const method = (init?.method ?? "GET").toUpperCase();
            const url = new URL(String(input), "http://fake");
            if ((method !== "GET" && method !== "HEAD") || url.pathname === BASE) {
                return new Response(null, { status: 405 });
            }
            const headers = new Headers(init?.headers);
            headers.delete("If-None-Match");
            const r = await proxy.fetch(input, { ...init, headers });
            const out = new Headers(r.headers);
            if (out.has("ETag")) out.set("ETag", `W/"${r.headers.get("ETag")?.length ?? 0}-static"`);
            return new Response(r.body, { status: r.status, headers: out });
        };

    test("its analyses load without the proxy", async () => {
        const { proxy } = project();
        await writeRaw(proxy, { a1: graph(node("grid")) });
        const store = new AnalysisStore(
            { open: (create) => openRepositoryDocuments(BASE, { fetch: staticHost(proxy), create }) },
            { legacyGraphExists: async () => false },
        );
        const loaded = await store.load();
        expect(nodeIds(loaded.graph)).toEqual(["grid"]);
    });
});

describe("the notice for projects saved before analyses", () => {
    test("shown when computed_graph.json exists and the repository has no analyses", async () => {
        expect((await project({ legacyFile: true }).open().load()).legacyNotice).toBe(true);
    });

    test("not shown once the repository has analyses, or when there is no old file", async () => {
        const old = project({ legacyFile: true });
        await writeRaw(old.proxy, { a1: graph(node("a")) });
        expect((await old.open().load()).legacyNotice).toBe(false);
        expect((await project().open().load()).legacyNotice).toBe(false);
    });
});

describe("saving analyses", () => {
    test("there is something to save only when the graph differs from what's stored", async () => {
        const { open } = project();
        const mine = open();
        await mine.load();
        expect(mine.hasChanges(graph())).toBe(false);
        expect(mine.hasChanges(graph(node("a")))).toBe(true);
        await mine.save(graph(node("a")));
        expect(mine.hasChanges(graph(node("a")))).toBe(false);
        expect(mine.hasChanges(graph(node("a", { n: 2 })))).toBe(true);
        expect(mine.hasChanges(graph())).toBe(true);
    });

    test("a save with nothing changed makes no commit", async () => {
        const { open, proxy } = project();
        const mine = open();
        await mine.load();
        expect(await mine.save(graph())).toEqual({ ok: true, committed: false });
        expect(proxy.keys()).toEqual([]);

        await mine.save(graph(node("a")));
        const before = committed(proxy);
        expect(await mine.save(graph(node("a")))).toEqual({ ok: true, committed: false });
        expect(committed(proxy)).toBe(before);
    });
});

describe("one browser saving twice at once", () => {
    test("both saves succeed, and only one commits", async () => {
        const { open, proxy } = project();
        const mine = open();
        await mine.load();
        const g = graph(node("a"));
        const results = await Promise.all([mine.save(g), mine.save(g)]);
        expect(results).toEqual([
            { ok: true, committed: true },
            { ok: true, committed: false },
        ]);
        expect(nodeIds((await open().load()).graph)).toEqual(["a"]);
        expect(committed(proxy)).toBeGreaterThan(0);
    });
});

/** Stands in for the runtime a reload is applied to: records what it was asked to do. */
function applied(refuse?: string) {
    const calls: { remove: string[]; add: [string, unknown][] }[] = [];
    const apply = (remove: string[], add: ComputedNodeSpec[]) => {
        calls.push({ remove: [...remove].sort(), add: add.map((n) => [n.id, n.params]) });
        return refuse;
    };
    return { calls, apply };
}

describe("taking their version after a conflict", () => {
    test("reloading two analyses someone else joined adopts the joined one", async () => {
        const p = project();
        const first = p.open();
        await first.load();
        await first.save(graph(node("A")));
        await first.save(graph(node("A"), node("B")));
        const mine = p.open();
        const theirs = p.open();
        await mine.load();
        await theirs.load();
        const join: ComputedNodeSpec = {
            ...node("join"),
            inputs: { a: { kind: "node", node: "A" }, b: { kind: "node", node: "B" } },
        };
        expect((await theirs.save(graph(node("A"), node("B"), join))).ok).toBe(true);

        const mineNow = graph(node("A", { n: 2 }), node("B", { n: 2 }));
        const result = await mine.save(mineNow);
        expect(result).toMatchObject({ ok: false, kind: "conflict" });
        const runtime = applied();
        expect(await mine.reload(["a1", "a2"], mineNow, runtime.apply)).toEqual({ ok: true });
        expect(runtime.calls[0]?.add.map(([id]) => id).sort()).toEqual(["A", "B", "join"]);
        expect(mine.analyses()).toEqual([{ id: "a1", nodes: ["A", "B", "join"], state: "valid" }]);
    });

    test("an analysis deleted elsewhere is taken out with my unsaved nodes joined to it", async () => {
        const p = project();
        const first = p.open();
        await first.load();
        await first.save(graph(node("grid")));
        const mine = p.open();
        const theirs = p.open();
        await mine.load();
        await theirs.load();
        expect((await theirs.save(graph())).ok).toBe(true);

        const mineNow = graph(node("grid"), node("stats", { from: "grid" }), node("unrelated"));
        expect(await mine.save(mineNow)).toMatchObject({ ok: false, kind: "conflict", documents: ["a1"] });
        const runtime = applied();
        expect(await mine.reload(["a1"], mineNow, runtime.apply)).toEqual({ ok: true });
        expect(runtime.calls).toEqual([{ remove: ["grid", "stats"], add: [] }]);
        expect(mine.analyses()).toEqual([]);
        // nothing of the deleted analysis comes back with the next save
        expect(await mine.save(graph(node("unrelated")))).toEqual({ ok: true, committed: true });
        expect(nodeIds((await p.open().load()).graph)).toEqual(["unrelated"]);
    });

    test("a reload the runtime can't apply changes nothing", async () => {
        const p = project();
        const first = p.open();
        await first.load();
        await first.save(graph(node("grid")));
        const mine = p.open();
        const theirs = p.open();
        await mine.load();
        await theirs.load();
        await theirs.save(graph(node("grid", { n: 2 })));

        const mineNow = graph(node("grid", { n: 3 }));
        const before = mine.analyses();
        expect(await mine.reload(["a1"], mineNow, applied("blocked").apply)).toEqual({ ok: false, message: "blocked" });
        expect(mine.analyses()).toEqual(before);
        // still saved against the version it loaded: a conflict, not a silent overwrite
        expect(await mine.save(mineNow)).toMatchObject({ ok: false, kind: "conflict" });
    });
});

describe("two people saving one project", () => {
    async function twoBrowsers() {
        const p = project();
        const first = p.open();
        await first.load();
        await first.save(graph(node("grid", { table: "patches" }), node("other")));
        const mine = p.open();
        const theirs = p.open();
        await mine.load();
        await theirs.load();
        return { ...p, mine, theirs };
    }

    test("changes to different analyses both land", async () => {
        const { open, mine, theirs } = await twoBrowsers();
        expect(await theirs.save(graph(node("grid", { table: "patches" }), node("other", { n: 2 })))).toEqual({
            ok: true,
            committed: true,
        });
        expect(
            await mine.save(graph(node("grid", { table: "patches" }), node("stats", { from: "grid" }), node("other"))),
        ).toEqual({
            ok: true,
            committed: true,
        });
        const loaded = await open().load();
        expect(nodeIds(loaded.graph)).toEqual(["grid", "other", "stats"]);
        expect(loaded.graph.nodes.find((n) => n.id === "other")?.params).toEqual({ n: 2 });
    });

    test("saving different analyses at the same moment: both land", async () => {
        const { open, mine, theirs } = await twoBrowsers();
        const results = await Promise.all([
            theirs.save(graph(node("grid", { table: "patches" }), node("other", { n: 2 }), node("theirs"))),
            mine.save(graph(node("grid", { table: "patches", n: 5 }), node("other"), node("mine"))),
        ]);
        expect(results).toEqual([
            { ok: true, committed: true },
            { ok: true, committed: true },
        ]);
        const loaded = await open().load();
        expect(nodeIds(loaded.graph)).toEqual(["grid", "mine", "other", "theirs"]);
        expect(loaded.graph.nodes.find((n) => n.id === "grid")?.params).toEqual({ n: 5 });
        expect(loaded.graph.nodes.find((n) => n.id === "other")?.params).toEqual({ n: 2 });
    });

    test("changes to the same analysis: the second save is a conflict, and reloading takes theirs", async () => {
        const { open, mine, theirs } = await twoBrowsers();
        await theirs.save(graph(node("grid", { table: "patches", n: 2 }), node("other")));
        const result = await mine.save(graph(node("grid", { table: "patches", n: 3 }), node("other")));
        expect(result).toMatchObject({ ok: false, kind: "conflict", documents: ["a1"] });

        const runtime = applied();
        const mineNow = graph(node("grid", { table: "patches", n: 3 }), node("other"));
        expect(await mine.reload(["a1"], mineNow, runtime.apply)).toEqual({ ok: true });
        expect(runtime.calls).toEqual([{ remove: ["grid"], add: [["grid", { n: 2 }]] }]);
        expect(await mine.save(graph(node("grid", { table: "patches", n: 4 }), node("other")))).toEqual({
            ok: true,
            committed: true,
        });
        expect((await open().load()).graph.nodes.find((n) => n.id === "grid")?.params).toEqual({ n: 4 });
    });

    test("an analysis I hold unchanged that someone else deleted stops my save, even one with nothing to write", async () => {
        const { mine, theirs } = await twoBrowsers();
        expect((await theirs.save(graph(node("other")))).ok).toBe(true);
        const held = graph(node("grid", { table: "patches" }), node("other"));
        expect(await mine.save(held)).toMatchObject({ ok: false, kind: "conflict", documents: ["a1"] });
        expect(await mine.save(graph(node("grid", { table: "patches" }), node("other", { n: 7 })))).toMatchObject({
            ok: false,
            kind: "conflict",
            documents: ["a1"],
        });
    });

    test("someone else's edit to an analysis I hold unchanged doesn't stop my save", async () => {
        const { open, mine, theirs } = await twoBrowsers();
        expect((await theirs.save(graph(node("grid", { table: "patches", n: 2 }), node("other")))).ok).toBe(true);
        expect(await mine.save(graph(node("grid", { table: "patches" }), node("other", { n: 7 })))).toEqual({
            ok: true,
            committed: true,
        });
        const loaded = await open().load();
        expect(loaded.graph.nodes.find((n) => n.id === "grid")?.params).toEqual({ n: 2 });
    });

    test("a new node id that someone else has just saved is a conflict, not a duplicate", async () => {
        const { open, mine, theirs } = await twoBrowsers();
        expect((await theirs.save(graph(node("grid", { table: "patches" }), node("other"), node("dup")))).ok).toBe(
            true,
        );
        const result = await mine.save(graph(node("grid", { table: "patches" }), node("other"), node("dup")));
        expect(result).toMatchObject({ ok: false, kind: "conflict" });
        if (!result.ok && result.kind === "conflict") expect(result.reason).toMatch(/node "dup"/);
        expect((await open().load()).analyses.every((a) => a.state === "valid")).toBe(true);
    });
});

describe("two people duplicating one chart before either saves", () => {
    const unused = () => {
        throw new Error("not used");
    };
    const env: InputEnv = { dataStore: unused, domainEnv: unused, loadColumn: unused, resolveFrame: unused };

    test("each copy's nodes are new to both, so both saves land", async () => {
        const p = project();
        const first = p.open();
        await first.load();
        await first.save(graph(node("cells_patches_grid", { table: "cells_patches" })));
        // each browser loads the grid and duplicates a chart drawing it: a fork of its own
        const copies = await Promise.all(
            [p.open(), p.open()].map(async (store) => {
                const runtime = new ComputedGraphRuntime(env);
                runtime.load((await store.load()).graph);
                const config = { layer: "computed:cells_patches_grid" };
                const fork = forkComputedLayers(runtime, config, () => false);
                return { store, runtime, layer: fork.config.layer, added: fork.added };
            }),
        );
        const [mine, theirs] = copies;
        expect(mine.added).toHaveLength(1);
        expect(mine.layer).not.toBe(theirs.layer);

        expect(await theirs.store.save(theirs.runtime.toJSON())).toEqual({ ok: true, committed: true });
        expect(await mine.store.save(mine.runtime.toJSON())).toEqual({ ok: true, committed: true });

        const loaded = await p.open().load();
        expect(nodeIds(loaded.graph)).toEqual(["cells_patches_grid", ...mine.added, ...theirs.added].sort());
        expect(loaded.analyses.map((a) => a.state)).toEqual(["valid", "valid", "valid"]);
        // each copy's layer draws its own fork, writing a table of its own
        const tables = loaded.graph.nodes.map((n) => (n.output.kind === "datasource" ? n.output.name : ""));
        expect(new Set(tables).size).toBe(3);
        for (const { layer } of copies) expect(nodeIds(loaded.graph)).toContain(layer.replace(/^computed:/, ""));
    });
});

describe("saves that can't land", () => {
    test("a wrong clock is reported with how many minutes off it is", async () => {
        const { open, proxy } = project();
        const mine = open();
        await mine.load();
        await mine.save(graph(node("a")));
        proxy.skewMs = 25 * 60_000;
        expect(await mine.save(graph(node("a"), node("b")))).toMatchObject({
            ok: false,
            kind: "clock-skew",
            minutes: 25,
        });
    });

    test("a lost response is recovered when re-reading the repository shows the save landed", async () => {
        const { open, proxy } = project();
        const mine = open();
        await mine.load();
        await mine.save(graph(node("a")));
        proxy.dropNextRepoResponse();
        expect(await mine.save(graph(node("a"), node("b")))).toEqual({ ok: true, committed: true });
        expect(nodeIds((await open().load()).graph)).toEqual(["a", "b"]);
    });

    test("a lost response whose re-read also fails is reported as unconfirmed", async () => {
        const { open, proxy } = project();
        const mine = open();
        await mine.load();
        await mine.save(graph(node("a")));
        proxy.dropNextRepoResponse({ failReread: true });
        expect(await mine.save(graph(node("a"), node("b")))).toMatchObject({ ok: false, kind: "unconfirmed" });
    });
});

describe("reverting an invalid analysis", () => {
    test("goes back to its last valid version, as a new commit", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, { a1: graph(node("grid", { n: 1 })) });
        await writeRaw(proxy, { a1: graph(node("grid", { n: 2 })) });
        await writeRaw(proxy, { a1: graph(node("grid", { n: "broken" })) });
        await writeRaw(proxy, { a1: graph(node("grid", { n: "still broken" })) });
        const mine = open();
        expect((await mine.load()).analyses[0]?.state).toBe("invalid");

        const reverted = await mine.revert("a1");
        expect(reverted.ok && reverted.nodes.map((n) => n.params)).toEqual([{ n: 2 }]);
        expect(mine.analyses()).toEqual([{ id: "a1", nodes: ["grid"], state: "valid" }]);
        const loaded = await open().load();
        expect(loaded.graph.nodes.map((n) => n.params)).toEqual([{ n: 2 }]);
    });

    test("says so when no earlier version is valid", async () => {
        const { open, proxy } = project();
        await writeRaw(proxy, { a1: graph(node("grid", { n: "broken" })) });
        const mine = open();
        await mine.load();
        expect(await mine.revert("a1")).toMatchObject({ ok: false, kind: "no-valid-version" });
    });
});
