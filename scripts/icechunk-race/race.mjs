// The repository proxy's acceptance test (ADR-0033): a Node port of the reproduction in
// earth-mover/icechunk#804, run through the proxy.
//
//   pnpm run test:icechunk-race            # two servers on this machine
//   pnpm run test:icechunk-race -- --workers 8 --commits 3
//   pnpm run test:icechunk-race -- --servers http://node1:5055,http://node2:5055 --project <id>
//
// By default it starts two gunicorn gevent servers (the checkout's Python, via uv) over one
// temporary project folder, then runs N committer processes split across them. Every commit
// must land: the branch's ancestry has 2 + N × commits snapshots and every group exists.
// Then one more committer goes through a forwarder that drops the response to its first
// successful `repo` write; it must still report success, not a conflict.
//
// With --servers it uses running servers instead, which is how the two-node GPFS run (the
// gate before anything writes a repository, S2 in #796) uses the same test.
import { spawn } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync, openSync } from "node:fs";
import http from "node:http";
import net from "node:net";
import { tmpdir } from "node:os";
import { basename, dirname, join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { parseArgs } from "node:util";
import { initSync, Repository, Storage } from "@earthmover/icechunk/web/init";
import { createProxyStorageBackend } from "../../src/repository/proxyStorage.ts";

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, "../..");

const { values: args } = parseArgs({
    // pnpm passes the `--` separator through.
    args: process.argv.slice(2).filter((a) => a !== "--"),
    options: {
        workers: { type: "string", default: "8" },
        commits: { type: "string", default: "3" },
        servers: { type: "string" },
        project: { type: "string" },
        keep: { type: "boolean", default: false },
    },
});
const workers = Number(args.workers);
const commitsEach = Number(args.commits);
if (!Number.isInteger(workers) || workers < 2) fail("--workers must be an integer of at least 2");
if (!Number.isInteger(commitsEach) || commitsEach < 1) fail("--commits must be an integer of at least 1");

initSync({ module: readFileSync(new URL(import.meta.resolve("@earthmover/icechunk/web/icechunk_js_bg.wasm"))) });

const children = [];
let workdir;

function cleanup() {
    for (const child of children) child.kill("SIGTERM");
    if (workdir && !args.keep) rmSync(workdir, { recursive: true, force: true });
}
process.on("exit", cleanup);
process.on("SIGINT", () => process.exit(130));

function fail(message) {
    console.error(`FAIL: ${message}`);
    process.exit(1);
}

async function freePort() {
    return new Promise((resolvePort) => {
        const server = net.createServer();
        server.listen(0, "127.0.0.1", () => {
            const { port } = server.address();
            server.close(() => resolvePort(port));
        });
    });
}

async function waitFor(url, timeoutMs = 120_000) {
    const start = Date.now();
    while (Date.now() - start < timeoutMs) {
        try {
            const response = await fetch(url);
            if (response.ok) return;
        } catch {
            // not listening yet
        }
        await new Promise((r) => setTimeout(r, 500));
    }
    throw new Error(`${url} not ready after ${timeoutMs} ms`);
}

async function startServer(projectDir, logName) {
    const port = await freePort();
    const log = openSync(join(workdir, logName), "w");
    const child = spawn(
        "uv",
        [
            "run",
            "--frozen",
            "--directory",
            join(root, "python"),
            "--",
            "gunicorn",
            "-k",
            "gevent",
            "-w",
            "1",
            // Longer than undici's 4 s idle timeout, so Node closes an idle connection before the
            // server does: at gunicorn's default 2 s, a request could reuse one the server had just
            // closed and fail with "fetch failed". Browsers retry that case; Node's fetch doesn't.
            "--keep-alive",
            "10",
            "-b",
            `127.0.0.1:${port}`,
            "--chdir",
            here,
            "app:app",
        ],
        { env: { ...process.env, MDV_RACE_PROJECT: projectDir }, stdio: ["ignore", log, log] },
    );
    children.push(child);
    child.on("exit", (code) => {
        if (code !== null && code !== 0) console.error(`server ${logName} exited with ${code}`);
    });
    return `http://127.0.0.1:${port}`;
}

/**
 * Starts a worker, which opens the repository and waits. `ready` settles once it has;
 * `go()` releases its first commit; `result` is its counts.
 */
function startWorker(url, id, commits) {
    const child = spawn(process.execPath, [join(here, "worker.mjs"), url, String(id), String(commits)], {
        stdio: ["pipe", "pipe", "pipe"],
    });
    children.push(child);
    let out = "";
    let err = "";
    let markReady;
    const ready = new Promise((r) => {
        markReady = r;
    });
    child.stdout.on("data", (d) => {
        out += d;
        if (out.startsWith("ready\n")) markReady();
    });
    child.stderr.on("data", (d) => {
        err += d;
    });
    const result = new Promise((resolveRun, rejectRun) => {
        child.on("exit", (code) => {
            if (code === 0) resolveRun(JSON.parse(out.trim().split("\n").pop()));
            else rejectRun(new Error(`worker ${id} exited with ${code}\n${err}`));
        });
    });
    // A worker that dies before it's ready rejects `ready` too.
    return { ready: Promise.race([ready, result.then(() => {})]), go: () => child.stdin.end("go\n"), result };
}

async function runWorker(url, id, commits) {
    const worker = startWorker(url, id, commits);
    await worker.ready;
    worker.go();
    return worker.result;
}

/** Forwards to `upstream`, but drops the response to the first successful PUT of `repo`. */
async function droppingForwarder(upstream) {
    const target = new URL(upstream);
    const state = { dropped: false };
    const server = http.createServer((req, res) => {
        const proxied = http.request(
            { host: target.hostname, port: target.port, path: req.url, method: req.method, headers: req.headers },
            (upstreamRes) => {
                const isRepoWrite = req.method === "PUT" && /\/repository\/repo$/.test(req.url.split("?")[0]);
                if (isRepoWrite && !state.dropped && upstreamRes.statusCode < 300 && !req.headers["x-copy-source"]) {
                    // The server has stored the write; the client never hears about it.
                    state.dropped = true;
                    upstreamRes.resume();
                    req.socket.destroy();
                    return;
                }
                res.writeHead(upstreamRes.statusCode, upstreamRes.headers);
                upstreamRes.pipe(res);
            },
        );
        proxied.on("error", () => res.destroy());
        req.pipe(proxied);
    });
    const port = await freePort();
    await new Promise((r) => server.listen(port, "127.0.0.1", r));
    return { url: `http://127.0.0.1:${port}`, state, close: () => server.close() };
}

const groupJson = (attributes) =>
    new TextEncoder().encode(JSON.stringify({ zarr_format: 3, node_type: "group", attributes }));

const arrayJson = (length) =>
    new TextEncoder().encode(
        JSON.stringify({
            zarr_format: 3,
            node_type: "array",
            shape: [length],
            data_type: "uint8",
            chunk_grid: { name: "regular", configuration: { chunk_shape: [length] } },
            chunk_key_encoding: { name: "default", configuration: { separator: "/" } },
            fill_value: 0,
            codecs: [{ name: "bytes" }],
            attributes: {},
        }),
    );

const chunkBytes = Uint8Array.from({ length: 2048 }, (_, i) => i % 251);

async function main() {
    workdir = mkdtempSync(join(tmpdir(), "icechunk-race-"));
    let servers;
    let projectId;
    if (args.servers) {
        servers = args.servers.split(",");
        projectId = args.project ?? fail("--servers needs --project");
    } else {
        const projectDir = join(workdir, "project");
        projectId = basename(projectDir);
        // One at a time, so the project folder is created once.
        servers = [];
        for (const name of ["server-a.log", "server-b.log"]) {
            const base = await startServer(projectDir, name);
            await waitFor(`${base}/project/${projectId}/repository`).catch((e) => {
                console.error(readFileSync(join(workdir, name), "utf8"));
                throw e;
            });
            servers.push(base);
        }
    }
    const repoUrl = (server) => `${server}/project/${projectId}/repository`;
    console.log(`servers: ${servers.join(", ")}`);

    // Setup: the repository, its root group, and an array whose chunk is too big to inline,
    // so manifests and chunks go through the proxy too (2 snapshots).
    const setupRepo = await Repository.create(Storage.newCustom(createProxyStorageBackend(repoUrl(servers[0]))));
    const setup = await setupRepo.writableSession("main");
    await setup.store.set("zarr.json", groupJson({}));
    await setup.store.set("data/zarr.json", arrayJson(chunkBytes.length));
    await setup.store.set("data/c/0", chunkBytes);
    await setup.commit("setup");

    // The race: every worker opens the repository first, then all start committing at once.
    const racers = Array.from({ length: workers }, (_, i) =>
        startWorker(repoUrl(servers[i % servers.length]), i, commitsEach),
    );
    await Promise.all(racers.map((w) => w.ready));
    const started = Date.now();
    for (const w of racers) w.go();
    const results = await Promise.all(racers.map((w) => w.result));
    const conflicts = results.reduce((n, r) => n + r.conflicts, 0);
    const rebases = results.reduce((n, r) => n + r.rebases, 0);
    console.log(
        `${workers} workers × ${commitsEach} commits in ${Date.now() - started} ms ` +
            `(${conflicts} conflicts, ${rebases} rebases)`,
    );
    // Without a conflict the writers never raced, and the checks below would prove nothing.
    if (conflicts === 0) fail("no conflicts, so the writers never actually raced");

    // A lost response to a successful `repo` write.
    const forwarder = await droppingForwarder(servers[0]);
    const dropped = await runWorker(repoUrl(forwarder.url), "dropped", 1);
    forwarder.close();
    if (!forwarder.state.dropped) fail("the forwarder never dropped a repo write, so the case didn't run");
    console.log(`dropped-response worker committed (${dropped.conflicts} conflicts)`);

    // Every commit landed.
    const check = await Repository.open(Storage.newCustom(createProxyStorageBackend(repoUrl(servers[1 % servers.length]))));
    const ancestry = await check.ancestry({ branch: "main" });
    const expectedSnapshots = 2 + workers * commitsEach + 1;
    if (ancestry.length !== expectedSnapshots) {
        fail(`ancestry has ${ancestry.length} snapshots, expected ${expectedSnapshots}`);
    }
    const session = await check.readonlySession({ branch: "main" });
    const groups = new Set(await session.store.listDir(""));
    const expected = ["wdropped_0"];
    for (let i = 0; i < workers; i++) for (let k = 0; k < commitsEach; k++) expected.push(`w${i}_${k}`);
    const missing = expected.filter((g) => !groups.has(g));
    if (missing.length) fail(`groups missing after the race: ${missing.join(", ")}`);

    const chunk = await session.store.get("data/c/0");
    if (!chunk || Buffer.compare(Buffer.from(chunk), Buffer.from(chunkBytes)) !== 0) {
        fail("the setup array's chunk didn't read back intact");
    }

    console.log(`PASS: ${ancestry.length} snapshots, ${expected.length} groups, no lost commits`);
}

main()
    .then(() => process.exit(0))
    .catch((e) => {
        console.error(e);
        if (workdir) console.error(args.keep ? `logs in ${workdir}` : "rerun with --keep to keep the server logs");
        process.exit(1);
    });
