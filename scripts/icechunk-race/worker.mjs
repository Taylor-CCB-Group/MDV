// One committer in the race test: opens the repository through the proxy and makes
// `commits` commits, each adding its own group, retrying through conflicts.
//
//   node worker.mjs <repository url> <worker id> <commits>
//
// Prints `ready` once the repository is open, then waits for a line on stdin before its
// first commit, so every worker starts at once. Then prints one JSON line:
// {worker, commits, conflicts, rebases}. Exits non-zero on any error other than a commit
// conflict.
import { readFileSync } from "node:fs";
import { initSync, Repository, Storage } from "@earthmover/icechunk/web/init";
import { createProxyStorageBackend } from "../../src/repository/proxyStorage.ts";

const [url, worker, commitsArg] = process.argv.slice(2);
const commits = Number(commitsArg);

initSync({ module: readFileSync(new URL(import.meta.resolve("@earthmover/icechunk/web/icechunk_js_bg.wasm"))) });

const groupJson = (attributes) =>
    new TextEncoder().encode(JSON.stringify({ zarr_format: 3, node_type: "group", attributes }));

const isConflict = (e) => /conflict|rebase/i.test(String(e?.message ?? e));

const repo = await Repository.open(Storage.newCustom(createProxyStorageBackend(url)));
console.log("ready");
await new Promise((go) => process.stdin.once("data", go));
let conflicts = 0;
let rebases = 0;

for (let k = 0; k < commits; k++) {
    const name = `w${worker}_${k}`;
    for (let attempt = 0; ; attempt++) {
        if (attempt > 200) throw new Error(`${name}: gave up after ${attempt} attempts`);
        const session = await repo.writableSession("main");
        await session.store.set(`${name}/zarr.json`, groupJson({ worker, commit: k }));
        try {
            await session.commit(`${name}`);
            break;
        } catch (e) {
            if (!isConflict(e)) throw e;
            conflicts++;
        }
        // Another writer moved the branch. A different group never conflicts, so a rebase
        // usually succeeds; if it races again, start over from a fresh session.
        try {
            await session.rebase();
            rebases++;
            await session.commit(`${name}`);
            break;
        } catch (e) {
            if (!isConflict(e)) throw e;
            conflicts++;
        }
    }
}

console.log(JSON.stringify({ worker, commits, conflicts, rebases }));
