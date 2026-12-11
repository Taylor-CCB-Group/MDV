# Which Icechunk objects need conditional writes, and what the object proxy must guarantee

Research for [Which Icechunk objects need conditional writes, and what the object proxy must guarantee](https://github.com/Taylor-CCB-Group/MDV/issues/791) (map [#777](https://github.com/Taylor-CCB-Group/MDV/issues/777)). It follows [What unit of storage replaces the single computed_graph.json](https://github.com/Taylor-CCB-Group/MDV/issues/782), which decided that the browser owns Icechunk through `@earthmover/icechunk` (WASM) with `Storage.newCustom`, and that the MDV server is a generic object proxy over a per-project repository folder.

Checked 2026-12-11 against Icechunk **2.4.1** (tag [`v2.4.1`](https://github.com/earth-mover/icechunk/tree/v2.4.1), commit `feb61ed`; npm `@earthmover/icechunk@2.4.1`). Source links below point at that tag. The earlier note on the `research/icechunk-json-units` branch (`docs/research/icechunk-json-units.md`) covers layout and cost; this one covers only the storage contract.

## Answer

**One object needs a compare-and-swap: `repo`.** In a spec-2 repository every other object is written once, under a fresh random id, and never changed. The proxy needs two atomic conditional operations, both on `repo`: a conditional PUT (create-if-absent or if-ETag-matches) and a copy of `repo` that happens only if its ETag still matches. Everything else can be a plain write, as long as readers never see a partly written file.

**The #782 design holds,** with these corrections and additions:

1. **An `fcntl` lock is not enough on its own.** POSIX record locks belong to a process, so they don't exclude threads or gevent greenlets inside the same gunicorn worker. The proxy needs an in-process lock per repository as well. It should also use a dedicated lock file outside the repository root, not `MDVProject.lock`.
2. **Use a content hash as the ETag for `repo`**, computed from the bytes actually served or replaced. Werkzeug's default ETag (mtime, size and file name) is not safe here. The content hash also lets the client recover from a lost PUT response, which `Storage.newCustom` doesn't do for us.
3. **On GPFS, lock + hash check + temp-file `rename` is sufficient in principle.** GPFS gives cluster-wide fcntl locks and "single-node equivalent POSIX semantics" across nodes. IBM doesn't document this as an explicit guarantee for the fcntl + rename combination, so the multi-node acceptance test from #782 remains mandatory. It must be written in JavaScript: the #804 reproduction is Python, and Python has no custom storage.
4. **Two failure modes come from Icechunk itself, not from the proxy.** A commit is refused if the browser's clock is more than 10 minutes off the file's mtime, or if its snapshot timestamp is not later than the parent's. Users with badly set clocks will see refused commits. These failures are loud, not silent.
5. **Nothing else may write the repository directly.** That includes the Python `icechunk` local-filesystem backend, browser-side GC and expiry. Writes go through the proxy and its lock, or not at all. Reads from Python are safe.

The WASM build is about 1 MB brotli (1.5 MB gzip, 4.5 MB raw). It compiles and initialises in tens of milliseconds, and commits small JSON analyses in roughly 8 storage calls. A module Worker is the right home for it.

## 1. What a spec-2 repository writes, and how

Layout ([spec 2.1, File Layout](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#file-layout); path constants in [`icechunk-format/src/lib.rs` L51–58](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-format/src/lib.rs#L51-L58)):

| Path | What it is | Written with | Source |
|---|---|---|---|
| `repo` | Repo info: branches, tags, snapshot list, config, ops log. "The only mutable object in a V2.x repo." | **Create:** `putObject` with `previousVersion = {}` (create only if absent). **Update:** `copyObject(repo → overwritten/…, version)` and then `putObject(repo, previousVersion = {etag})`. Both are conditional | [spec "Updates to the repo info file"](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#updates-to-the-repo-info-file); [`write_repo_info`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1837-L1880) |
| `overwritten/repo.<inverted-ms>.<random>` | Backup of the previous `repo`, and the ops-log chain (`repo_before_updates`) | `copyObject` from `repo`, **conditional on the source's ETag**. The destination name is always new | same |
| `snapshots/<id>` | One per commit. Holds every node's `zarr.json` | `putObject`, no `previousVersion` (overwrite) | [`asset_manager.rs` ~L1683](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1675-L1690) |
| `manifests/<id>` | Chunk references for changed arrays. Chunks of 512 bytes or less are inlined here | `putObject`, no `previousVersion` | [~L1385](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1375-L1390) |
| `transactions/<snapshot-id>` | Transaction log, used for rebase and diff | `putObject`, no `previousVersion` | [~L1764](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1755-L1770) |
| `chunks/<id>` | Chunk bytes | `putObject`, no `previousVersion` | [`write_chunk`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1018-L1046) |
| `config.yaml`, `refs/…` | **Spec 1 only.** In spec 2 the config lives inside `repo` ([`save_config`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/repository.rs#L457-L480)) | Spec 2 only *reads* them, to detect a spec-1 repo; the proxy must answer 404 | experiment below |

The spec's storage requirements are strong read-after-write consistency, and an atomic "update only if the current version is known to the writer" ([spec, Storage Operations](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#storage-operations)). Spec 2 meets them "entirely via careful management of creation and conditional updating of the `RepoInfo` object" ([Consistency and Optimistic Concurrency](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#consistency-and-optimistic-concurrency)).

**How a commit is checked.** [`do_commit_v2`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/session.rs#L3565-L3640) writes the chunks, manifests, transaction log and snapshot first. It then calls `update_repo_info`, which loops ([L926–1000](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L926-L1000)). Each pass fetches `repo` and its version, refuses with `Conflict` if the branch tip is no longer the session's parent, and otherwise attempts the conditional copy and conditional put. A `not_on_latest_version` from either the copy or the put starts the next pass. The loop's retry count comes from `repo_update_retries`. Rebasing is *not* automatic: in JS, `session.rebase()` uses `ConflictDetector` ([browser `session.rs` L212–218](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/src/browser/session.rs#L212-L218)), and the caller then commits again.

### Experiment: what `Storage.newCustom` is asked to do

A Node 26 script loaded the **browser (wasm-bindgen) build** via `@earthmover/icechunk/web/init` and `initSync`. Its custom backend logged every call over an in-memory map, with `ETag = sha256(bytes)`. Each analysis was written as `analyses/<id>/` (a group) plus `doc` (a uint8 array holding the JSON). Observed calls:

| Step | Calls (in order) |
|---|---|
| `Repository.create` | `listObjects("")` (empty-root check) → `putObject transactions/1CECHNKREP0F1RSTCMT0` (no `previousVersion`) → `putObject snapshots/1CECHNKREP0F1RSTCMT0` (none) → **`putObject repo previousVersion={}`** |
| `Repository.open` | `getObjectRange config.yaml` (404) → `getObjectRange refs/branch.main/ref.json` (404) → `getObjectConditional repo` (no `previousVersion`) |
| Commit (edit one analysis) | `getObjectConditional repo {etag}` → `putObject manifests/…`, `transactions/…`, `snapshots/…` (none) → `getObjectLastModified snapshots/…` → `getObjectConditional repo {etag}` → **`copyObject repo → overwritten/repo.… version={etag}`** → **`putObject repo previousVersion={etag}`**. That is 8 calls; a chunk over 512 bytes adds one `putObject chunks/…` |
| Stale commit (same `Repository`, cache already fresh) | The data writes happen, then `Conflict: branch update conflict (parent) != (tip)` with no conditional write attempted. `rebase()` reads the other commit's `transactions/…`, and the retried commit succeeds when the analyses differ. Editing the *same* analysis gives `cannot rebase snapshot … on top of the branch` |
| **True race** (two `Repository.open`s, `Promise.allSettled` of two commits) | Both write their data. The winner's copy and put succeed. The loser's **`copyObject` returns `not_on_latest_version`**, it re-reads `repo` (`modified`), sees the moved tip and fails with `Conflict`. Its snapshot, manifests and transaction log stay behind as unreferenced garbage |

So every conditional operation carries `previousVersion` (or `version`) of `repo`, and `repo` only. `previousVersion` arrives in three shapes, which mean different things:

- `undefined`: overwrite unconditionally.
- `{}` (neither `etag` nor `generation`): create only if absent.
- `{etag}`: replace only if the ETag still matches.

The package README states the same contract ([icechunk-js README L94](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/README.md#custom-storage-backends)): "with no `previousVersion`, overwrite; with one that has neither `etag` nor `generation`, create only if the object is missing; otherwise write only if the object's ETag still matches. Return `{ kind: 'not_on_latest_version' }` when the condition fails … a proxy in between must pass those headers and the `ETag` through." Treating `{}` as "no condition" would break concurrent `create`.

## 2. What the ETag must mean, and how the other calls are used

**Icechunk treats an ETag as opaque.** It stores the `{etag, generation}` it receives ([`VersionInfo`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-storage/src/storage.rs#L115-L140)) and hands it back. The custom backend passes it through unchanged ([`storage.rs` L60–85](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/src/storage.rs#L60-L85)). Only the backend ever compares ETags, so the proxy can define them, provided that for `repo`:

- **Different content always gets a different ETag.** Otherwise a stale writer passes the check, and `getObjectConditional` answers `on_latest_version` from a stale cache (the asset manager caches `repo` keyed by version).
- **Every process and node computes the same ETag** for the same bytes.
- **It is computed from the bytes served or replaced**, not from metadata read separately.

**Recommendation:** for `repo`, use a strong ETag of `"sha256:<hex>"` (or a truncated hash) of the file contents. `repo` is small, and every update embeds a fresh random backup path and timestamp, so two writes never produce the same bytes and the hash can't suffer ABA. Do *not* use mtime+size: GPFS mtime is per-node clock time, and two writes within one timestamp tick of the same size would collide. Do *not* use the inode number either: `rename` frees the old inode, which can be reused. Werkzeug's `send_file` ETag is metadata-derived, so `repo` responses must set their own. For immutable objects the ETag is never checked; any stable value, such as size+mtime, is fine.

**Lost responses.** Icechunk's native S3, GCS and Azure backends stamp each conditional PUT with an `icechunkwriteid` metadata key. If the response is lost, they re-read the object to tell "my write landed" from a real conflict ([`readback.rs`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-storage/src/readback.rs#L1-L60)). **The custom backend gets none of this:** core passes only format metadata (`icspecver`, `icfiletype`, …; see the experiment), and retries are the backend's business. With a content-hash ETag the browser can do the recovery itself. If a `repo` PUT fails at the network level, re-read `repo` and compare its ETag with `sha256` of the bytes it sent. A match means the write landed: report `updated`. Never blindly retry a conditional PUT. Without this, a dropped response shows up as a spurious `Conflict` on a commit that actually succeeded.

**Other calls:**

| Call | Used for | Proxy requirement |
|---|---|---|
| `getObjectRange` | Every read (ranged for large objects). Returns `{data, version}` | Ranged GET. For `repo`, the ETag of the bytes returned. A missing object must make the callback **throw an error whose message contains `ObjectNotFound`**, which is how the binding recognises "not found" ([`js_storage_error`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/src/storage.rs#L46-L56)). `open` depends on this for `config.yaml` and `refs/…` |
| `getObjectConditional` | Every `repo` read: `{kind:'on_latest_version'}` when the ETag matches, else `{kind:'modified', data, newVersion}` | `If-None-Match` → 304, as `fetchStorageBackend` already does ([fetch-storage-backend.mjs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/fetch-storage-backend.mjs)). `repo` must be `Cache-Control: no-store` (or `no-cache`), so the browser's HTTP cache can never serve a stale `repo` into the retry loop |
| `copyObject(from, to, version)` | Only `repo → overwritten/…`, before every `repo` update | **Atomic with respect to the source check:** under the lock, confirm `hash(repo) == version.etag`, then copy. Return `not_on_latest_version` if it doesn't match |
| `listObjects(prefix)` | `create` lists `""` and requires it to be empty ([builder.rs ~L335](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/repository/builder.rs#L335-L345)). GC and expiry list `chunks`, `manifests`, `snapshots`, `transactions` and `overwritten` | Ids relative to `prefix + "/"`. `createdAt` = mtime (GC's `older_than` uses it). **No lock, temp or sidecar files may appear under the repository root** |
| `getObjectLastModified(path)` | Called on each new snapshot during commit. The commit **aborts if it differs from the snapshot's own timestamp, taken from the browser clock, by more than 600 s** ([session.rs L3346–3360](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/session.rs#L3346-L3360)) | Return the file's mtime. The server clock must be NTP-synced (IBM requires synced clocks across GPFS nodes anyway) |
| `deleteBatch` | Only GC, expiry and spec-1 branch deletion | Not needed in the first increment. Reject it, or keep it unexposed, until GC runs server-side under the lock ([#2545](https://github.com/earth-mover/icechunk/issues/2545)) |

A second clock check: a commit also fails if its snapshot's `flushed_at` (the committing browser's clock) is not strictly later than the parent snapshot's ([session.rs L3286–3298](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/session.rs#L3286-L3298)). Two users whose clocks differ will hit this whenever one commits shortly after the other. The commit is refused, not corrupted, but the UI needs to explain it. See question 3 below.

## 3. Does fcntl + ETag check + temp-file rename on GPFS meet the contract?

**Yes for the cross-node part, with three fixes to the proposed mechanism.**

**Why it is needed.** Icechunk's own local-filesystem backend sets `unsafe_use_conditional_update: false` ([arrow-object-store `lib.rs` ~L1197](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-arrow-object-store/src/lib.rs#L1186-L1205)). `get_put_mode` then turns an `If-Match` update into a plain overwrite ([L559–582](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-arrow-object-store/src/lib.rs#L559-L582)). That is the cause of [#804](https://github.com/earth-mover/icechunk/issues/804), "Commit mechanism on local filesystem storage is not safe under concurrent committers" (still open). With `Storage.newCustom`, core hands `previousVersion` straight to our backend, so the guarantee is the proxy's to keep. #782 is right that #804 doesn't apply, *provided* the proxy honours the condition atomically.

**GPFS evidence:**
- GPFS "guarantees single-node equivalent POSIX semantics for file system operations across the cluster". The only stated exception is atime ([Schmuck & Haskin, FAST '02, §3.1](https://www.usenix.org/legacy/events/fast02/full_papers/schmuck/schmuck_html/)). A `rename(2)` within one directory tree is therefore atomic for a reader on any node: an `open` gets the old or the new inode, never a partial file.
- fcntl advisory locks are coordinated cluster-wide: "Advisory locks are recorded in the Linux kernel on the local node … GPFS maintains an additional structure to accomplish locking across nodes" ([APAR IJ17471](https://www.ibm.com/support/pages/apar/IJ17471)). The Storage Scale admin guide also exposes a per-file fcntl lock limit, `maxFcntlRangesPerFile` (Administration Guide 5.1.1, `mmchconfig` attributes). IBM's product docs don't spell out a formal fcntl contract, so treat this as strong but indirect evidence. **Run the acceptance test across two nodes.**
- The cluster's clocks must be synchronised (Administration Guide, "Clock synchronization"). That supports the `getObjectLastModified` drift check above.
- Apptainer bind-mounts the host's GPFS, so locks taken inside the container go through the host kernel's GPFS module. Each OnDemand session runs one gunicorn gevent worker per container ([kir-rescomp/ood-app-mdv README](https://github.com/kir-rescomp/ood-app-mdv)). Not verified: how fast GPFS releases locks held by a node that has failed (until it is expelled). Ask the cluster admins.

**Fixes to the proposed mechanism:**

1. **Add an in-process lock.** `fasteners` 0.18 implements `InterProcessLock` and `InterProcessReaderWriterLock` with `fcntl.lockf` (`process_mechanism.py`). POSIX record locks are owned by the *process*, so a second thread or greenlet in the same worker "acquires" the lock too, and the first release drops it for both. Under gunicorn's `gevent` worker (the Dockerfile and the OnDemand app), concurrent requests are greenlets in one process. Hold a per-repository `threading.Lock` (gevent-patched) *outside* the fcntl lock.
2. **Use a dedicated lock file outside the repository root**, e.g. `<project>/icechunk.lock`. Don't reuse `MDVProject.lock("write")`: it is held across long h5 and JSON writes, which would block commits needlessly. And nothing may sit in the repo root, because of the empty-root check on `create`. The same applies to temp files: use a sibling such as `<project>/icechunk.tmp/`, on the same fileset (`rename` across GPFS independent filesets fails with `EXDEV`).
3. **Keep the critical section to check-and-rename.** Write and `fsync` the temp file *before* taking the lock. Under the lock, hash the current `repo` (or confirm it is absent for `{}`), compare, then `os.replace(tmp, repo)`. Use the same shape for `copyObject`: hash `repo` under the lock, compare, then write the backup. `fsync` before the rename, so a crash cannot leave a zero-length `repo`.

**What is not needed:**
- A lock for unconditional PUTs (chunks, manifests, snapshots, transaction logs). Their ids are random and never reused, so temp-file + rename is enough.
- A lock on reads: `rename` atomicity covers them.

**Path validation.** Only accept `repo`, `snapshots|manifests|transactions|chunks/<Crockford-base32 id>` and `overwritten/repo.<digits>.<id>`. Answer 404 for `config.yaml` and `refs/…`, and reject everything else. This blocks path traversal and keeps arbitrary files out of the project. Reads need view access; writes need `editable`.

**Other writers.** Python `icechunk` 2.4.1 has no custom storage. Its only writable backend for a folder is `local_filesystem_storage`, which is the unsafe path of #804. Its `http_storage` is read-only. So until Icechunk offers a safe filesystem mode, **Python must not write the repository directly.** Python *reads* through `local_filesystem_storage` are safe. Browser-side `garbage_collect` and `expire_snapshots` must stay off ([#2545](https://github.com/earth-mover/icechunk/issues/2545)), as #782 already decided.

**Acceptance test.** The #804 reproduction is Python and can't use our storage. Port it to Node: N processes, each using the browser build or the napi build with the proxy-backed custom storage, each appending its id to a shared attribute with a conflict/rebase retry loop. Run it against two MDV server processes on **two different nodes** sharing the GPFS folder. Assert that all N ids land and that `ancestry` has N+2 commits. Add a fault-injection case: drop the response to a successful `repo` PUT, and check that the content-hash recovery reports success, not a conflict.

## 4. The WASM build in a module Worker

| Measure | Value | How |
|---|---|---|
| `icechunk_js_bg.wasm` | 4.52 MB raw, **1.53 MB gzip -9, 1.04 MB brotli -q 11** | npm `@earthmover/icechunk@2.4.1` |
| JS glue | 58 KB (`wasm-bindgen/web/icechunk_js.js`) | same |
| Import + compile + instantiate | ~32 ms total; `WebAssembly.compile` 6 ms (V8 lazy tier-up) | Node 26, Apple silicon, file already local |
| `Repository.create` | 13 ms | in-memory custom backend |
| First commit (2 analyses) | 19 ms | same |
| Commit editing one analysis | 1.4 ms | same |
| Re-open + read one analysis | 4.7 ms | same |

Over HTTP, first-open cost is dominated by **downloading about 1 MB of WASM** (cacheable, `immutable` per version) plus the open round-trips: two 404s and a `repo` GET, then the snapshot and a manifest. A commit is about **8 storage calls**, several of them sequential (conditional GET, three or four data PUTs, a HEAD, conditional GET, copy, PUT), so it costs about 5–6 round-trips. That suits small JSON analyses.

The README says the build "runs on the thread that imports it, with no worker threads" and recommends a module Worker for large repositories ([README "Using in the Browser"](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/README.md#using-in-the-browser)). It needs no COOP/COEP headers. Vite needs `optimizeDeps.exclude: ['@earthmover/icechunk']`, a strict CSP needs `'wasm-unsafe-eval'`, and `.wasm` must be served as `application/wasm`. Use `@earthmover/icechunk/web/init` with an explicit `?url` import, so the 1 MB download happens only when a project opens its repository, not on every page load.

Not measured: the same figures inside a real browser Worker, or against the real proxy on GPFS. The Node numbers bound the CPU cost. Network round-trips will dominate.

**Static builds.** A static copy read with `fetchStorageBackend` works for `open` and reads, which made no `listObjects` call in the experiment. The static host must answer **404** (not an SPA fallback `index.html`, not 403) for `config.yaml` and `refs/branch.main/ref.json`, or `open` fails.

## 5. Questions for the Icechunk team ([#772](https://github.com/Taylor-CCB-Group/MDV/issues/772))

Draft, not posted:

1. **Contract confirmation.** For spec-2 repos, is `repo` the only object that receives a non-`undefined` `previousVersion`, and is `copyObject`'s `version` always a precondition on the *source*? Will that stay true in 2.x? Are ETags only ever compared for equality, so a quoted content hash is fine?
2. **Lost-response recovery for custom storage.** The native backends stamp `icechunkwriteid` and read back on conflict, but `Storage.newCustom` receives no write-id. Is re-reading `repo` and comparing a content-hash ETag with the bytes we sent the recommended approach? Or could the write-id be passed in `metadata` for conditional PUTs?
3. **Client clocks.** Commits from browsers fail if `flushed_at` isn't later than the parent's, or drifts more than 600 s from `getObjectLastModified`. With several users on laptops, can a custom backend provide a trusted time for the snapshot? Or is a clock-skew retry (re-flush with `max(now, parent + ε)`) acceptable?
4. **A safe filesystem mode.** Would you take a local-filesystem backend that does conditional updates with an fcntl lock and atomic rename, i.e. a fix for #804? That would let Python tools write the same repository safely, with the same lock as our proxy. Until then, is our reading right that Python must not write a repo that browsers are committing to?
5. **Shared filesystems.** Does the published `fs-stress` binary exercise conditional updates, and is it meaningful to run it on GPFS through a custom storage?
6. **GC and expiry with concurrent writers** ([#2545](https://github.com/earth-mover/icechunk/issues/2545)). Is holding the same exclusive lock that guards `repo` updates enough to make `expire_snapshots` + `garbage_collect` safe?
7. **Root listing.** Besides the empty-root check in `create`, does anything list `""` or assume that only Icechunk objects sit under the root? Could sidecar files (a lock, temp files) live there safely?
8. **Rebase in JS.** `Session.rebase()` always uses `ConflictDetector`. Are there plans to expose `BasicConflictSolver` and `commit(…, rebaseWith)` in the JS API?

## Method

- Read the Icechunk v2.4.1 source (shallow clone of the tag): `icechunk-storage/src/storage.rs` and `readback.rs`; `icechunk/src/asset_manager.rs`, `session.rs`, `repository.rs` and `repository/builder.rs`; `icechunk-arrow-object-store/src/lib.rs`; `icechunk-js/src/storage.rs` and `src/browser/{storage,session}.rs`; `icechunk-js/index.d.ts`, `README.md` and `fetch-storage-backend.mjs`; spec 2.1.
- Ran a throwaway Node script against `@earthmover/icechunk@2.4.1`'s browser build (via `initSync`), with a logging custom backend: create, commit, stale commit + rebase, a same-analysis conflict, and a true two-`Repository` race.
- Read `fasteners` 0.18 (`process_lock.py`, `process_mechanism.py`), MDV's `python/mdvtools/mdvproject.py` (`MDVProject.lock`), the `Dockerfile` gunicorn command, and the kir-rescomp/ood-app-mdv README.
- GPFS: Schmuck & Haskin, FAST '02; IBM APAR IJ17471; IBM Spectrum Scale 5.1.1 Administration Guide (fcntl configuration, clock synchronisation). IBM's current Storage Scale docs have no page stating fcntl/rename semantics outright; that gap is why the two-node acceptance test matters.
