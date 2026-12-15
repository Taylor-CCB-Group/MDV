# What Icechunk asks of a custom storage, and what the object proxy must guarantee

Research for [#791](https://github.com/Taylor-CCB-Group/MDV/issues/791), behind
[ADR-0033](../adr/0033-serve-the-project-repository-through-a-generic-object-proxy.md). Checked
2026-12-11 against Icechunk **2.4.1** (tag
[`v2.4.1`](https://github.com/earth-mover/icechunk/tree/v2.4.1); npm `@earthmover/icechunk@2.4.1`),
by reading the source and logging every call a `Storage.newCustom` backend received from the browser
build. Source links point at that tag.

## Only `repo` is updated conditionally

In a spec-2 repository every object except `repo` is written once, under a fresh random id
([spec 2.1](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#file-layout)).

| Path | Written with |
|---|---|
| `repo` | **Create:** `putObject` with `previousVersion = {}`. **Update:** `copyObject(repo → overwritten/…, version)`, then `putObject(repo, previousVersion = {etag})` ([`write_repo_info`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L1837-L1880)) |
| `overwritten/repo.<inverted-ms>.<random>` | `copyObject` from `repo`, conditional on the **source's** ETag. The destination is always new |
| `snapshots/`, `manifests/`, `transactions/`, `chunks/<id>` | `putObject` with no `previousVersion`. Chunks of 512 bytes or less are inlined in manifests |
| `config.yaml`, `refs/…` | Spec 1 only. Spec 2 reads them on `open` to detect a spec-1 repository, and needs a 404 |

`previousVersion` has three shapes ([README](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/README.md#custom-storage-backends)):
`undefined` overwrites, `{}` creates only if absent, and `{etag}` replaces only if the ETag still
matches. A failed condition returns `{kind: 'not_on_latest_version'}`. Treating `{}` as "no
condition" breaks concurrent `create`.

A commit writes its data objects, then loops in `update_repo_info`
([L926–1000](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/asset_manager.rs#L926-L1000)):
read `repo`, refuse with `Conflict` if the branch moved, else try the conditional copy and put. In
a real two-writer race the loser's `copyObject` got `not_on_latest_version`, it re-read `repo` and
failed with `Conflict`, leaving its data objects behind as garbage. Rebase is not automatic: the
caller runs `session.rebase()` and commits again. A small commit is about 8 storage calls.

## What the ETag of `repo` must be

Icechunk treats ETags as opaque and only the backend compares them
([`VersionInfo`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-storage/src/storage.rs#L115-L140)).
For `repo` the ETag must differ whenever the content differs, be the same on every node, and come
from the bytes actually served or replaced. A content hash meets all three: every update embeds a
random backup path and a timestamp, so equal bytes never recur. mtime+size (per-node clocks, ticks)
and inode numbers (reused after `rename`) do not, and neither does Werkzeug's default ETag.

**Lost responses.** The native S3/GCS/Azure backends stamp conditional writes with a write id and
read back after a lost response
([`readback.rs`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-storage/src/readback.rs#L1-L60)).
Custom storage gets none of that. With a content-hash ETag the client can recover itself: after a
network error on a `repo` PUT, re-read `repo` and compare its ETag with the hash of the bytes sent.

## Other calls

| Call | Requirement |
|---|---|
| `getObjectRange` | Ranged GET. A missing object must throw an error whose message contains `ObjectNotFound` ([`js_storage_error`](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/src/storage.rs#L46-L56)) |
| `getObjectConditional` | Every read of `repo`. `If-None-Match` → 304. `repo` must not be cached by the browser |
| `listObjects` | `create` lists `""` and requires it empty ([builder.rs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/repository/builder.rs#L335-L345)), so no lock or temp files under the root. GC uses `createdAt` |
| `getObjectLastModified` | The file's mtime. A commit aborts if it is more than 600 s from the committer's clock ([session.rs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/session.rs#L3346-L3360)) |
| `deleteBatch` | Only GC, expiry and spec-1 branch deletion. Keep GC off while others commit ([#2545](https://github.com/earth-mover/icechunk/issues/2545)) |

A commit also fails if its snapshot time is not later than its parent's
([session.rs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/session.rs#L3286-L3298)),
so clients with skewed clocks see refused commits, not corruption.

## Locking on GPFS

Icechunk's local-filesystem backend turns `If-Match` into a plain overwrite
([lib.rs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-arrow-object-store/src/lib.rs#L559-L582)),
which is [earth-mover/icechunk#804](https://github.com/earth-mover/icechunk/issues/804). With custom
storage the condition reaches our backend, so the guarantee is ours to keep.

- GPFS gives "single-node equivalent POSIX semantics" across nodes
  ([Schmuck & Haskin, FAST '02](https://www.usenix.org/legacy/events/fast02/full_papers/schmuck/schmuck_html/)),
  so `rename` is atomic for readers on any node, and fcntl locks are coordinated cluster-wide
  ([APAR IJ17471](https://www.ibm.com/support/pages/apar/IJ17471)). IBM doesn't state the
  combination outright, hence a two-node acceptance test.
- POSIX record locks belong to a process, so they don't exclude threads or gevent greenlets in one
  gunicorn worker (`fasteners` 0.18 uses `fcntl.lockf`). An in-process lock is needed as well.
- `MDVProject.lock` is held across long h5 and JSON writes, so the proxy needs its own lock file.
  Temp files must sit on the same fileset as the root, since `rename` across GPFS filesets fails
  with `EXDEV`.
- Unconditional writes and reads need no lock: their ids are never reused, and `rename` covers
  readers.

## The WASM build

`icechunk_js_bg.wasm` is 4.5 MB raw, 1.5 MB gzip and 1.0 MB brotli. It compiled and initialised in
about 30 ms in Node, and a commit editing one small analysis took about 1.4 ms over an in-memory
backend, so network round-trips dominate. It runs on the importing thread; a module Worker is the
recommended home ([README](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-js/README.md#using-in-the-browser)).
It needs no COOP/COEP, but Vite needs `optimizeDeps.exclude`, a strict CSP needs
`'wasm-unsafe-eval'`, and `.wasm` must be served as `application/wasm`. A static copy of a
repository can be read with `fetchStorageBackend` if the host answers 404 for `config.yaml` and
`refs/…`.
