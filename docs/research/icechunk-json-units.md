# Can computed-graph units be versioned in Icechunk ahead of columns?

Research for [#781](https://github.com/Taylor-CCB-Group/MDV/issues/781) (map [#777](https://github.com/Taylor-CCB-Group/MDV/issues/777)). Checked 2026-12-10 against Icechunk **2.4.1** (latest on PyPI, released 2026-11-30; tag [`v2.4.1`](https://github.com/earth-mover/icechunk/tree/v2.4.1), commit `feb61ed`) and MDV `main` at `f38c09e2d`.

## Answer

**Yes.** Nothing in ADR-0024 blocks a JSON-only first step, and Icechunk 2.4.1 does everything it needs with local-filesystem storage, provided commits are serialised as ADR-0023 already specifies.

| Question | Finding |
|---|---|
| Attributes or bytes? | **Bytes in an array for the unit body. Keep group attributes to a small summary.** Every commit rewrites the whole snapshot, and the snapshot holds every node's `zarr.json` inline, attributes included. Attribute storage therefore costs about *(compressed size of all units)* per commit, while array storage costs about *(compressed size of the changed unit)*. Measured: 100 units × 100 KB costs 2.3 MB per edit as attributes and 30 KB per edit as arrays. |
| Arbitrary files in the repo? | **No.** The store accepts only zarr metadata keys and chunk keys. `foo.json` raises `InvalidInputError: invalid zarr key format`. A unit has to be a zarr node. |
| Attribute size limit? | None is documented, and none is enforced in the store code. A 50 MB attribute committed. The real limit is the per-commit cost above. |
| Concurrency | Local-filesystem commits are **not safe**: two commits can both report success while one is lost (docs; upstream issue [#804](https://github.com/earth-mover/icechunk/issues/804), still open). MDV's fasteners/fcntl project lock plus an in-process lock (ADR-0023) is required, not optional. |
| Conflicts | Conflicts are tracked **per node**. Concurrent attribute edits to *different* groups rebase cleanly. Edits to the *same* group fail with `RebaseFailedError`, even when they touch different attribute keys. **So use one group per unit, not one group holding every unit's attributes.** |
| ADR-0024 blockers | **None.** ADR-0024 orders itself before the upgrade script and the zarr loader, and covers only column types. PR #669 left stored-type metadata to arrive with the zarr loader. A JSON-only step uses neither. |
| Data collections | A promising prototype convention (a `meta` group of 1-D arrays queried with DataFusion SQL), but it is premature for MDV's tens-to-hundreds of analyses. The design to copy from it is the *metadata in the same atomic commit as the data*. |
| Browser | It doesn't need to read Icechunk for this. The server reads the snapshot and answers JSON. Note that ADR-0023's statement about the official JS package is out of date (see *Side findings*). |

## 1. Where JSON can live in an Icechunk repo

| Place | What it is | Written per commit | Read cost | Notes |
|---|---|---|---|---|
| Group/array **attributes** (`zarr.json` `attributes`) | `NodeSnapshot.user_data`, "the contents of its zarr.json, stored as a UTF-8 JSON byte string", inline in the snapshot ([snapshot.fbs L141–143](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-format/flatbuffers/snapshot.fbs#L131-L152)) | A **whole new snapshot** on every commit ([spec 2.1, Overview](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#overview): "every new commit creates a new snapshot file"), carrying every node's attributes | Free once the snapshot is loaded; listing every unit is one file read | Good for small, listable summaries |
| **Array chunk** (uint8 bytes of the JSON) | A chunk referenced from a manifest | A new chunk, a new manifest for that array, and a snapshot (the snapshot holds only `zarr.json` plus manifest refs) | Snapshot, then manifest, then chunk | Chunks of 512 bytes or less are inlined in the manifest (`inline_chunk_threshold_bytes`, default 512, [stub](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/python/icechunk/_icechunk_python.pyi#L1736-L1746)) |
| **Commit metadata** (`session.commit(message, metadata={...})`) | `Snapshot.metadata: [MetadataItem]` ([snapshot.fbs L177–179](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-format/flatbuffers/snapshot.fbs#L155-L196)) | Once per commit | `repo.lookup_snapshot(id).metadata`, `repo.ancestry()` | Use it for *who / which unit / why*, not for unit bodies |
| Plain files (`units/x.json`) | Not allowed | — | — | Rejected by the store ([store.rs key parsing](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/store.rs#L1060-L1125); confirmed by experiment) |

Every metadata file is a zstd-compressed flatbuffer ([spec 2.1, binary file format](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/spec-v2-1.md#binary-file-format)), so attribute JSON is compressed, but it is still rewritten whole each time.

### Measured cost (throwaway experiment)

Setup: Icechunk 2.4.1, zarr 3.4.1, local-filesystem storage. Each unit is a group with its JSON in `attrs["doc"]`, or a uint8 array holding the JSON bytes (one chunk, default codecs). 20 commits, each editing one unit. The figures are bytes added to `snapshots/`, `manifests/`, `chunks/` and `transactions/` per commit. The synthetic JSON compresses about 4.3×.

| Units × doc size | Raw JSON | **attrs**: snapshot / per edit | **array**: snapshot / per edit | Repo size after 20 edits (attrs / array) |
|---|---|---|---|---|
| 10 × 10 KB | 0.1 MB | 23 KB / 23 KB | 1.2 KB / 4.0 KB | 0.51 / 0.13 MB |
| 100 × 10 KB | 1 MB | 231 KB / 231 KB | 6.4 KB / 9.2 KB | 4.9 / 0.48 MB |
| 100 × 100 KB | 10 MB | 2.3 MB / 2.3 MB | 6.4 KB / 30 KB | 48 / 2.9 MB |
| 1000 × 10 KB | 10 MB | 2.3 MB / 2.3 MB | 57 KB / 60 KB | 49 / 3.9 MB |

Readings:
- **attrs:** both the per-commit cost and the snapshot size grow with the *total* stored JSON, whatever was edited. History grows by commits × total.
- **array:** the snapshot grows only with the *number* of units, at about 57 bytes per node compressed. The per-edit cost tracks the edited unit.
- History never shrinks on its own. Reclaiming it takes `expire_snapshots` followed by `garbage_collect` ([expiration](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/understanding/expiration.md)). GC run while writers are active has an open data-loss report ([#2545](https://github.com/earth-mover/icechunk/issues/2545)), so GC must also take the project lock.

### Recommended layout for a first step

```
/computed/units/<unit-id>/            group; attrs = small summary (kind, name, schemaVersion, inputs, digest)
/computed/units/<unit-id>/doc         uint8 array, 1 chunk = the unit's JSON (utf-8)
/project/{datasources,views,state}    same pattern later for the JSON history ADR-0023 §2 moves here
```

- Writing one unit dirties one group and one array, so concurrent edits to different units rebase cleanly (experiment; conflict kinds in [conflicts/mod.rs](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk/src/conflicts/mod.rs#L20-L50)).
- Listing and graph wiring read only the snapshot (summaries). Opening a unit fetches one chunk.
- Per-unit history comes from `repo.ancestry()` plus `repo.diff(...)`, whose `updated_groups` and `updated_arrays` name the touched units ([Diff stub](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/python/icechunk/_icechunk_python.pyi#L1984-L2040)). Commit `metadata` records the unit id and the author.
- If an array is rewritten with a different length, `create_array(..., overwrite=True)` replaces its metadata, which is a node update. The experiment did exactly this on every edit.

The unit/addressing question itself is [#782](https://github.com/Taylor-CCB-Group/MDV/issues/782). This layout works for "one unit per analysis" and for "one unit per node" alike.

## 2. Minimal server surface

| Piece | Today | Needed |
|---|---|---|
| Dependency | `icechunk` is absent from `python/pyproject.toml` and `uv.lock`. `zarr` is locked at 3.4.1, and Python is `>=3.12,<3.14` | `icechunk>=2.4,<3` (requires `zarr>=3.1.0` and Python `>=3.12`, [PyPI](https://pypi.org/project/icechunk/2.4.1/)), so it is compatible with the current lock |
| Storage | — | `icechunk.local_filesystem_storage(<project>/repo.icechunk)`. This does not work on native Windows ([storage guide](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/guides/storage.md#filesystem-storage)), as ADR-0023 already records |
| Commit lock | `MDVProject.lock("write")` = `fasteners.InterProcessReaderWriterLock(<project>/lock)` (`python/mdvtools/mdvproject.py` L325, L452). It covers processes, not threads or greenlets | Take the in-process lock, then the project write lock. Open a writable session *inside* the lock (so it is based on the latest snapshot) and commit. On `ConflictError`/`RebaseFailedError`, report rather than overwrite (ADR-0023 *Consequences*). Run GC under the same lock |
| Endpoints | `computed_graph` is a property on `MDVProject` written through `/save_state` (`python/mdvtools/mdvproject.py` L378–400) | `GET /computed/units` (summaries from the snapshot), `GET /computed/units/<id>` (body), `PUT /computed/units/<id>` (validate, lock, commit; return the snapshot id), `DELETE …`. Later: `GET …/<id>/history`. Every route uses the existing `editable` access checks |
| Browser | Reads `computed_graph` from state | Plain JSON over HTTP. No Icechunk in the browser |
| Projects without a repo | — | Create the repo lazily on first unit write. h5 projects are unaffected, because columns stay in h5 until ADR-0023's upgrade |

Footprint: one new module (repo open/create, a locked commit helper, unit read/write) and four routes. It adds no column or DataLoader changes.

## 3. Does ADR-0024 block a JSON-only step?

**No.**
- ADR-0024's own status line orders it "before ADR-0023's upgrade script and zarr loader" ([ADR-0024](../adr/0024-one-column-type-contract-built-on-zarr-data-types.md)). JSON units are neither.
- [PR #669](https://github.com/Taylor-CCB-Group/MDV/pull/669) (merged) built the shared type tables. It explicitly defers "new `storedType`/`encoding` metadata fields … should arrive with the zarr loader." Its only other open item is the remaining `columnTypeHelpers.ts` regexes. Both are column concerns.
- ADR-0023 itself is still **proposed**. A JSON-only step is a cheap way to exercise its lock and commit rules (§3 of the ADR) before columns depend on them, which is what [#772](https://github.com/Taylor-CCB-Group/MDV/issues/772) asks for ("start implementing icechunk for *something*").
- The one interaction to watch: ADR-0024 moves category lists out of `datasources.json` into the store. If `datasources.json` history later moves into the repo (ADR-0023 §2), store its body as array bytes, as above, because it can be large (#643).

The project JSON history utility ([#557](https://github.com/Taylor-CCB-Group/MDV/pull/557), `python/mdvtools/scripts/project_json_history.py`) copies files into `history/<rev>/` and has open hardening work ([#563](https://github.com/Taylor-CCB-Group/MDV/issues/563): permissions, restore atomicity, concurrency). Icechunk's atomic commits cover #563's atomicity and concurrency items once commits are locked. The permissions item remains: ADR-0023 already notes the umask and setgid needs.

## 4. Data collections

- Raised by an Icechunk team member in [#772](https://github.com/Taylor-CCB-Group/MDV/issues/772). The linked [blog post](https://www.earthmover.io/blog/icechunk-agentic-single-cell) (2026-10-29) does not describe collections. It shows per-step commits whose "commit metadata record parameters and details of the step", which is directly analogous to computed units.
- The concept comes from Earthmover's whitepaper *Level 2 Data Collections in Zarr / Icechunk* (not public that I could find). The open prototype is Development Seed's [`zarr-datafusion-search`](https://github.com/developmentseed/zarr-datafusion-search): "each metadata 'field' [is] a 1-dimensional array in a root group named `meta`", queried with DataFusion SQL through a `ZarrTable` provider. It is labelled a prototype, and "these conventions may change".
- **Relevance to MDV:** it is a columnar index *inside* the repo, so index and data commit atomically. For finding analyses ("units that read datasource X", "screens of op Y"), the same effect is available more cheaply from the summary attributes in §1, which are already in the snapshot. Adopting the `meta`-arrays convention would be worthwhile only if analyses grow to thousands, or need SQL from outside MDV.

## 5. Questions for the Icechunk team (#772)

Not posted. Candidate questions:

1. **Small JSON documents:** is "group attrs for a summary, a single-chunk uint8 (or variable-length bytes/string) array for the body" the layout you would recommend? Is there a better-supported place for JSON documents (for example, the `extra` fields from design doc [015](https://github.com/earth-mover/icechunk/blob/v2.4.1/design-docs/015-extra-data-in-manifests-and-snapshots.md))?
2. **Snapshot growth:** are there plans for snapshots that don't rewrite every node's `zarr.json` per commit, or guidance on how many nodes and attribute bytes a snapshot comfortably holds?
3. **Local filesystem plus external lock:** if every committer holds an exclusive fcntl lock around open-session-to-commit, is local-filesystem storage then safe? Does [#804](https://github.com/earth-mover/icechunk/issues/804) have a planned fix?
4. **Shared filesystems (GPFS/Lustre/NFS)**, the Open OnDemand case in #772: what does the `fs-stress` binary published with each release ([workflow](https://github.com/earth-mover/icechunk/blob/v2.4.1/.github/workflows/fs-stress-release.yaml)) test, and should we run it on the cluster's GPFS?
5. **Conflict granularity:** could same-group attribute edits to *different keys* ever be auto-merged by a solver, or is one-node-per-unit the intended pattern?
6. **Data collections:** is there a public spec or the whitepaper, and is the `meta` 1-D-array convention expected to land in Icechunk or zarr-python, or stay in `zarr-datafusion-search`?
7. **Compute-cache pattern** (from our comment on #772): recommended ways to keep the computation description as the source of truth while derived outputs sit in a size-bounded cache inside, or next to, the repo. Options include a separate branch, a separate repo, and expiration and GC policy.
8. **GC safety:** until [#2545](https://github.com/earth-mover/icechunk/issues/2545) is fixed, is holding our commit lock during `garbage_collect` enough?

## Side findings

- **ADR-0023 is out of date on browser access.** It says the official `@earthmover/icechunk` package "documents browser access only for S3-compatible hosting". The current docs ([icechunk-js reference](https://github.com/earth-mover/icechunk/blob/v2.4.1/icechunk-python/docs/docs/reference/icechunk-js.md#browser)) list a WebAssembly build with **fetch storage for read-only HTTP(S) repositories**, so a future browser loader could use the official package. npm `latest` is 2.4.1.
- Icechunk logs a warning on every local-filesystem open ("not safe for concurrent commits"). Expect it in server logs.

## Method

- Read the Icechunk v2.4.1 source and docs (shallow clone of the tag): spec 2.1, `snapshot.fbs`, `store.rs`, `conflicts/mod.rs`, the storage, configuration and expiration guides, the Python stubs, and the changelog.
- Ran a throwaway script under `uv` (Icechunk 2.4.1, zarr 3.4.1, Python 3.12) for the cost table, key rejection, the conflict behaviour, a 50 MB attribute, and commit metadata.
- Read MDV ADR-0023 and ADR-0024, PRs #557 and #669, issues #563, #772 and #782, `python/pyproject.toml`, `python/uv.lock`, and `python/mdvtools/mdvproject.py`.
