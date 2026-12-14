# The browser owns Icechunk, through a generic object proxy on the server

**Status:** proposed (2026-12-14). Supersedes ADR-0023's "the server serialises commits" (the
third bullet under its decision 3) and its consequence that the fcntl write lock serialises
commits. The rest of ADR-0023 stands: one repository per project, source stores read and never
written, every write through a server endpoint that checks permissions, and h5 retirement.

## Context

ADR-0023 put everything MDV writes into a per-project Icechunk repository, with the server
making every commit under the project's fcntl lock plus an in-process lock. The first data to go
into the repository is the computed graph: **analyses**, one group each
([#782](https://github.com/Taylor-CCB-Group/MDV/issues/782)). Analyses are edited and validated in
the browser, and the same will be true of v2 views
([#792](https://github.com/Taylor-CCB-Group/MDV/issues/792)).

Two facts shaped this decision:

- **Icechunk's local-filesystem backend is unsafe under concurrent committers**
  ([earth-mover/icechunk#804](https://github.com/earth-mover/icechunk/issues/804)). It turns the
  conditional update its commit protocol depends on into a plain overwrite, so two commits can both
  report success while one is lost. A server-side commit lock only helps if every committer takes
  it, and Python's `icechunk` 2.4 has no other way to write a folder.
- **`@earthmover/icechunk` (WASM) accepts a custom storage backend** and hands it each write's
  precondition. In a spec-2 repository only one object, `repo`, is ever updated conditionally; every
  other object is written once under a fresh random id. The research for
  [#791](https://github.com/Taylor-CCB-Group/MDV/issues/791)
  ([icechunk-object-proxy-contract.md](../research/icechunk-object-proxy-contract.md)) confirmed this
  against Icechunk 2.4.1, including a real two-writer race.

Projects live on GPFS under Open OnDemand, with one MDV container per session, so several servers
can write one repository at once.

## Decision

1. **The browser makes commits.** It runs `@earthmover/icechunk` with a custom storage whose calls
   go to the server. Icechunk's commit protocol, conflict detection and rebase run in the browser.
2. **The server is a generic object proxy over the repository folder.** It stores and serves bytes,
   checks permissions (reads need project access, writes need `editable`), and keeps one guarantee:
   the conditional update of `repo` is atomic against every other writer. It never parses Icechunk
   objects, so analyses, v2 views and anything else in the repository share it.
3. **The proxy's contract:**
   - Keys are limited to Icechunk's spec-2 layout. The spec-1 names `open` probes for read as
     absent.
   - Ranged GET, HEAD (modification time), list, delete (never `repo`), and copy.
   - PUT with `If-None-Match: *` creates only if absent. PUT with `If-Match` replaces `repo` only if
     its content hash still matches. An unconditional PUT to `repo` is refused.
   - Copy is conditional on the source's content hash, and never overwrites its destination.
   - `repo`'s ETag is a hash of its bytes, the same on every node and never reused, and `repo` is
     served `no-store`.
   - Every write goes to a temporary file outside the repository root, is fsynced, and is renamed
     into place. Lock and temporary files sit beside the root, never in it, because
     `Repository.create` requires an empty root.
   - The compare-and-swap takes an in-process lock (greenlets and threads), then an fcntl lock on a
     dedicated lock file (processes and nodes). The critical section is only "check, then rename".
4. **The browser recovers lost responses.** Custom storage gets none of Icechunk's own lost-write
   recovery. After a network error on a `repo` write, the browser re-reads `repo` and compares its
   ETag with the hash of the bytes it sent. It never retries a conditional write blindly.
5. **Python doesn't write the repository for now.** Until Icechunk ships its fix for #804 (expected
   soon, per the Icechunk team on [#772](https://github.com/Taylor-CCB-Group/MDV/issues/772)), only
   the proxy writes. Python may read. When the fix lands, Python writes through it, the proxy's
   compare-and-swap moves to the same mechanism so that every writer excludes every other, and this
   ADR is amended. This is a short-term restriction, not a direction.

## Considered options

- **Commit on the server under its lock (ADR-0023).** Needs a Python writer that honours the
  condition, which doesn't exist until #804 is fixed. It also puts analysis validation in two
  places, when the analyses are edited and checked in the browser.
- **Serve the repository with Icechunk's HTTP storage.** That backend is read-only.
- **Object storage (S3, MinIO) with native conditional writes.** It's correct, but it's a new
  service for every deployment, and the OnDemand deployments have GPFS.
- **Use `MDVProject.lock` for the compare-and-swap.** It's held across long h5 and JSON writes, which
  would stall commits, and the lock file would have to sit in the project folder, not in the
  repository root.

## Consequences

- **GPFS:** fcntl locks are coherent across nodes and `rename` is atomic for readers on any node,
  but IBM doesn't document the combination outright. A two-node run of the race test is the
  acceptance gate before anything writes a repository on GPFS (S2 in
  [#796](https://github.com/Taylor-CCB-Group/MDV/issues/796)). Every server writing one repository
  has to lock on the same filesystem. That holds on GPFS, but not between a Docker Desktop container
  and its macOS host.
- **Clocks:** Icechunk refuses a commit when the browser's clock is more than 10 minutes off the
  server's file times, or when the new snapshot isn't later than its parent. Those commits fail
  loudly, and the UI has to explain them.
- **Known limitations:**
  - Python doesn't see analyses yet: `merge_projects`, `delete_datasource`, `soft_delete_column` and
    the project JSON history ignore them.
  - Static builds can read a copied repository but can't save.
  - Garbage collection and snapshot expiry stay off, so a lost race leaves unreferenced objects
    behind.
- **The jobs ADR amendments** ([#666](https://github.com/Taylor-CCB-Group/MDV/pull/666)) assume the
  server commits under fcntl plus an in-process lock. That lock is now the proxy's, and server-side
  commits wait for the #804 fix.
- `icechunk` is not yet a Python dependency, contrary to ADR-0023's consequence. It becomes one when
  Python reads analyses or writes the repository.
