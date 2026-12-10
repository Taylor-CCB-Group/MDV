# How `computed_graph.json` is read, written and referenced today

Research for #780 (map #777). Sources: `main` at `3739545c6` and PR #739's branch
`claude-pjt/distracted-morse-110305` at `6a5af713f` (merge base `a15ae4df7`). References are
`path:line` on `main` unless marked **[#739]**. The file itself landed in #736.

## Decision-relevant facts

1. **One file, whole-graph replace, client-authored.** The browser holds the entire graph in
   memory and sends all of it with every `/save_state`. The server checks only the outer shape,
   then overwrites the file. Nothing merges, locks or detects a stale write. A second session that
   saves later silently drops nodes the first one added.
2. **The graph saves only when a view saves.** It rides on `getState()`, so a graph edit counts as
   an unsaved change to the current view. Deleting a view also saves the in-memory graph, and
   leaves that view's nodes in place.
3. **All-or-nothing load.** One invalid node, a cycle, a key conflict or a newer `schemaVersion`
   anywhere in the file empties the whole runtime graph. Saving is then disabled, so the stored
   file is not overwritten.
4. **The only project-wide invariants are namespaces.** Node ids must be unique across the
   project. Derived table names share a namespace with stored datasources. The check that a
   column has one producer runs over the whole graph. These are what a split must keep.
5. **Views name nodes in two ways, both by bare id or name.** A layer's host id is
   `computed:<nodeId>`, and a pane or chart group is keyed by the derived table's name. A unit
   prefix or namespace on ids would need a migration of saved views.
6. **Natural unit = connected component.** Group nodes by `node` edges, plus nodes that write the
   same derived table. #739's chain (patchGrid → zonalStats → anchorScreen) is one component. A
   per-view split does not fit, because tables are shared and pruning already scans every view.
7. **Python already misses the file in places.** The JSON history snapshot leaves it out.
   `merge_projects`, `delete_datasource` and `soft_delete_column` ignore it.

## Lifecycle

| Step | Where | What happens |
| --- | --- | --- |
| Fetch | `src/modules/projectRuntime.ts:63-70` | Fetched alongside `datasources.json`, `state.json` and `views.json`. `fetchOptionalJson` (`:31-41`) returns `undefined` on a 404 and `null` on other errors. The result is put on `config.computed_graph`. |
| Serve | `python/mdvtools/server.py:324-340`, `serverlite.py:109-113` | Generic `/<file>.json` route; there is no dedicated endpoint. |
| Construct | `src/charts/ChartManager.js:306` → `src/computed/projectComputedApp.ts:16-23` | `ComputedGraphRuntime.load(stored)`; an error only logs a warning. `ProjectComputed(…, stored !== undefined)` remembers whether a file existed. |
| Parse | `src/computed/graphRuntime.ts:87-100`, `computedSpec.ts:256-271` | Checks run in order: version first, then shape, `evaluationOrder` (missing nodes and cycles), `derivedDataSources` (key agreement), then `checkReads`. Any failure gives an empty graph and sets `loadError`. |
| Compute | `derivedDataSources.ts:248-265`, `ChartManager.js:789` | Lazy. `prepareView` binds only the derived tables named in `viewData.dataSources`, and layers acquire their own tables (`src/react/spatialdata/computed_element_layers.ts:103-122`). |
| Edit | `graphRuntime.ts:107-136` | `addNode`, `replaceNode`, `setParams` and `removeNode` re-run `parseComputedGraph` on the whole graph and throw if it fails. |
| Dirty | `src/charts/ViewManager.ts:556-561` | `hasUnsavedChanges` deep-compares `computed_graph` with the last saved state. |
| Serialise | `ChartManager.js:1270-1314`; `derivedDataSources.ts:205-210` | `getState()` adds `computed_graph: computed.savedGraph()`. It is `undefined` if there is a `loadError`, or if no file ever existed and there are no nodes. Derived tables are skipped in `updatedColumns` (`:1271`). |
| POST | `src/react/ProjectStateHandler.tsx:25-37` | `/save_state` gets the whole state. If the reply lacks `computed_graph_saved`, a warning says the server is too old. |
| Route | `server.py:461-482`, `serverlite.py:183-192` | `project.save_state(state)`. No lock is taken. Any exception returns `{success:false}`. |
| Validate | `python/mdvtools/mdvproject.py:2476-2478` → `:392-402`, `:249-270` | Runs before anything is written. Requires a dict, an int `schemaVersion` ≥ 1, a `nodes` list and unique non-empty string ids. Refuses a lower `schemaVersion` than the stored one. |
| Write | `mdvproject.py:2504-2505` → `:387-390` → `save_json` `:3063-3074` | Written last, after the view, columns and metadata. Uses an atomic temp file and rename (`save_json_atomic`), with no inter-process lock. `self._lock` (`:325`, `:452`) is not used by `save_state`. |
| Ack | `mdvproject.py:272-280` | Replies `computed_graph_saved: true` when a graph was sent. |
| Export | `mdvproject.py:2412` (static copytree), `dbutils/project_manager_extension.py:367` (zip) | Copied with the folder. A static build loads it read-only (`ProjectStateHandler.tsx:23`). |

Python tests: `python/mdvtools/tests/test_computed_graph.py`. They cover the round trip, a missing
key leaving the file alone, an invalid graph failing the whole save, and refusal of an older
`schemaVersion`.

**Not covered by the server:**

| Gap | Ref |
| --- | --- |
| `project_json_history.py` snapshots only datasources, views and state | `python/mdvtools/scripts/project_json_history.py:30` |
| `merge_projects` does not copy or prefix the extra project's graph | `python/mdvtools/conversions.py:1393` onward (no `computed` reference) |
| `delete_datasource` leaves nodes that read the deleted datasource | `mdvproject.py:1588-1603` |
| `soft_delete_column` scans views only, not node inputs | `mdvproject.py:590` |
| A new stored datasource can take a derived table's name; `addDerivedDataSource` then throws | `ChartManager.js:694-706` |
| No conflict detection: the client's whole graph replaces the file | `mdvproject.py:2504` |

## File shape

`ComputedGraphSchema = { schemaVersion, nodes: ComputedNodeSpec[] }` (`computedSpec.ts:130-133`),
where `COMPUTED_GRAPH_SCHEMA_VERSION = 1` (`:122`). It is still 1 on **[#739]** (`computedSpec.ts:122`).

| Field | Scope | Ref |
| --- | --- | --- |
| `schemaVersion` | File envelope: one value for every node | `:131` |
| `node.id` | Unique across the project; any node can be the end of an edge | `:103`, comment `:124-129` |
| `op`, `opVersion`, `params`, `label` | Per node | `:105-110` |
| `inputs` (`column`, `columns`, `rows`, `frame` → datasource name; `domain` → datasource plus chart id or gate id; `raster`, `regions` → region key; `node` → node id) | Edges to project datasources, to regions, to view charts (`selection.chartId`) or to other nodes | `:17-21`, `:32-65` |
| `output` (`columns` on a stored datasource; `datasource` / `element` → table name + key) | Writes into the shared datasource namespace | `:76-100` |
| `live.filters` (`snapshot` / `follow`) | `follow` reads the *session's* current filter on the input table | `:113` |
| `materialised` | Reserved for ADR-0023; never set today | `:115-117`, `docs/design/computed-columns.md:384` |

Graph-wide rules enforced by `parseComputedGraph`:

- no cycles or missing nodes (`evaluationOrder`, `:297-315`);
- the writers of one derived table agree on its key (`derivedDataSources`, `:169-184`);
- one producer per `datasource.field` (`checkReads`, `:212-215`);
- a read by name of a derived table or computed column must also reach its producer through
  `node` edges (`:230-248`).

**[#739]** adds one more rule: every read of a derived table must reach the node that makes its
key column, its "base" (`computedSpec.ts:207-246`). Because the version was not bumped, a
graph saved on `main` that breaks this rule now loads as invalid, and saving is then disabled.

## How nodes are referenced

| Referrer | Form | Stored in | Ref |
| --- | --- | --- | --- |
| Spatial layer (render stack host entry) | `hostLayerId: "computed:<nodeId>"` | chart config in `views.json` | `src/react/spatialdata/host_overlay_ids.ts:80-89`; read by `computed_element_layers.ts:76-86` |
| View pane / chart group | `viewData.dataSources[<derived name>]`, `initialCharts[<derived name>]` | `views.json` | `ChartManager.js:789`; `nodeReferences.ts:48` |
| Legacy computed field | `computed:<node>:<output>` | chart config | `computedSpec.ts:287-290`. `computedFieldName` has no caller outside its own module. |
| Another node | `inputs.*: { kind: "node", node }`; by-name reads of derived tables | the graph | `computedSpec.ts:64`, `:230-248` |
| Chart-local node (cross-PCF) | Built from chart config on each render and run with `useComputedNode`; **never added to the graph** | chart config | `src/spatial_stats/CrossPcfChartComponent.tsx:31`, `src/computed/useComputedNode.ts` |
| Domain input | `{ kind: "selection", chartId }` names a chart in a view | node input | `src/spatial_stats/domainSourceRef.ts:11,41` |
| Workspace (v2) views | Not implemented on `main`. ADR-0028 says a view names derived tables by name and holds no graph. | — | `docs/adr/0028-…md:39-41` |

`referencedNodes` (`nodeReferences.ts:38-59`) finds the nodes a view uses. It walks every string
in `initialCharts` looking for the `computed:` prefix, takes the writers of each pane's table,
and then follows `node` edges upstream.

## Removing nodes (`pruneNodes`)

| Rule | Ref |
| --- | --- |
| Pruning starts only when a layer is removed from the spatial layer dialog. It takes the `computed:` host entries under the removed entry. | `src/react/components/SpatialLayerDialogComponent.tsx:909-920` |
| Uses are checked against the current view as it is now and every other view **as saved**, each fetched with `viewLoader`. If any view cannot be read, nothing is removed. | `pruneNodes.ts:17-29`, `:38-48` |
| Candidates are the removed nodes plus everything upstream of them. A node that something else still uses stays, and so does everything it reads. Removal goes downstream first. | `nodeReferences.ts:67-111` |
| **[#739]** Nodes that *read* a candidate (zonal stats, the screen) are added to the candidates. | `nodeReferences.ts:85-94` [#739] |
| `removeNodes` deletes the nodes, then unbinds and unregisters each derived table left with no writer. | `derivedDataSources.ts:272-300` |
| A table still shown as a pane is kept registered. | `ChartManager.js:716` |
| A node whose first result fails during `create` is removed. | `derivedDataSources.ts:306-320` |
| **[#739]** `usedByOtherViews` and `removeScreen`: removing a screen is refused while another saved view uses it, or while any view cannot be read. | `pruneNodes.ts:35-48`, `ui/patchStats.ts:355-376` [#739] |
| Nodes are **not** pruned when a view is deleted, when a pane is closed, or when a datasource is deleted. | `ViewManager.ts:421-436`, `mdvproject.py:1588` |

## Where nodes are created

| Creator | Ref |
| --- | --- |
| Patch-grid layer added to a spatial chart. The node is added immediately and kept even if the view is never saved; it then exists only in memory. | `src/computed/ui/patchGridLayer.ts:12-39` |
| Patch-grid dialog (`computed.create`) | `src/computed/ui/PatchGridDialog.tsx:136-155` |
| **[#739]** Zonal stats (one node per patch node, edited in place) and the anchor screen | `ui/patchStats.ts:180-226`, `ui/PatchStatsPanel.tsx:474` [#739] |
| Ops registered: `crossPcf` and `patchGrid` on `main`; `zonalStats` and `anchorScreen` added on **[#739]** | `projectComputedApp.ts:8`; `:10` [#739] |

Ids and names are made unique against the whole graph and against `cm.dsIndex`, using
`uniqueName(…, n => computed.runtime.spec(n) …)` (`patchGridLayer.ts:22-24`, `PatchGridDialog.tsx:136-137`).

## What #739 changes

| Area | `main` | **[#739]** |
| --- | --- | --- |
| Writers per derived table | Exactly one, otherwise an error (`derivedDataSources.ts:88-91`) | Many, joined on the key. The "base" writer makes the rows, and the store is written once every writer has settled (`derivedDataSources.ts:57-61`, `:235`) |
| Inputs | No `raster` resolver | `raster` is resolved by **region key → first datasource listing it** (`appInputEnv.ts:18-26`). Keyed by store URL, coordinate system, element, channel and level (`:28-40`). |
| By-name reads | Read the store | Read the writers' runs via `env.derived` (`graphRuntime.ts:62-65`) |
| Graph validity | — | Adds the base-writer reach rule, without a version bump |
| Pruning | Upstream only | Adds downstream readers, plus `usedByOtherViews` |
| Registrations | — | A module-level `observable.box` counter acts as a stand-in for `ProjectData` (`derivedDataSources.ts:28-40`) |
| Docs | — | `computed-columns.md:919-922` lists "One graph file per project" as an open question, to settle with Icechunk |

There are no Python or storage changes on #739.

## Relation to ADR-0028 and `ProjectData`

- **ADR-0028** (proposed). A view does not contain the graph and refers to derived tables by name
  (`docs/adr/0028-…md:39-41`). One document per view would let "a save commit a view and the
  computed graph together" (`:84-88`). Splitting the graph is an open question owned by
  xinaesthete (`:100-106`). The candidate splits are one file per node or group of nodes, by
  owner, or Icechunk; a per-view split "doesn't fit".
- **`datasource-model.md`**:
  - `ProjectData.DataSourceOrigin` has `{ kind: "derived"; node: string }`. That is a single node
    id, but #739 allows several writers per table. Pointing at the base node, or at the unit,
    would be more accurate (`docs/design/workspace/datasource-model.md:70-74`).
  - The workspace save must write the graph and refuse to overwrite one it couldn't read
    (`:206-209`).
  - "Shouldn't stay one big file" (`:210-214`).
  - Layer-only use of a derived table should take its references from the graph, not the view
    (`:197-202`).
- **#773** changes the saved `raster` ref to name a store, not just a region key. That is a schema
  change that needs a migration, so it should land with or after the storage decision.
- **#774** is runtime-only (binding filtered rows). It touches storage only through
  `live.filters: "follow"`, which ties a node's result to the session's filter state, not to
  anything saved.

## Per-project vs per-analysis

| Item | Scope today | Note |
| --- | --- | --- |
| `schemaVersion` | per project (file) | Would become per unit |
| Node id namespace | per project | View references are bare ids (`computed:<id>`) |
| Derived table name namespace | per project, shared with stored datasources | Views key panes by this name |
| Inputs naming stored datasources, columns and region keys | per project (project data) | Several units may read the same datasource |
| Region key → store resolution | per project (`regionStore`) [#739] | #773 |
| A chain linked by `node` edges and shared table writes (patchGrid → zonalStats → anchorScreen) | per analysis | The candidate unit |
| `live.filters: follow`; `domain.selection.chartId` | per view or session | Not storable state; chart-local nodes stay out of the graph |
| `materialised` | per node | Lives in Icechunk once ADR-0023 lands |

## What breaks or must change if the graph is split into units

| # | Today | Change needed | Ref |
| --- | --- | --- | --- |
| 1 | One optional fetch | List and load the units, or have the server aggregate them. Decide whether one bad unit blanks only itself. | `projectRuntime.ts:63-70`, `graphRuntime.ts:87-100` |
| 2 | `ProjectComputed.stored` is one flag; `savedGraph()` is one blob | Per-unit dirty and stored state; writes and deletes per unit | `derivedDataSources.ts:190-210` |
| 3 | `loadError` disables all saves | Per-unit refusal, so one newer unit doesn't freeze the rest | `derivedDataSources.ts:206` |
| 4 | Validation over the whole graph | Cross-unit validation still needs every unit loaded. Alternatively forbid cross-unit edges and require all writers of a table to be in one unit. | `computedSpec.ts:256-271` |
| 5 | Server: one `check_computed_graph`, one version check, one `computed_graph_saved` | Per-unit endpoint or payload. Acks per unit. A delete operation. Locking, or a version or etag check against stale writes. | `mdvproject.py:249-280`, `:387-402`, `:2476-2505` |
| 6 | Graph saved with the view, in one request | Without Icechunk, view and units are no longer committed atomically. ADR-0028 expects Icechunk to give that. | ADR-0028 `:84-88` |
| 7 | `hasUnsavedChanges` deep-compares the whole graph | Compare per unit, or per the units the view touches | `ViewManager.ts:556-561` |
| 8 | Unique ids and names checked against the in-memory graph | Every unit must be loaded at create time, or ids namespaced by unit. Namespacing would need a migration of `computed:<id>` in saved views. | `patchGridLayer.ts:22-24`, `host_overlay_ids.ts:80-89` |
| 9 | Pruning removes nodes from one graph | Remove a unit when it is emptied. Still needs every view, as now. | `pruneNodes.ts:17-29` |
| 10 | Python tooling ignores the graph | History snapshots, merge (prefix datasource names in inputs and outputs), datasource delete and column delete must learn about units | see gaps table |
| 11 | Static build copies the folder | Units must be plain JSON in the folder, or exported | `mdvproject.py:2412` |
| 12 | `DataSourceOrigin.derived.node` is a single id | Base node, or unit plus table | `datasource-model.md:73` |

Nothing that references nodes today needs to change if units keep bare, project-unique ids and
table names (rows 8 and 12 aside). The changes fall on load, save, validation, the server and
Python tooling.
