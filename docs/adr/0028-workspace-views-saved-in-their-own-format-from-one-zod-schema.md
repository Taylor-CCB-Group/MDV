# Workspace views are saved in their own format, defined by one zod schema

**Status:** proposed (draft, 2026-12-04; updated 2026-12-25 after #851, and
2026-12-31 on rename and delete). When accepted, it supersedes the "Candidate persistence"
part of ADR 0026. The rest of 0026 stands: the preview preference, one flat grid, the
deterministic conversion of pane views and the screen-size rules.

## Context

ADR 0026 left a persistence checkpoint open before the workspace could save. Since then:

- The preview merged (#719) without saving anything: the workspace never writes a view, and the
  old menu bar's Save still writes `views.json`.
- Derived datasources (#736) showed the cost of keeping the workspace compatible with the old
  runtime ([runtime-plan.md](../design/workspace/runtime-plan.md)).
- Review set the principle that the workspace is not concerned with compatibility back to the old
  runtime. Migration is one-way.
- The workspace runtime (#851, ADR 0035) opens views and builds their charts itself, behind the
  "Workspace runtime" developer setting. `ChartManager` holds only an empty stand-in view, so its
  saves are dropped and saving is off in that mode. This ADR is what turns it back on, through the
  runtime (runtime-plan.md, step 4).
- The workspace now has state of its own that a pane view can't hold: whether a view is a grid or
  tiled, its tiling, its hidden charts and its locked charts. Today all of it is lost on reload.

## Decision

### The format

- **Migration is one-way.** A pane view is converted as it opens (0026's conversion). The
  workspace never writes a view into `views.json`, and nothing converts back.
- **Workspace views are saved in their own file,** which older MDV versions never read. A view
  saved from both sides has two copies that drift apart. That is what one-way means.
- **There is no `dataSources` section.** 0026's candidate had one only to hold highlights, which
  was an oversight.
- **Each chart has its own data binding.** It names a datasource today, and must be able to name
  a table instance later, so the format never treats the name alone as a table's identity.
- **Highlights are a separate map, keyed by data binding, and store row keys, not row indices.**
  Row indices stop being valid when a table is recomputed or reordered. A key may span several
  columns, and must be unique across the whole datasource. For a spatial table it is the
  `region_key` and `instance_key` pair, since an instance id is only unique within its region. A
  datasource without a key can't save highlights until it has one.
- **Converting an old view never carries row indices forward.** A pane view stores highlights as
  row indices. On conversion, indices on a table with a key become keys (its rows haven't changed
  yet); on a table without a key they are dropped, and the conversion alert says so. So the first
  save of a converted view writes keys or nothing.
- **The computed graph is not part of a view.** A view refers to derived datasources by name. It
  doesn't contain their definitions. Today the graph is one `computed_graph.json`; how it is split
  up is a separate open question (below).

### One schema, and how Python uses it

1. **zod is canonical.** The workspace view schema is a zod schema, built from the per-chart
   config schemas registered with each chart type (#732).
2. **JSON Schema is the contract with Python.** `pnpm build:schemas` writes it into the
   repository. CI regenerates it and fails if the checked-in copy differs.
3. **Python validates against that JSON Schema** wherever it writes or serves a workspace view:
   `mdvtools`' builders, the save route and `/get_view`. A reader refuses a newer version instead
   of misreading it. The same rule covers `datasources_v2` and derived-table specifications.
4. **Typed Python models are generated from the JSON Schema with a standard generator,** soon,
   for Marouf to review. `datamodel-code-generator` is the first candidate. The hand-written
   pydantic emitter in `scripts/generate-schemas.ts` is replaced by it, and ChatMDV's structured
   output moves to the generated models.

Steps 1 to 3 can land before the rest of the format is final, starting with the chart config and
datasource schemas that already exist.

### Sketch

```json
{
  "version": 2,
  "charts": [
    { "id": "a1", "data": { "dataSource": "cells" }, "config": { "type": "scatter_plot" } },
    { "id": "b2", "data": { "dataSource": "genes" }, "config": { "type": "row_chart" } }
  ],
  "layout": {
    "mode": "grid",
    "grid": {
      "a1": { "x": 0, "y": 0, "w": 8, "h": 6 },
      "b2": { "x": 8, "y": 0, "w": 4, "h": 6 }
    },
    "tiling": null,
    "hidden": { "c3": { "x": 0, "y": 6, "w": 4, "h": 4 } },
    "locked": ["a1"]
  },
  "highlights": [{ "data": { "dataSource": "cells" }, "keys": ["c_0012", "c_0040"] }],
  "links": [],
  "viewImage": "..."
}
```

The layout rules are 0026's: 12-column grid units, no pixels, narrower layouts derived. The
layout also keeps what the workspace added since: the mode (grid or tiling), the tiling when there
is one, hidden charts with the place each goes back to, and locked charts. A hidden chart is still
in `charts`.

### Where it is stored, and what Python reads first

- **Workspace views are stored in `views_v2.json`, keyed by view name,** beside `views.json`
  (0026's candidate). The server gains routes to list, load, save, rename and delete workspace
  views, and the workspace reaches them through a view store (below), so storage can change later
  without changing the format.
- **Python reads and checks the new file in two places first:** those routes, and the column
  delete check (`soft_delete_column`, ADR 0003), which must scan workspace views too, since its scan
  fails closed. Every other reader (the catalog thumbnail, the static build, ChatMDV, `mdvtools`'
  view builders, `set_view`) keeps reading or writing `views.json` until v2.
- **The schema reaches Python before saving does.** Steps 1 to 3 of "One schema" (zod canonical,
  a generated JSON Schema checked by CI, Python validating against it) land as their own PR,
  before the saving PR.

### Highlights in the first saving PR

The first saving PR saves no highlights. No datasource declares a row key yet, apart from spatial
tables' `region_key` and `instance_key`, so the rule above (keys, never indices) would drop them
on almost every table anyway. The format keeps its `highlights` map, and a follow-up adds a row
key to the datasource config, spatial tables first, then saves highlights by key. Until then, a
view that only exists in `views.json` still opens with its saved highlights, by conversion, and
the save notice says a saved workspace view keeps no highlights.

### View operations

Save, save as, rename and delete go through the workspace runtime and the view store (below), not
`ViewManager`.

- **Save and save as write the workspace entry only.** A view that exists only in `views.json` opens
  by conversion, and its first save creates its workspace entry; its `views.json` entry is left as it
  is. While both exist, the preview shows the workspace one.
- **Rename and delete change both files,** so a view name means one view as far as the workspace's
  own operations go. The old app's rename changes only `views.json`, leaving a workspace copy under
  the old name: a view given that name later opens as that stale copy. If only the
  workspace entry were deleted, the pane view left behind would open again, converted, under the
  name of the view deleted. This means that deleting a view in the workspace also deletes it for
  people with the preview off, so the delete dialog says so.

## Still open

- **Moving to one document per view later.** One file per view, or the project's Icechunk
  repository (ADR 0023), would give each view its own history, let a save commit a view and the
  computed graph together, and make room for views with different audiences (scratch workspaces
  beside published views). Because views are saved through a view store with per-view operations,
  that move changes the server, not the format or the workspace.
- **A view store the host supplies.** The original design already has this for reading: the
  `DataLoader` a host passes to `ChartManager` includes a `viewLoader(name)`, and the server,
  static and desktop builds each supply their own. The coupling to one `views.json` came later and
  sits elsewhere: saving goes through `save_state`, which only knows `views.json`, and
  `projectRuntime.ts`, the static build and Import project read the whole file. The workspace
  would use a view store with list, load, save, rename and delete, supplied by the host like
  `viewLoader`, so a server, a static folder or an embedding host can each provide one.
- **How the computed graph is stored (xinaesthete).** One `computed_graph.json` has the same
  problems as one `views.json`: it grows with every analysis, users editing at once conflict, and
  everyone sees every node, so there is no room for one user's scratch analysis beside the
  project's shared ones. Splitting it is harder than splitting views, because nodes take other
  nodes' outputs as inputs and several views can share one derived table, so a split per view
  doesn't fit. Candidates: one file per node or group of related nodes, grouping by owner, or
  Icechunk. Mostly out of scope here, but it should be reviewed before code depends on one file.
- **Thumbnails.** The format has room for a `viewImage`, but the workspace doesn't make one yet.
  Until it does, the gallery shows the image in `views.json`. While the preview is on, the old
  Save keeps that image instead of taking a screenshot, since the panes under the workspace are
  empty. Still to decide: when the workspace makes a thumbnail (on save, or also for views never
  saved), where it is kept, and whether the catalog reads it.
- **Category references.** Filters and selections store a reference the data layer resolves. The
  format doesn't commit to labels or codes.
- **Row height.** Whether the format version fixes it.
- **Python's other readers.** Each either learns this format or keeps reading `views.json` until
  v2:

  | Reader | Question |
  | --- | --- |
  | `/get_view`, the view list | serve workspace entries when the preview is on |
  | The old app's rename and delete | change the workspace entry too? They change only `views.json` today, so the entry stays behind under the old name |
  | `soft_delete_column` (ADR 0003) | must scan workspace views, since its scan fails closed |
  | Catalog thumbnail, static build | keep reading `views.json` until v2? |
  | ChatMDV, `mdvtools`' view builders, `set_view` | write the new format once the generated models exist, or keep writing the pane format? |
  | `project_json_history.py`, Icechunk history | cover the new file |

## Considered

- **Keep saving into `views.json` so both runtimes can open a view.** That ties the workspace's
  format to what the old runtime needs, which is the coupling runtime-plan.md removes.
- **Hand-written Python models kept in step with zod by review.** They drift. A generated,
  CI-checked JSON Schema can't.
- **Keep the hand-written pydantic emitter.** It covers only the cases it was written for, and a
  standard generator already does this job.
