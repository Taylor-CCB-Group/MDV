# Workspace views are saved in their own format, defined by one zod schema

**Status:** proposed (draft, 2026-12-04). When accepted, it supersedes the "Candidate persistence"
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
    "a1": { "x": 0, "y": 0, "w": 8, "h": 6 },
    "b2": { "x": 8, "y": 0, "w": 4, "h": 6 }
  },
  "highlights": [{ "data": { "dataSource": "cells" }, "keys": ["c_0012", "c_0040"] }],
  "links": [],
  "viewImage": "..."
}
```

The layout rules are 0026's: 12-column grid units, no pixels, narrower layouts derived.

## Still open

- **Where it is stored.** The schema defines one view as a document. Where that document lives is
  a separate choice behind the server's save and load routes: `views_v2.json` keyed by view name
  (0026's candidate), one file per view, or the project's Icechunk repository (ADR 0023, which
  already moves the project JSON's history there). Storing one document per view, wherever it is,
  gives each view its own history, and lets a save commit a view and the computed graph
  together. The static build still needs plain JSON files, exported from the repository. One file
  per view is the likely answer. It also makes room for views with different audiences: scratch
  workspaces, possibly belonging to individual users, alongside polished published views, without
  showing any of them to a wider audience than intended. With one `views.json`, every view is
  visible to anyone who can open the project.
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
- **Category references.** Filters and selections store a reference the data layer resolves. The
  format doesn't commit to labels or codes.
- **Row height.** Whether the format version fixes it.
- **Python's other readers.** Each either learns this format or keeps reading `views.json` until
  v2:

  | Reader | Question |
  | --- | --- |
  | `/get_view`, the view list | serve workspace entries when the preview is on |
  | `rename_view`, `delete_view` | act on both files, so a view name always means one view? |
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
