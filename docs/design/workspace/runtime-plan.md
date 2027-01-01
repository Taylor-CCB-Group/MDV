# A workspace runtime without backward compatibility

Status: proposal for review (2026-12-03), now being carried out: steps 1 to 3 are merged and step 4
is under way (see "Progress"). Changes the direction of [plan.md](plan.md)
("Integration boundary") and of change 3 in [datasource-model.md](datasource-model.md). Neither has
been edited yet; this note says what would change in them.

## Summary

- **The workspace stops being compatible with the old runtime.** Old views migrate into it, one
  way. It doesn't produce inputs for the old runtime or save in its format.
- **The workspace gets its own runtime**, a new version of `ChartManager` for workspace views. The
  old `ChartManager` stays unchanged for people with the preview off, and is retired at the v2
  release.
- **`DataStore` is not replaced now.** The workspace runtime uses the existing `DataStore` as it is.
  Replacing it comes later, and only behind a new interface, never alongside it: first a reactive
  interface in front of it, then charts move to that interface, then the implementation behind it
  is swapped.
- **The chart classes are reused** and migrated one at a time, as already planned.
- **The runtime has two layers:** a chart host that can mount one chart anywhere, and the
  workspace on top of it. The same chart host is what would let a chart be embedded as an MCP
  `ui://` app or a notebook widget (see "Embedding charts outside MDV").

**The two replacements are sequential, not parallel.** `ChartManager` is replaced first, for
workspace views, while `DataStore` stays as it is. `DataStore` is replaced last, once the charts
no longer read its internals. `ChartManager` can go first because it mostly sits around the charts;
`DataStore` must wait because the charts reach into it directly.

## What changes, and why

The plan so far had the workspace sit on top of the old runtime: `ChartManager._init` still builds
panes for each datasource, `addChart` still builds each chart in its datasource's pane, and
`workspace/legacy/` moves the charts into cards. That kept the first slice small and the preview off
path untouched, which is how #719 could merge.

It also made the workspace depend on what the old runtime needs. Derived datasources (#736) showed
the cost: empty cards after a store is replaced, the whole view rebuilt when a patch table opens,
and no way to add a chart on a datasource that has no pane. Each fix meant feeding the old runtime
something it expects, such as a synthesised `viewData.dataSources` or a hidden staging pane.

Review (xinaesthete) set a different principle:

- **Migration is one-way.** Old views convert into the new system. Converting back is a non-goal.
- **The two kinds of view don't share a compatibility layer.** The new system rebuilds whatever it
  needs, and doesn't shape its design around what the old runtime needs.
- **The old runtime exists only until each part is replaced.** Using it from the workspace is
  temporary, and only in one direction: the workspace may call old code, but never prepares inputs
  for it.

The only compatibility still owed is to people with the preview off, whose views keep working
exactly as today until v2.

## What it looks like for a user

**Opening a project.** The project folder is unchanged: `datasources.json`, the data,
`computed_graph.json`, and `views.json` for the old views. Workspace views are saved in their own
file, which older MDV versions never read (ADR 0026's candidate name is `views_v2.json`).

- **A view with a workspace entry** opens directly from it: its charts (each with its own data
  binding), its layout and its highlights. There is no `dataSources` section and there are no panes.
- **A view that only exists in `views.json`** is converted in memory as it opens, as the preview
  does today (`convertPaneView.ts`). An alert says it was converted and that saving keeps it.

**Saving.** Saving in the workspace writes the view's workspace entry, and `computed_graph.json` if
the graph changed. It never writes the view back into `views.json`. After the first save, the
workspace entry is what the workspace uses; the old entry is left as it was.

**With the preview off,** nothing changes: views are read from and written to `views.json` as
today. A view saved from both sides has two copies that drift apart. That is what one-way migration
means, and the preview's description should say so.

**At the v2 release,** the workspace becomes the default and the old runtime is retired. Whether old
views are batch-converted then, or still converted as they open, is decided at that point. Either
way, nothing converts back.

## The three parts

| Part | Today | Plan |
|---|---|---|
| **`ChartManager`** (2,436 lines): views, panes, chart construction, menus, drag and resize, links, column loading, saving | Both the old views and the workspace run on it | **Replaced for workspace views** by the workspace runtime, one concern at a time (below). Unchanged for preview-off views. Retired at v2. |
| **`DataStore`** (2,263 lines): columns, filtering, dimensions, the data | Shared by everything | **Replaced behind a new interface.** About 66 files and 49 chart classes read its internals directly (`columnIndex[field].data`, dimensions, `filterArray`), so a separate new store would need every chart rewritten first. |
| **Chart classes** (49) | Built by `ChartManager` in a pane | **Reused.** The workspace runtime constructs and hosts them in cards. They move to React and stricter types one at a time, in the chart migration. |

### Replacing `ChartManager`, concern by concern

The workspace runtime takes over each concern for workspace views. Where it hasn't yet, it calls
the old code directly, as a temporary dependency. This table was a first guess; the order now comes
from [chartmanager-audit.md](chartmanager-audit.md), which also adds a host-context step (2b).

| Concern | Today in `ChartManager` | Workspace runtime |
|---|---|---|
| Opening a view | `_init` builds panes per datasource, then charts | **First.** Reads the workspace view and builds its charts. No panes, no `viewData.dataSources`. |
| Constructing a chart | `addChart` / `_addChart` builds the div in the datasource's pane, loads columns, constructs the chart | **First.** The chart host constructs the chart into any element (here, its card), from the chart registry (`BaseChart.types`), the data model and a host context. |
| Removing a chart | `removeChart` | **First.** Its own, sharing the link clean-up. |
| Datasources | `dataSources`, `dsIndex`, `_addDSListeners` | **First,** through `ProjectData` (datasource-model.md change 1). |
| Saving | `getState`, `_getUpdatedColumns` | **With the persistence checkpoint.** Writes the workspace view and the computed graph. Column edits still go through the existing save path until the data layer replaces it. |
| Unsaved changes | `ViewManager`'s unsaved-changes state | **With saving.** Already partly in `WorkspaceSession`. |
| Switching, adding, renaming, deleting views | `ViewManager` | **With saving,** on workspace entries. |
| Links between charts | `_setUpLink`, `_giveChartAccess` | **Calls the old code at first.** Replaced with the data model's links later. |
| Column loading | `loadColumnSet`, `_loadColumnData` | **Calls the old code at first.** Replaced when charts receive column objects. |
| Chart menus | `addMenuIcon` and the chart's own menu | **Already replaced** by the card header and its menu. |
| Drag and resize | `_makeChartRD`, gridstack | **Already replaced** by the workspace layout. |
| Pop-outs | `_popOutChart` | **Later.** Calls the old code meanwhile, if it works. |
| Theme | `setTheme` | **Shared.** Already applied to the workspace. |
| Gates, computed graph, view filters | Hooks in `ChartManager` | **Answered by the audit.** Gates: nothing to do. Computed graph: `prepareView` given the datasources the view's charts use. Filters: `ViewFilterReadiness` and stored filters, built from the view's saved chart configs. |

### Replacing `DataStore`, later and behind an interface

This starts only after `ChartManager` has been replaced for workspace views. Until then, both the
workspace runtime and the old runtime use the existing `DataStore` unchanged.

1. **A reactive interface in front of it.** `ProjectData` for datasources (datasource-model.md), and
   the column objects the computed-columns design already plans: a chart receives a column object
   instead of looking up `columnIndex[field]` by name. At first these wrap the existing `DataStore`.
2. **Charts move to the interface**, one at a time, in the chart migration. The workspace runtime
   gives charts what they need through it.
3. **Once no chart reads `DataStore`'s internals,** the implementation behind the interface is
   swapped for a new reactive one: workers, async filtering, Icechunk-backed columns. The old
   `DataStore` is then kept only for preview-off views until v2.

Changes to `DataStore` before step 3 are data-layer work on shared code, so they must keep the
preview-off path working. That is the one place where compatibility still applies, and it's
compatibility with existing users, not with the old view format.

## Embedding charts outside MDV

It would be useful to show an MDV chart as an MCP `ui://` app (in Claude and other MCP hosts) or as
an anywidget in Jupyter and marimo. Embedding isn't scheduled, but it is a good test of the new
runtime: a chart that can be embedded is one that is properly decoupled from the rest of the app.

SpatialData.js [#331](https://github.com/Taylor-CCB-Group/SpatialData.js/pull/331) has worked out
the logistics for its viewer (`docs/plans/claude-embedding.md` on that branch). What carries over:

- **One controller, thin hosts.** `createViewer(el)` returns `setInput`, `getState`, `subscribe`
  and `destroy`. The MCP tile and the anywidget are each a few lines around it, sharing one build.
- **The input is a zod schema,** which is also the MCP tool's `inputSchema`. #331 reuses its
  existing versioned `RenderStack` schema instead of inventing a snapshot format.
- **The state is legible to an agent or a Python cell:** what was drawn, what failed, the current
  view. In marimo, the synced state is a reactive value.
- **Host constraints**, measured there:
  - embedded hosts aren't cross-origin isolated, so there is **no `SharedArrayBuffer`**;
  - the build is **one self-contained file**, with workers and WASM inlined, because hosts like
    marimo can't serve sibling files;
  - the MCP Apps sandbox CSP blocks blob workers and WASM by default (Claude Desktop doesn't
    enforce it; other hosts are unmeasured);
  - local data is served by a loopback server under a random path token.

### What this asks of MDV

- **A chart host with no app around it.** Something like `mountChart(el, { data, config, host })`
  returning `getState`, `setConfig`, `subscribe` and `destroy`. The workspace card is one caller;
  an MCP tile or anywidget would be others.
  - The config schemas registered for each chart type (#732) are the input schema.
  - `getState` should report what the chart shows (filters, selection), not only its config.
- **Everything a chart needs comes through a host context,** not `window.mdv.chartManager`: data,
  theme, the tool host (`BaseChart.toolHost` already works this way), dialogs and menus. Today,
  code outside `ChartManager` uses it 267 times in 62 files ([chartmanager-audit.md](chartmanager-audit.md)).
- **Data the host provides.** In a notebook, Python supplies the table (for example as Arrow over
  anywidget's binary traits), not MDV's `/get_data`. That is a fourth origin for `ProjectData`,
  alongside stored, spatial and derived.
- **No `SharedArrayBuffer`.** The loaders (`DataLoaders.ts`), `DataStore`, `Dimension` and the
  filter workers assume it. A fallback to ordinary `ArrayBuffer`s, chosen by a runtime check as
  #331 does, is probably not hard, and belongs with the `DataStore` work.
- **Bundling one chart type.** `registerChartModules` imports every chart for its side effects. An
  embed needs to bundle one chart type and what it uses, which would also help the main bundle.

Charts linked to each other in an embed (several charts in one notebook sharing a datasource) come
later. One chart on its own data comes first.

## What happens to what's already on `main`

| Piece | Becomes |
|---|---|
| `workspace/legacy/LegacyChartAdapter.ts` sitting on `_init` | A stopgap. Shrinks as the runtime takes over each concern, then goes. |
| `paneGeometry` (keeps pane positions so a legacy save works with the preview on) | A stopgap, removed once the workspace has its own save. Until then, the workspace should warn that the old Save writes the pane version. |
| `convertPaneView.ts` | Kept. It is the one-way migration. Its input becomes the saved `views.json` entry alone: each chart's saved config (`position` and `size`, or `gsposition` and `gssize`), and each pane's `layout` flag and `panelWidth` from the entry's `dataSources`. It already reads only these, though today through the live `ChartManager`; nothing is measured from the page. No legacy runtime runs during conversion. |
| `WorkspaceSession`, `layout/`, `chartCard/`, `inspector/`, the shell | Kept. They are already the new system. |
| The hooks added to shared code (`BaseChart.toolHost`, `onFullscreenExit`, `SelectionOverlay`'s tool host) | Kept. They serve the charts, not the old runtime. |

## Changes to other docs

- **datasource-model.md, change 3:** drop the "translate" route (a synthesised `viewData.dataSources`
  and a staging pane). Workspace views are opened by the workspace runtime, so they need neither.
- **datasource-model.md, change 2:** the fix for emptied cards still uses the rebuild promise, but in
  the workspace runtime rather than in `workspace/legacy/`. Carrying `paneGeometry` over to rebuilt
  charts is only needed while the old Save is offered.
- **plan.md, "Integration boundary":** replace "the workspace runs on the legacy runtime through one
  adapter" with this note's runtime, and add the principle above.
- **plan.md, persistence checkpoint:** saving no longer has to keep the old format working. It also
  has to decide what the Python side reads: `/get_view`, the catalog thumbnail, ChatMDV,
  `mdvtools`' view builders and the static build all read `views.json` today. Each either learns the
  workspace format or stays pane-only until v2.
- **ADR 0026:** superseded at the persistence checkpoint (no `dataSources` section, highlights by key,
  one-way migration).

## New plan

In order. Each step is its own PR or doc and leaves the preview usable.

1. **Audit how charts and the rest of the app use `ChartManager`.** Code outside it uses it 267
   times in 62 files; in the other direction it gives charts their links, column loading, filter
   listeners and menus. The audit sorts these by concern and fixes the order in the table above. For
   each dependency it also asks: is this something a chart needs from whatever hosts it (so it goes
   in the host context), or is it app-level (views, saving, the menu bar)? **Done:**
   [chartmanager-audit.md](chartmanager-audit.md).
2. **Agree the persistence checkpoint:** the workspace view format, migration rules, highlights by
   key, the computed graph, view operations and what Python reads. A superseding ADR.
3. **`ProjectData` and the workspace runtime's first slice:** open a workspace view and construct
   its charts without `_init`, with datasources read through `ProjectData`. Chart construction is
   the chart host, taking a host context, so the workspace isn't its only possible caller. Old
   views still arrive by conversion. This also fixes the #736 emptied cards and derived tables as
   cards, since there are no panes.
   **The old Save is hidden in the preview from this step.** Once the workspace builds charts
   itself, `ChartManager` no longer knows every chart, so the old Save would write an incomplete
   view. Keeping its chart list current instead would be the compatibility layer this plan rules
   out. So that preview users are never left unable to save, step 3 reaches them in the same
   release as step 4.
4. **Saving and view operations** in the runtime. Remove `paneGeometry`.
5. **The remaining concerns**, in the order the audit sets: links, column loading, pop-outs, gates.
6. **Charts move to the new data interface, then `DataStore` is replaced behind it.** This is the
   second replacement, after `ChartManager`'s. Putting the interface in front of `DataStore`
   (`ProjectData`, column objects) can start during steps 3 to 5, but swapping `DataStore` itself
   waits until no chart reads its internals, and may continue into v2. The new implementation
   must work without `SharedArrayBuffer`, so charts can be embedded.
7. **The v2 release:** the workspace is the default, the old runtime and `DataStore` internals are
   retired, and the v2 checklist in plan.md applies.

Layout modes (grid or tiling per view) don't depend on any of this and continue in parallel.

## Progress

As of 2026-12-31.

| Step | State |
|---|---|
| 1. Audit | Done: [chartmanager-audit.md](chartmanager-audit.md). |
| 2. Persistence checkpoint | ADR 0028, still marked proposed. Workspace views are saved in `views_v2.json`, defined once in zod (`WorkspaceViewSchema`) and checked in Python. |
| 3. First slice | Merged. #805 and #815 (the chart host), #831 (`ProjectData`), #843 (`buildChart` and `ChartRegistry`), #851 (the workspace runtime opens views and builds their charts). ADR 0035 keeps `ChartManager.js` unchanged meanwhile. |
| 4. Saving and view operations | Saving is in #853, still open. `paneGeometry`, the unsaved-changes prompt and thumbnails are still to do. |
| 5 to 7 | Not started. |

### What #853 adds

- Save, save as, rename and delete in the workspace runtime, through three routes:
  `save_workspace_view`, `rename_workspace_view` and `delete_workspace_view`.
- A save writes only the view's workspace copy, with its layout and the computed graph. Rename and
  delete change both the workspace copy and the pane view, so the workspace's own operations never
  leave two views under one name.
- Saves, renames and deletes go to the server one at a time, in the order asked. Opening a view
  waits for earlier saves.
- Notices say whether a save worked and, if not, why. A view converted from the old layout says so
  when it opens.
- The routes refuse a view-only project, and a failed write is undone.
- **Thumbnails, for now:** with the preview on, a save keeps the image the view was saved with and
  takes no new one. The panes are empty under the workspace, so a screenshot of them would be empty
  too. With the preview off, each save takes a new image, as before. The workspace makes its own
  thumbnails later (below).

### Still to do

**To finish step 4:**
- Remove `paneGeometry`. First decide whether the old runtime stays an option in the Workspace
  runtime setting. If it does, `paneGeometry` can only leave the workspace code, not the shared
  files.
- Warn about unsaved changes when switching views. Today they are dropped silently.
- Thumbnails made by the workspace, when a view is saved. Then `ChartManager` no longer needs to
  take one when a view without one opens.

**Step 5 and the rest of detaching `ChartManager`**, each its own PR:
- Add chart in the runtime, instead of the old dialog through `ChartManager`.
- Adding a derived table or datasource from the workspace.
- Pop-outs.
- Links and column loading, which still call the old code.
- Whatever else the workspace still reaches into `ChartManager` for, through
  `registryRuntimeHost.ts`.

**The new UI, from the prototype:**
- A filter bar, and the Data tab's column chips and active filters.
- The 3-step Add chart modal.
- The Add view dialog without its datasource checkboxes, since every view has every datasource.
  Derived datasources need deciding first.
- The Save as, Delete and Gallery dialogs restyled.
- Charts using the theme's tokens.
- The tool rail, the toolbar's quick fields, Help and the shortcuts sheet, and search beyond
  actions.

### Known problems outside the workspace

These are already on `main` and go to issues, under ADR 0035:
- **Chart selections aren't saved.** A row chart keeps its selection only in memory
  (`CategoryChart.filter`), never in its config, so the selection is lost on reload, in the old app
  too. Brushes in histograms and scatter plots may have the same gap. Only charts that keep their
  filter in their config, such as the Selection Dialog and the spatial region selection, come back.
- **The old view routes** (`/save_state`, `/rename_view`, `/reorder_views`) don't check a view-only
  project. They also don't touch `views_v2.json`, so the old app's rename leaves a workspace copy
  under the old name.
- **The old app saves a view that has no image as it opens,** to give it one (`ChartManager._loadView`).
  Opening a view is then a write to the project.
- **Loading a project** fetches `/projects/<id>` three times.

## Open questions

- **How far step 3 goes before it merges.** Constructing charts without `_init` may surface more
  coupling than the audit predicts, for example charts that look themselves up through
  `window.mdv.chartManager`.
- **Python and `mdvtools`:** keep writing the pane format (converted on open) until v2, or gain a
  workspace-format writer sooner?
- **The v2 migration:** batch-convert all old views, or keep converting them as they open?
- **A first embed:** the spatial chart is the more interesting candidate (xinaesthete): a
  SpatialData store with extra computed layers, annotation tools, and derived stats read back
  through `getState`. #331 has already solved loading a store in an embedded host (the loopback
  server), and the data is the `spatial` origin, not a new one. What it still needs from MDV: its
  table columns (colouring, filtering) without `SharedArrayBuffer`, the computed graph for the
  extra layers, and annotations that can be saved back or returned to the host.
