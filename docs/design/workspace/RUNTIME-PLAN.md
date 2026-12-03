# A workspace runtime without backward compatibility

Status: proposal for review (2026-12-03). Changes the direction of [PLAN.md](PLAN.md)
("Integration boundary") and of change 3 in [DATASOURCE-MODEL.md](DATASOURCE-MODEL.md). Neither has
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
the old code directly, as a temporary dependency. The order comes from the audit (next steps); this
is a first guess.

| Concern | Today in `ChartManager` | Workspace runtime |
|---|---|---|
| Opening a view | `_init` builds panes per datasource, then charts | **First.** Reads the workspace view and builds its charts. No panes, no `viewData.dataSources`. |
| Constructing a chart | `addChart` / `_addChart` builds the div in the datasource's pane, loads columns, constructs the chart | **First.** Constructs the chart straight into its card, from the chart registry (`BaseChart.types`) and the data model. |
| Removing a chart | `removeChart` | **First.** Its own, sharing the link clean-up. |
| Datasources | `dataSources`, `dsIndex`, `_addDSListeners` | **First,** through `ProjectData` (DATASOURCE-MODEL.md change 1). |
| Saving | `getState`, `_getUpdatedColumns` | **With the persistence checkpoint.** Writes the workspace view and the computed graph. Column edits still go through the existing save path until the data layer replaces it. |
| Unsaved changes | `ViewManager`'s unsaved-changes state | **With saving.** Already partly in `WorkspaceSession`. |
| Switching, adding, renaming, deleting views | `ViewManager` | **With saving,** on workspace entries. |
| Links between charts | `_setUpLink`, `_giveChartAccess` | **Calls the old code at first.** Replaced with the data model's links later. |
| Column loading | `loadColumnSet`, `_loadColumnData` | **Calls the old code at first.** Replaced when charts receive column objects. |
| Chart menus | `addMenuIcon` and the chart's own menu | **Already replaced** by the card header and its menu. |
| Drag and resize | `_makeChartRD`, gridstack | **Already replaced** by the workspace layout. |
| Pop-outs | `_popOutChart` | **Later.** Calls the old code meanwhile, if it works. |
| Theme | `setTheme` | **Shared.** Already applied to the workspace. |
| Gates, computed graph, filter events (ADR 0019) | Hooks in `ChartManager` | **Audit.** Each needs a workspace answer that doesn't depend on `viewData.dataSources`. |

### Replacing `DataStore`, later and behind an interface

This starts only after `ChartManager` has been replaced for workspace views. Until then, both the
workspace runtime and the old runtime use the existing `DataStore` unchanged.

1. **A reactive interface in front of it.** `ProjectData` for datasources (DATASOURCE-MODEL.md), and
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

## What happens to what's already on `main`

| Piece | Becomes |
|---|---|
| `workspace/legacy/LegacyChartAdapter.ts` sitting on `_init` | A stopgap. Shrinks as the runtime takes over each concern, then goes. |
| `paneGeometry` (keeps pane positions so a legacy save works with the preview on) | A stopgap, removed once the workspace has its own save. Until then, the workspace should warn that the old Save writes the pane version. |
| `convertPaneView.ts` | Kept. It is the one-way migration. |
| `WorkspaceSession`, `layout/`, `chartCard/`, `inspector/`, the shell | Kept. They are already the new system. |
| The hooks added to shared code (`BaseChart.toolHost`, `onFullscreenExit`, `SelectionOverlay`'s tool host) | Kept. They serve the charts, not the old runtime. |

## Changes to other docs

- **DATASOURCE-MODEL.md, change 3:** drop the "translate" route (a synthesised `viewData.dataSources`
  and a staging pane). Workspace views are opened by the workspace runtime, so they need neither.
- **DATASOURCE-MODEL.md, change 2:** the fix for emptied cards still uses the rebuild promise, but in
  the workspace runtime rather than in `workspace/legacy/`. Carrying `paneGeometry` over to rebuilt
  charts is only needed while the old Save is offered.
- **PLAN.md, "Integration boundary":** replace "the workspace runs on the legacy runtime through one
  adapter" with this note's runtime, and add the principle above.
- **PLAN.md, persistence checkpoint:** saving no longer has to keep the old format working. It also
  has to decide what the Python side reads: `/get_view`, the catalog thumbnail, ChatMDV,
  `mdvtools`' view builders and the static build all read `views.json` today. Each either learns the
  workspace format or stays pane-only until v2.
- **ADR 0026:** superseded at the persistence checkpoint (no `dataSources` section, highlights by key,
  one-way migration).

## New plan

In order. Each step is its own PR or doc and leaves the preview usable.

1. **Audit how charts and the rest of the app use `ChartManager`.** About 40 files outside it reach
   it, through `window.mdv.chartManager` or `useChartManager()`; in the other direction it gives
   charts their links, column loading, filter listeners and menus. The audit sorts these by concern
   and fixes the order in the table above. A doc in `docs/design/workspace/`.
2. **Agree the persistence checkpoint:** the workspace view format, migration rules, highlights by
   key, the computed graph, view operations and what Python reads. A superseding ADR.
3. **`ProjectData` and the workspace runtime's first slice:** open a workspace view and construct
   its charts without `_init`, with datasources read through `ProjectData`. Old views still arrive
   by conversion. This also fixes the #736 emptied cards and derived tables as cards, since there
   are no panes.
4. **Saving and view operations** in the runtime. Remove `paneGeometry` and the old Save from the
   workspace.
5. **The remaining concerns**, in the order the audit sets: links, column loading, pop-outs, gates.
6. **Charts move to the new data interface, then `DataStore` is replaced behind it.** This is the
   second replacement, after `ChartManager`'s. Putting the interface in front of `DataStore`
   (`ProjectData`, column objects) can start during steps 3 to 5, but swapping `DataStore` itself
   waits until no chart reads its internals, and may continue into v2.
7. **The v2 release:** the workspace is the default, the old runtime and `DataStore` internals are
   retired, and the v2 checklist in PLAN.md applies.

Layout modes (grid or tiling per view) don't depend on any of this and continue in parallel.

## Open questions

- **How far step 3 goes before it merges.** Constructing charts without `_init` may surface more
  coupling than the audit predicts, for example charts that look themselves up through
  `window.mdv.chartManager`.
- **Old Save in the preview until step 4:** hide it, or keep it with a warning?
- **Python and `mdvtools`:** keep writing the pane format (converted on open) until v2, or gain a
  workspace-format writer sooner?
- **The v2 migration:** batch-convert all old views, or keep converting them as they open?
