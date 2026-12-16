# How the app uses `ChartManager`

**Status:** audit, 2026-12-07, at `3936b6c2`. Step 1 of the new plan in
[runtime-plan.md](runtime-plan.md): sort every use of `ChartManager` by concern, say for each
whether a chart needs it from whatever hosts it (the **host context**) or it belongs to the app,
and set the order in which the workspace runtime takes the concerns over.

[datastore-chartmanager-review.md](../datastore-chartmanager-review.md) covers `ChartManager`'s
internals (column loading, the view session, bugs). This note covers its callers.

## Summary

- **267 uses in 62 files** outside `ChartManager.js` and the tests. This is a type-checker count:
  every property read on a value whose type is `ChartManager`, however the code got hold of it
  (the global, `useChartManager()`, a parameter or a field). The "49 files, 76 references" in
  runtime-plan.md counted only the lines that fetch it.
- **A chart needs eight things from its host** (below). Five are already one function or one
  value. Only the table chart's column editing needs more than that.
- **Six files that charts depend on find other charts through `cm.charts` or `getChart`**.
  Once the workspace runtime builds charts itself, `ChartManager` no longer knows them, so these
  break: chart links (`link_utils`), linked-chart hooks (`chartLinkHooks`), spatial statistics
  (`domainSourceEnv`), the table chart's column edits (`useSlickGridReact`), and pop-outs
  (`Popout`, `InterProcessCommunication`). Not all of them fail quietly: `getChart` returns `null`,
  which `chartLinkHooks` dereferences on the next viewer-state update and throws, while spatial
  statistics and the table chart get an empty list of charts and carry on with wrong results. The other readers of `charts` in the member
  table are app-level or legacy (`ViewManager`, `GridstackManager`, `dataStoreReplacement`, the
  workspace adapter) and move with their own concern. Step 3 has to give them
  another way to find charts. That answers runtime-plan.md's open question about charts that "look
  themselves up through `window.mdv.chartManager`".
- **Gates need no workspace work.** They are project-level: set up once per datasource, at
  start-up or when a derived datasource is registered, and don't depend on views or panes.
- **Datasource links need a little.** They are set up at project level too, but `_init` refreshes
  the `rows_as_columns` links on every view load, and `getRowsAsColumnsLinks` finds the linked
  datasource through `window.mdv.chartManager.dataSources`. The runtime keeps the refresh (the
  `_init` table below), and the lookup moves with datasources in step 2b.
- **Proposed: a host context first** (step 2b below). It would be one interface, with a default
  backed by `ChartManager` so preview-off behaviour is unchanged, and chart code would move to
  it one need at a time. The workspace runtime then supplies its own implementation, and an
  embedded chart would supply a third.

## Who uses it

| Group | Files | Uses | What for |
|---|---|---|---|
| Chart code | 20 | 72 | Datasources, column loading, other charts and links, theme, notices, permission, the computed graph |
| App | 24 | 100 | Views (`ViewManager` and its dialogs), saving, project config, diagnostics, theme toggle, chat, datasource dialogs |
| Legacy panes and pop-outs | 5 | 26 | `GridstackManager`, `DataSourceMenuBar`, `Popout`, `InterProcessCommunication`, `hyperion.js` |
| Data layer reaching up | 5 | 8 | Column loading and datasource lookup through the global |
| Workspace and layout lab | 8 | 61 | The adapter's boundary (`workspace/legacy/`), as intended |

`ViewManager.ts` alone accounts for 52 of the app's 100: it is half of `ChartManager`, split
into another file, and reaches into its private members (`_init`, `_callListeners`,
`_setUpLink`).

The most-used members:

| Member | Uses | Files |
|---|---|---|
| `viewManager` | 34 | 15 |
| `charts` | 26 | 10 |
| `dataSources` | 18 | 14 |
| `dsIndex` | 17 | 9 |
| `viewData` | 16 | 7 |
| `config` (mostly `.permission`) | 11 | 10 |
| `loadColumnSet` | 11 | 6 |
| `computed` | 10 | 6 |
| `createInfoAlert` | 9 | 5 |
| `theme` | 8 | 7 |
| `getDataSource` | 7 | 7 |

## What a chart needs from its host

These are the uses in chart code: chart classes, their React components and hooks, and the link
code charts call. Each row is a member of the proposed host context.

| Need | Today | Files | Host context |
|---|---|---|---|
| **Datasources by name** | `dataSources.find`, `dsIndex[name]`, `getDataSource` | `BaseChart` (the `dataSource` getter), `GenomeBrowser`, `SpatialDataMDVReact`, `hooks.ts`, `link_utils`, spatial layer panels | `data: ProjectData` (datasource-model.md change 1) |
| **Loading columns** | `loadColumnSet`, `loadColumnSetAsync`, `_getColumnsAsync` | `TableChart`, `hooks.ts` (×4), `chartLinkHooks`, `useSlickGridReact`, `table_association`, `HighlightedFeatureComponent`, `link_utils` | `columns.ensure(ds, fields): Promise<void>`, calling the old code at first, then the `ColumnLoader` (review, step 4) |
| **Other charts, and the view's links** | `getChart`, `charts`, `viewData.links`, `whenViewFiltersApplied`, `areViewFiltersApplied` | `link_utils`, `chartLinkHooks`, `domainSourceEnv` | `charts.get(id)`, `charts.all()`, `links`, `filtersReady(ds)` |
| **Theme** | `theme`, and `themeChanged()` called on each chart | `CategoryHeatmapComponent`, `SelectionDialogComponent`, `hooks.ts`, `react_utils` | `theme` (observable) |
| **Notices** | `createInfoAlert` | `DeckScatterReactWrapper` | `notify(message, options)` |
| **Whether the user may edit** | `config.permission === "edit"` | `TableChartReactWrapper`, `useSlickGridReact` | `editable` |
| **The computed graph** | `computed` | Spatial layer dialog and panels | `computed` |
| **Where its tools go** | `observable.toolHost` | `SelectionOverlay` | Already a host-set value |

Three uses are actions from the chart's own title bar. The workspace card already replaces them:

- `BaseChart`'s duplicate icon calls `addChart`. The card header duplicates instead.
- "Convert to …" calls `viewManager.convertLegacyChart`. It becomes a runtime operation reached
  from the card menu.
- Leaving full screen asks `gridStack` to re-place the chart. The workspace already overrides
  this with `onFullscreenExit`, and it goes with the panes.

**The table chart's column editing needs more than the host context.** `useSlickGridReact`
reads `viewManager` (×8), `charts`, `viewLoader` and `saveState`. Before a column is deleted, it
checks which charts use it, in the current view (`charts`) and in every saved view (`viewLoader`,
`all_views`), through `analyzeColumnRemoval`. After an edit it saves the view and the project, and
may switch view. That is project-level editing
reached from inside a chart. It should become one operation on the project (for example
`project.editColumns(...)`) owned by the runtime, with the chart calling it through the host
context. That is a design question for the persistence checkpoint (step 2), not for this audit.

## What `ChartManager` does to a chart

The other direction: what the workspace runtime has to do itself, or call the old code for.

| When | What | Workspace runtime |
|---|---|---|
| Constructing (`addChart`, `_addChart`) | Registers a lazy chart type; works out and loads the columns the config needs (`withLoadedColumns`); turns saved params into field names; `new Type(dataStore, div, config)`; `deferredInit` → `setParams` for active-link params; waits for stored filters (`_whenStoredFiltersApplied`) | The chart host does all of this into any element. Column loading goes through the host context. |
| After constructing | Adds the pop-out and remove icons; makes the div draggable and resizable (`_makeChartRD`); `setupLinks` / `_giveChartAccess` for `index_link_to` and `accessOtherDataStore`; `createColumnLinks` for `column_link_to` | Icons and drag: already replaced by the card. The three link set-ups load columns through `ChartManager`: `_giveChartAccess` passes the chart a loader that calls `_getColumnsAsync`, and the `createColumnLinks` callback calls `_getColumnsThen`. The runtime calls the same set-ups with datasources from `ProjectData` and a loader built on the host's `columns.ensure`, which calls the old loading at first. |
| Theme change | `themeChanged()` on every chart | The runtime calls it on its charts. Only the genome browser and the old table chart implement it. |
| A column is removed | `onColumnRemoved(col)` on each chart of that datasource. A chart that returns `true` is removed. | The runtime does the same for its charts. |
| Removing | `_removeLinks`, `remove()`, `chart_removed` | Shares `_removeLinks`, which needs the runtime's chart registry. |
| Saving | `getConfig()` on each chart; `getFilter()` for `getAllFilters` | With the persistence checkpoint. |

## Opening a view: what `_init` runs

| Step | Depends on panes or `viewData.dataSources`? | Workspace runtime |
|---|---|---|
| `computed.prepareView(names)`: compute the derived datasources the view uses | It is given the pane list | Pass the datasources its charts use. Workspace views have no `dataSources` section (datasource-model.md change 3). |
| Warn about withheld datasources | No | Keep |
| Build a pane per datasource, its menu bar and layout menu | Yes | Not needed |
| First time only: offsets and colour sync between datasources | No: project-level, once | Leave in `ChartManager` for now. These belong to project opening. |
| `ViewFilterReadiness`: which datasources wait on stored filters | No: built from the charts | Build it from the view's saved chart configs, before any chart is constructed, so `filtersReady(ds)` works for links. Pass `linkCycleMembers(...)` of the `rows_as_columns` link targets as the ungated set, as `ChartManager` does; otherwise datasources on a link cycle wait on each other until the 10-second timeout. After each chart loads, or fails to, call `settle(dataSource, config)` with the same config object it was built from: it matches by identity, so a chart instance or a copied config is ignored and its datasource waits for the timeout. |
| Refresh `rows_as_columns` links | No | Keep |
| Restore saved highlights (`_restoreHighlights`), before and after charts load | Reads `viewData.dataSources[name].highlight` | Read them from the workspace view. datasource-model.md change 4 saves them by key. |
| Add each chart; when all are loaded, set up chart links (`_setUpLink`) and send `view_loaded` | No | Same order: links need every chart to exist. |

## App-level uses

None of these belongs in the host context. They move with the concern that owns them:

- **Views:** `ViewManager` and the Add, Save, Save As and Delete view dialogs, the view selector,
  thumbnails and the gallery. They move with saving and view operations (runtime-plan.md step 4).
- **Saving and project state:** `getState`, `saveState`, `setAllColumnsClean` (in
  `ProjectStateHandler`, `FileUploadDialog`). They move with saving.
- **Project config:** `config.permission`, `config.all_views`, chat settings. These are read
  through `ProjectContext` already in some places. That context is the natural home.
- **Diagnostics:** `validationFindings`. Project-level; can stay where it is.
- **Theme toggle:** `setTheme` (`ToggleTheme`, the adapter). App-level, shared.
- **Chat:** `ChatAPI` uses `ipc` and `changeView`. Comes with view operations.
- **Datasource dialogs:** rename and upload read `dataSources`. Reads move to `ProjectData`;
  writes stay where they are, as datasource-model.md proposes.
- **Legacy panes:** `GridstackManager`, `DataSourceMenuBar.layoutMenus`, `hyperion.js`. Not used
  by workspace views. Left as they are until v2.

## The data layer reaching up

`decorateColumnMethod` (`_getColumnsThen`), `DataLoaderUtil` (`getDataSource`, `loadColumnSet`),
`computed/appInputEnv`, `patchGridControls` and `patchGridLayer` (`getDataSource`) fetch the
global to load columns or find a datasource. This is the review's step 4 (`ColumnLoader`) and
datasource-model.md change 1 (`ProjectData`). It needs no work of its own here, but until it's
done the workspace runtime can't run without a `ChartManager` behind it.

## Events

`ChartManager` sends `chart_added`, `chart_removed`, `view_loaded`, `filtered` and `state_saved`
(the last also from `ViewManager`). They are heard by the workspace adapter, the layout lab and
`InterProcessCommunication` (pop-outs and chat). The workspace runtime sends its own events to the
workspace UI. Pop-outs keep listening to `ChartManager` until they move (runtime-plan.md step 5).

## Filters, for a future filter bar

`getFilter()` is a stub on `BaseChart` and is implemented by four chart families: category,
category heat map, histogram and Sankey. The workspace tells whether a chart is filtering from
its reset button's visibility (`LegacyChartAdapter.summary`). A filter bar with one chip per
filter needs every filtering chart to describe its filter (what it keeps, and how to remove it).
That is a chart contract, alongside the host context, not something `ChartManager` provides. It
isn't needed for the steps below.

## Corrections to runtime-plan.md

These are now made in runtime-plan.md.

- The counts: 62 files and 267 uses, not 49 files and 76 references (see Summary).
- "Gates, computed graph, filter events (ADR 0030)": ADR 0030 is about moving legacy UI into
  React, not filter events. What the row needs is answered above:
  - gates: nothing to do;
  - computed graph: `prepareView` given the datasources the view's charts use;
  - filters: `ViewFilterReadiness` and stored filters, built from the view's saved chart configs.

## Order

This replaces the first-guess order in runtime-plan.md's concern table. Each step leaves the
preview usable, and steps marked *shared* must leave preview-off behaviour unchanged.

1. **Step 2b, new: the host context** (*shared*, several small PRs). Define a `ChartHost` interface
   with the eight needs above. Its default implementation reads `ChartManager`, so nothing changes
   with the preview off. Class charts get it as a class field on `BaseChart`, not a constructor
   argument: subclass constructors differ (`TableChart` takes three arguments, while
   `CategoryChart`, `WGLChart` and `SVGChart` take `axisTypes` fourth), so an extra argument would
   be dropped or bound to `axisTypes`. The field reads a construction-time host:
   `host = constructingHost() ?? chartManagerHost`. A runtime builds a chart inside
   `withChartHost(host, () => new Type(dataStore, div, config))`, which sets that host for the
   synchronous `new` call and restores the previous one afterwards, even if the constructor throws.
   `BaseChart`'s field initialiser runs before any subclass constructor body, so every chart class
   has its host from the start, whatever its arguments, and a chart built outside `withChartHost`
   (all of them, with the preview off) gets the `ChartManager`-backed default. React charts receive
   it through a context, replacing `useChartManager()` in chart hooks. Then move the 20 chart-side
   files over, one need per PR, starting with the ones step 3 would otherwise break:
   1. other charts and links: `link_utils`, `chartLinkHooks`, `domainSourceEnv`;
   2. datasources and column loading.

   There is no third host PR. The remaining needs each move with the work that uses them, so
   they don't hold up saving:
   - `computed` goes with step 3, where `prepareView` is given the datasources a view's charts use;
   - `editable` goes with step 4, since saving checks the same permission;
   - theme goes with the theme and UI refactor, so `host.theme` is designed once, around wherever
     that refactor puts the theme. Until then charts read it from `ChartManager`, which still
     exists;
   - notices (`notify`) go with whichever of these needs them first.

   Once those land, no chart file reads `window.mdv.chartManager` or `useChartManager()`. The
   table chart's column editing is the exception and waits for step 2.
2. **The persistence checkpoint (ADR 0028)**, including the table chart's column editing as a
   project operation.
3. **`ProjectData` and the runtime's first slice**, as runtime-plan.md step 3: open a view
   (the `_init` table above), construct and remove charts, and keep a chart registry. The
   runtime's `ChartHost` gives charts its own registry, `ProjectData`, the old column
   loading, and `computed`. Because charts no longer reach the global, links and spatial statistics see the
   runtime's charts.
4. **Saving and view operations** (runtime-plan.md step 4), with `editable` on the host.
5. **The rest:** pop-outs and chat (`InterProcessCommunication`), then column loading through the
   `ColumnLoader`, at which point the runtime no longer needs `ChartManager` behind its host
   context.

Step 2b is also most of what embedding asks of MDV ("everything a chart needs comes through a
host context"), so an embedded chart would supply a third `ChartHost`.

## How the counts were made

A short script on the TypeScript compiler API, run with the repo's `tsconfig.json` and `allowJs`:
for every property access, and every destructuring, whose object's type is `ChartManager`, record
the file, line and member name. It skips `ChartManager.js`, `src/tests` and `*.test.*` /
`*.spec.*`. A text search for `chartManager` and `ChartManager` found only one file the checker
didn't, and that had only a commented-out line.
