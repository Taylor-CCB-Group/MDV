Map: [Workspace redesign](README.md)
Builds on: [ADR 0026](../../adr/0026-preview-one-view-workspace-saved-to-views-v2.md)
and [ADR 0027](../../adr/0027-build-the-workspace-grid-on-the-prototypes-own-engine.md)
Status: draft, 2026-11-30

# Workspace showcase plan

## Goal

Real MDV, with real projects and real charts, wearing the
[workspace prototype](prototype.html)'s look and feel. It must help the team answer two
questions:

1. **Product:** is this the right workspace direction for MDV?
2. **Architecture:** can it be introduced through a bounded compatibility adapter without
   making `ChartManager` own more of the application?

It is not a conversion of MDV. Anything that doesn't change how the workspace looks or feels is left out or stubbed, and the long tail waits for the team's verdict.

**Time:** about a week (five working days), on a branch, never merged until the team has tried it and we have iterated.

## What the showcase achieves

Someone opens a real project with the Workspace preview on and sees:

- **One view, one initial grid.** Every chart of the view, from every data source, on the
  in-house grid in the prototype's cards. No panes and no per-data-source menu bars. Tiling or
  a hybrid remains a checkpoint, not a rejected option.
- **The prototype's handling.**
  - Drag a chart by its header and the others slide aside, with a dashed placeholder showing where it lands.
  - Resize from the edges, including past the bottom of the window.
  - Show a chart full screen, lock it, duplicate it, delete it.
  - Alt+arrows move the focused chart.
- **The prototype's frame:**
  - app bar with project title, saved state, menus and a light/dark toggle
  - filter bar
  - tool rail
  - docked inspector
  - status bar with view tabs and row counts
- **Settings in the inspector, not a floating dialog.** Selecting a chart shows its settings in the side panel.
- **Add chart from one place.** Pick the type and the data source, and the chart lands in the first free spot.
- **Converted without commitment.** Pane views convert deterministically into an in-memory
  workspace model. Copy layout JSON is available for feedback. Durable save/reload follows the
  persistence checkpoint.
- **Light and dark.** The prototype's colours, inside the workspace.
- **Narrower screens.** Desktop and responsive laptop/tablet behaviour are part of the
  showcase. Phones need a safe basic fallback; a full mobile workspace can follow later.

What the team should come away able to judge:
- the overall feel
- one grid against panes
- the inspector against the floating dialog
- the filter bar
- the saved format
- whether the effort is worth it

## Prototype feature by feature

| Prototype piece | In the showcase | How |
|---|---|---|
| Grid, cards, drag, resize, placeholder, auto-scroll | Yes, baseline | The layout lab's in-house engine, already working on real charts; compared with a small tiling or hybrid experiment |
| Card header: type icon, title, data source badge, filtering pill, actions | Yes | New header around the chart's own body. The chart's existing icons move into the header's menu |
| Full screen, lock, duplicate, delete, hide | Yes | Full screen shows the chart's card between the tool rail and the inspector, and nothing else, so no old dialogs are needed. Maximising inside the canvas was tried and removed, as having both was confusing. Lock and hide are workspace state. Duplicate and delete go through the legacy chart adapter |
| App bar: title, saved state, menus | Yes | Menus call existing actions: save view, save as, upload data, add chart, new view, reset filters |
| Light/dark toggle | Yes | Prototype colour tokens, scoped to the workspace |
| Inspector: chart settings | Yes | The existing settings component, docked instead of floating |
| Inspector: chart list and data sources | Yes | List of the view's charts with hide/show. Data source cards with filtered counts and columns |
| Filter bar | Yes, simplified | Rows passing filters per data source, a chip for each chart we can tell is filtering, and Reset all. The full chip-per-filter picture waits (about a dozen filter mechanisms today) |
| Tool rail: select, lasso, pan, zoom | Partly | Select and pan map to the existing "what dragging does" setting. Lasso only where the chart already supports it. Zoom left out |
| Status bar: view tabs, counts | Yes | View tabs switch views through the existing view manager |
| Add chart (type, then data source, then fields) | Yes, reused | The existing Add chart dialog in the prototype's styling, placing the new chart with `findSpot` |
| Toolbar acting on the selection | Basic | Chart title, data source, settings, duplicate, delete. Per-type quick fields wait |
| Undo and redo | No | Layout-only undo is cheap and can be added if wanted. Undo of chart settings is a project of its own |
| Command palette (⌘K), keyboard shortcuts sheet | Palette: menus only | Quick search (⌘K, or the search button) finds and runs the app bar's menu items. Views and charts by name, and the shortcuts sheet, wait |
| Share, account avatar | No | Not part of the look-and-feel question |
| Responsive chrome | Basic | Desktop, laptop and tablet breakpoints; phones get a non-breaking single-column/read-only fallback |
| Design notes and the prototype's control bar | No | Prototype-only |

## How MDV changes

**With the Workspace preview off (the default): nothing changes.** The pane workspace, `views.json`, the static build and every existing view behave exactly as today.

**With it on** (Settings, Feature previews, Workspace preview, held in this browser only):
- Opening a project shows the new workspace instead of the panes.
- A pane view converts deterministically into the in-memory workspace model as it opens.
- Until the persistence checkpoint is resolved, the old `views.json` is never changed and Copy
  layout JSON is the only export.
- Charts are the same chart objects. Only their frame, settings panel and placement change. Filtering, highlighting and selection between charts work as today.

**For the code:** `project_bootstrap` selects the preview path early. A workspace session owns
the current view, layout, selected chart, dirty state and persistence boundary. Existing chart
machinery is reached through a small legacy adapter. Nothing in the pane workspace is removed
or rewritten, and new workspace orchestration does not accumulate in `ChartManager`.

## Integration boundary (Day 0 result)

The investigation found that `new ChartManager(...)` is not a readiness boundary: construction
starts view loading asynchronously. The preview waits for the matching `view_loaded` event,
which is emitted after pane hosts exist, initial chart attempts and deferred initialisation
have settled, stored filters and highlights are applied, and saved chart links are installed.

For the first slice:

- `project_bootstrap` reads the reload-applied preview setting and constructs exactly one
  legacy `ChartManager` runtime.
- A capability-oriented `LegacyChartAdapter` waits for `view_loaded`, lists opaque chart
  summaries, hosts/unhosts chart DOM and notifies charts after a host size settles. It does not
  expose `ChartManager`, `DataSource`, gridstack objects, pane nodes or mutable `BaseChart`s.
- `WorkspaceSession` owns view identity and load generation, converted chart snapshots, the
  canonical workspace layout, selection, dirty baseline and persistence boundary.
- `ChartManager` temporarily continues to own stores, column loading, chart construction,
  filters, highlights, links, gates and the legacy registry.
- The legacy panes remain connected and measurable but are covered and non-interactive. Current
  chart creation and gridstack sizing depend on `DataSource.contentDiv`; setting it to
  `display: none` before initialisation is unsafe.
- Preview activation is reload-only, so the first slice need not recreate legacy drag/resize
  behaviour after a chart has been hosted.
- If HMR reaches `project_bootstrap`, force a full reload. This is the small #706 reliability
  prerequisite; complete runtime teardown is not part of the showcase.

The minimum first adapter surface is `listCharts`, `hostChart`/`unhostChart`,
`notifyHostSizeSettled` and a typed view-ready subscription. Create, duplicate, delete and
settings capabilities are later slices because their current implementations manipulate
manager internals and need small centralised legacy hooks first.

A future `ProjectDataAdapter` sits before runtime construction and supplies stable data-source
descriptors and loaders. Replacing stores or samples must not replace `WorkspaceSession` or
discard its layout, selection and unresolved chart records. This establishes the seam without
designing `datasources_v2` now.

The seam also has to leave room for the data-layer work that follows. None of this is built in
the showcase:

- **Replacing one table.** The adapter's interface can describe replacing a single table as well
  as the whole runtime, so recomputing one derived table need not rebuild charts on the others.
  The first implementation may still rebuild the whole runtime and keep `WorkspaceSession`.
  Replacing one table in place waits for the `DataStore` pass and for charts to stop reading
  `columnIndex[field].data` directly.
- **Data bindings.** A card refers to its data through a binding. Today that is a data-source
  name; later it may also name a table instance (a sample or slide). Workspace code must not
  assume that a data-source name alone identifies a table.
- **Readiness per table.** `view_loaded` remains the showcase's readiness boundary. Later, each
  card reports its own data's state: computing, stale, unavailable, or made by a newer MDV. One
  slow table must not then hold up the whole view.

#### Replacing a store (#736), and where the seam goes

With the preview on, replacing a derived datasource's store (#736) leaves its cards empty:
`ChartManager.replaceDataStore` rebuilds the charts on it, and nothing tells the workspace.

**The direction** (from review with xinaesthete): not a more observable `ChartManager`, but a
project-level representation of datasources and their stores that the rest of MDV observes, so
the system reacts to any relevant state change rather than `ChartManager` being responsible for
announcing it.

- **Reaction rather than events.** Once datasources and their stores are observable, the
  adapter's job reduces to mapping the model to what the workspace shows. Derived tables, a
  replaced store and changes from the server all arrive the same way.
- **Replacing a store is the model's own operation**, not `ChartManager` removing and rebuilding
  charts. A chart that reads its store from the model can then adapt in place.
- **This is where `ProjectDataAdapter` ends up**, rather than something designed separately. It
  is a data-layer item for the v2 review and needs design review before any work starts.

**Until then, the #736 fix stays inside `workspace/legacy/`.**
- No new events or public API on `ChartManager`.
- Whatever the adapter needs is kept as small as possible and used only by the adapter: the
  signal that a datasource's charts were rebuilt, and keeping their pane positions.
- It is written so that a reaction to the new model can replace it without the workspace UI
  changing, which talks only to `WorkspaceRuntime`.

## Code changes

All on this branch, `docs/workspace-redesign-plan` (PR #719). The layout lab sits in `src/react/prototypes/layoutLab/`; the showcase built on it, and it is kept for now as a quick comparison.

### New code

Folders are named for what they do. Only `workspace/` assumes there is a workspace. Dependencies
point one way: `workspace/` uses `inspector/`, `chartCard/` and `layout/`, never the reverse, and
each of those defines the small interface it needs from the runtime. Only `workspace/legacy/`, and
the startup code in `workspace/index.ts`, know about `ChartManager`, so replacing the legacy
runtime later should mostly mean replacing that folder. Each folder keeps its own styles.

| Folder | What it holds |
|---|---|
| `src/react/layout/` | The grid engine and its layout functions (`engine.ts`, unit-tested), the grid component (`Grid.tsx`, behind the ADR 0027 seam), gestures and their measurement, the tiling format with the first tiling of a view and its edits (`tiling.ts`), and the tiling component (`Tiles.tsx`, dockview, loaded only when a view is tiled) with the conversion to and from dockview's format (`dockviewTiling.ts`) |
| `src/react/chartCard/` | A chart's card header, the host that moves the chart's own div into the card and resizes it after a gesture, and what a card needs from the runtime (`CardRuntime`) |
| `src/react/inspector/` | The docked inspector and its Chart, Charts and Data tabs, using the existing `SettingsDialogComponent`; `InspectorRuntime` |
| `src/react/workspace/` | `Workspace.tsx` (the frame, canvas and inspector together), `WorkspaceSession.ts` (current view, layout, selection, dirty state, persistence boundary), `WorkspaceRuntime` in `types.ts`, full screen, the theme tokens |
| `src/react/workspace/shell/` | App bar menus, selection toolbar, tool rail, view tabs and status bar |
| `src/react/workspace/legacy/` | `LegacyChartAdapter` (the compatibility operations over existing chart machinery) and the pane-view conversions for the grid and for tiling |

The layout lab stays in `src/react/prototypes/layoutLab/` as a quick way to compare engines on a
project. It uses the workspace's engine and conversions; its gridstack, dockview and mosaic modes
are its own.

### Layout modes

Each view is shown in one of two modes, chosen in the status bar or the View menu, so that the
team can try both on their own projects before the layout checkpoint decides.

- **Grid**: the 12-column grid, as before.
- **Tiling**: the charts fill the canvas, which scrolls when they need more height. Drag a card's
  header onto an edge of another to split it, or onto its middle to stack them as tabs; drag a
  divider to resize both sides. Dockview shows and edits it, but the workspace keeps the tiling
  in our own format (`Tile` in `tiling.ts`): a chart, a tab group, or a row or column split with
  percentage sizes. Another tiling library, such as mosaic, can replace dockview behind
  `Tiles.tsx` without changing the format.

What the modes remember, and how they differ:

- A view keeps both layouts while it is open: switching mode loses neither. The first tiling is
  made from the view's old panes (`tilePanes`), which keeps more of their arrangement than the
  grid does. View → Re-tile from the original view makes it afresh.
- Nothing is saved yet: a view opens on the grid, as converted. The mode and the tiling are in
  Copy JSON, as candidates for the persistence checkpoint.
- Tiling has no lock. Hiding a chart takes its tile out, and showing it again adds it along the
  right edge. A new chart goes beside the selected one, and a copy beside its original.
- Full screen works in both: the card covers the canvas and the others keep their size behind
  it, so none is redrawn.
- Below a 960 px canvas, where the grid is no longer editable, a tiling is shown by the grid as
  one chart above another in the tiling's reading order. Nothing is edited there, so there is no
  third layout to maintain.

### Changed, small hooks

| File | Change |
|---|---|
| `src/lib/browserSettings.ts` | Add `workspacePreviewSetting` (off/on), listed under Feature previews, like Convert legacy charts |
| `src/modules/project_bootstrap.tsx` | Select the workspace preview path early and construct its compatibility adapters |
| `src/charts/ChartManager.js` | Only the smallest hooks the legacy adapter proves necessary; no workspace state or persistence ownership |
| `src/charts/BaseChart.ts` | Settings opens in the inspector when the workspace is active, otherwise the floating dialog as now. Remove the pane drag and resize from hosted charts |
| Python view writers and routes | No change before the persistence checkpoint |

## Day by day

Progress at 2026-11-30: days 0 and 1 are done. Day 2 has the frame, view tabs, theme toggle, the
card header, and full screen, lock, duplicate and delete. The tool rail now holds the selected
chart's own tools, so a chart no longer shows a second toolbar over its plot. The toolbar on the
selection, planned for day 3, is in. The app bar's menus are in, without saving: Save and Save as
wait for the persistence checkpoint, so the existing menu bar stays above the workspace for now.
New view still saves the new view the old way, as the add-view button already did.
Day 3 has the docked inspector: chart settings, the chart list with hide and lock, and data sources
with row counts and columns. Charts with dialogs of their own still open them from the card menu, and
a popped-out chart keeps its floating dialog in its own window.

| Day | Work | Done when |
|---|---|---|
| 0 (complete) | Trace the integration boundary and record workspace-session, adapter, readiness and future project-data responsibilities | Implementation can start without assigning new workspace ownership to `ChartManager` |
| 1 | Preview setting. Wait for `view_loaded`; mount the workspace with the lab's grid and cards through the minimal adapter. Convert the pane view in memory. Keep legacy panes measurable but covered | A real project opens with the preview on, showing every chart in one grid you can drag and resize |
| 2 | The frame: app bar and menus, status bar with view tabs, tool rail, light/dark tokens. Card header with full screen, lock, duplicate, delete | It looks like the prototype around real charts, in both themes |
| 3 | Inspector: docked settings, chart list, data sources (leaving room in the Data tab for a computed table's status, source chain and parameters). Toolbar on the selection | Selecting a chart edits it in the side panel. No floating dialog |
| 4 | Add chart, filter bar and responsive laptop/tablet widths. Run the layout checkpoint | Shared evidence supports a team choice of grid, tiling or hybrid |
| 5 | Run on the test projects (spatial, 23 charts, 3 data sources), fix what looks wrong and produce the demo build | The team can run it and decide whether to continue |

Durable save/reload is the next slice after the persistence checkpoint. It is required before
the preview can merge, but it does not block judging the initial workspace.

## Layout checkpoint

Keep the in-house grid as the starting implementation, then time-box a minimal tiling or hybrid
comparison before hardening layout-specific UI. Run the same Playwright scenarios against both
through roles and `data-chart-id`, never engine-specific selectors:

- resize an adjustable 2/3 arrangement
- move selected charts between regions
- exercise the remaining dense top-level cases and measure unrelated-chart displacement, while
  recognising that chart-internal grids will increasingly group repeated similar charts and
  reduce pressure on the workspace layout manager
- enforce minimum usable chart dimensions and prevent thin slices
- avoid making individual charts taller than the viewport without a clear reason
- check desktop and narrower laptop/tablet widths
- host existing spatial charts on the WebGPU backend without geometry reloads, with a quick
  WebGL pass while it remains the fallback

Playwright supplies repeatable geometry assertions, measurements and screenshots. People try
the same workflows and decide which feels better. The outcome can be a grid, tiling or a
hybrid; the seam lets the workspace survive that choice. Workspace-level and chart-internal
layout remain independent implementations, but their spacing, resize affordances, breakpoints
and movement should feel like one coherent layout system rather than unrelated controls.

## Persistence checkpoint

Before adding durable save/load, agree:

- the canonical TypeScript/JavaScript schema for workspace state
- how Python models or writers are generated from, or validated against, that schema
- the versioned on-disk shape and whether `views_v2.json` is still the right isolation boundary
- conversion and migration rules
- one schema mechanism and one version rule across `views_v2`, `datasources_v2` and
  derived-table specifications: refuse a newer version rather than misread it, and keep new
  formats in files that older runtimes never read
- how a chart records its data binding, so that a table instance can be added later without
  building "data-source name = table identity" into the format
- how highlights and other row selections are saved, since row indices stop being valid when a
  table is recomputed or reordered
- how filters and selections refer to categories. The format stores a reference that the data
  layer resolves; whether that is a label, a code or a stable identity is settled there (see
  Data and samples below)

The workspace uses an internal model behind a repository boundary, so this decision does not
block the initial visual and interaction showcase. It does block a mergeable preview.

## What gets checked

- On the three lab projects, at 1440, 1024 and 768 px: no overlaps, no chart outside its card,
  no chart collapsed below the agreed minimum, and stable placement after gestures.
- At 390 px, the basic fallback does not overflow or expose unusable editing controls.
- The layout checkpoint's shared Playwright scenarios and screenshots run against each candidate.
- `pnpm exec tsgo`. Python route tests are added when persistence is implemented.
- Spatial charts don't reload their geometry on a drag, checked on the WebGPU backend
  (`perf.ts`, turned off afterwards).
- A walk through every menu item and card action, in light and dark.

## Risks

- **Real charts misbehaving in the new frame.** This derailed the last attempt. The lab found and fixed the main causes (legacy drag, stray resize handles, overlays, redraws mid-gesture). Anything new is fixed in the card host, not per chart.
- **Settings components that assume a floating dialog.** Spatial, Viv, genome browser, table and gate charts have their own dialogs. They keep opening those in the showcase.
- **Keeping the compatibility substrate measurable.** The legacy panes must remain connected
  for initial chart construction while taking no visible space or pointer events. A later
  neutral staging host removes this dependency.
- **The week slipping.** Days 1–3 are the look and feel. If time runs short, the filter bar and narrow widths shrink first, not the frame.

## After the showcase

- The team runs the preview and reacts, on the branch and then on `main` behind the preview setting. We iterate, as many rounds as needed, before it becomes the default.
- Decisions the team weighs in on with the real thing in front of them:
  - scrolling grid, tiling or a hybrid
  - the saved format
  - schema ownership and Python derivation
  - the longer-term project/data lifecycle
  - the inspector for charts with their own dialogs
  - how filters are shown
  - MDV-wide theming
  - undo
  - when the preview becomes the default (the v2 release, below)
- Only then: the PRD and build issues for the rest, if the verdict is yes.

## Decision backlog

These questions are deliberately kept here, next to the running showcase, rather than split
into ticket files. Settle them with the real UI in front of the team. Record durable decisions
as ADRs.

### Inspector and chart chrome

- Which settings can the docked inspector render from `getSettings()`? Decided for the showcase:
  it uses `getSettings()` as it is, with no special seam to avoid it (see Settings model below).
- What happens for spatial, Viv, genome browser, table and gate charts with custom dialogs?
- What do popped-out charts use when no workspace inspector is present?
- What do the Chart, Charts and Data tabs own, including multi-selection?
- How does the Data tab show provenance for computed or derived tables (status, source chain,
  parameters), beyond row counts and columns?
- Where do plugin actions, annotations and the old per-data-source menu actions move?
- Which current actions belong in the card menu, toolbar, app menus or a later command palette?

### Settings model

A later review, orthogonal to this PR. Nothing here blocks the showcase.

**Known limit.** `getSettings()` mostly copies values when the settings are opened, so a change made
another way (a popped-out chart's own dialog, for example) may not show until they are opened again.
The chart is right; the displayed value is old. The floating dialog has the same limit, but a docked
panel stays open, so people may notice it more. The showcase accepts it.

Direction from review:

- Find a better model for settings and how their state is represented, covering the disparity
  between Add chart and settings.
- Chart schemas, which can carry metadata such as parameter ranges, should be able to form the basis
  of it. Work to make the schemas valid is under way; they should then be used for behaviour, not
  just information.
- The same part of a config will often be editable in several ways. If axes and labels can be
  changed by direct manipulation, for example, they must stay in sync with settings.
- Not every setting changes a config value. "Center plot" on a scatterplot is an action.

Proposed, not decided:

- A setting is a view onto a config path that reads the live value, with its label and range from
  the schema. Direct manipulation writes the same path.
- Actions sit beside config paths as commands.
- Add chart shows a schema's required fields with sensible defaults, and settings shows them all.

Open questions:

- Where do settings live that depend on runtime state, or whose list changes with another setting?
- How do charts move over one at a time while others still use `getSettings()`?

### Tools and filters

- Which of Select, Lasso, Pan, Zoom, Polygon and Modify belong in the shared rail?
- How does the workspace show which charts support and respond to the active tool?
- What filter description contract must a chart provide: summary, data source, passing rows and
  clear action?
- How are linked-data-source and colour-legend filters represented?
- What does the filter bar show for charts that cannot yet describe their filters?

### Data and samples

These belong to the data-layer work (`DataStore`, loaders, computed columns) rather than to this
PR, and do not block the showcase. They are listed so that the workspace does not close them off.

Direction from review:

- One view can show charts on tables from several samples or slides at once.
- Charts on the same table share its loaded columns, and columns nothing uses can be freed.
- Selections can link across slides.
- Tables are joined when needed, without concatenating all samples up front.
- Charts stop depending on `columnIndex[field].data`, as part of a wider TypeScript/React pass.
- Datasources and their stores live in one observable project-level model that the workspace and
  charts react to, rather than `ChartManager` announcing changes (see "Replacing a store (#736)"
  above).

Open questions:

- **Table identity.** ADR 0023 makes a datasource one table. Two charts that both say `cells` but
  resolve to different tables through their local context are a different model. Which is it, and
  does ADR 0023 need superseding?
- **Which selections link across slides?** Shared keys and categories may carry over. A lasso
  drawn in one slide's coordinates usually has no meaning on another.
- **Row identity.** Does every table declare a key column, so that highlights and gates need not
  save row indices?
- **Category identity.** Codes break when a table is recomputed or two tables order `values`
  differently. Labels break when someone renames categories (`'0'` to `'T-cell'`), where a view
  may be better off keeping its assignment. Explicit rules are needed for renaming, recomputing
  or reordering, merging or splitting, and categories present in only one table. Today
  `CategoryDimension` filters match by label, and a label that is not found matches no rows.

Options raised but not decided: a column cache keyed by table instance and column, with
reference-counted leases and an LRU; selections held as predicates over keys or columns rather
than per-store row bitmaps; a stable category identity separate from its label.

### Theme, undo and rollout

- What becomes the one token source across legacy CSS, Tailwind/shadcn and MUI?
- Where is light/dark stored, and which existing variables map to the new tokens?
- Does first-release undo cover only layout, or also chart creation, settings and filters?
- What evidence is required before the preview becomes the default? Start from the v2 checklist below.
- What evidence is required before the pane workspace and `views.json` can be retired?
- Can the static build consume the new workspace format before retirement?

## Merging and the v2 release

Two separate gates. Feedback is gathered between them, by more people once the preview is on
`main`.

### Gate 1: merge to `main` behind the preview setting

Nothing changes for anyone who has not turned on Workspace preview. The design need not be final;
people building on it need to be able to rely on `main`.

- CI passes on the branch with `main` merged in.
- With the preview off, the shared code behaves as before: the selection-tool Playwright specs
  (`scatter_selection_tools`, `density_grid_selection`) pass.
- The dev server hot-reloads as on `main` (#706, fixed in #740).
- The layout lab and its libraries (mosaic, gridstack 14) stay out of the production build.
  Dockview is in it, in a chunk loaded only when a view is tiled.
- The pull request lists every change to shared code.

### Gate 2: make it the default (the v2 release)

This changes the UI and the saved view format, so it is a major release, coordinated across
PyPI, the docs and the website.

- **Tried.** The showcase checkpoints are resolved, each naming who tried it and on which of
  their own projects.
- **Saved views.** The new view format is settled, and old views convert. Demo projects should
  look right, not only load.
- **Docs.** `docs/extradocs/views.md` and `datasource.md` rewritten; the Sphinx docs checked for
  panes and title-bar icons; `mdvtools` docs and examples for building views in code.
- **Release.** A `Changed` entry in `CHANGELOG.md` explaining the switch, and whether the old
  layout can still be chosen; an off-schedule 2.0.0 of `mdvtools` (see `docs/releasing.md`).
- **Website.** Updated with the release. It is not in this repository, so it needs an owner.
