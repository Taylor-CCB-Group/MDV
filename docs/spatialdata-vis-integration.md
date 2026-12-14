# SpatialData.js integration notes (MDV)

Living log for MDV ↔ `@spatialdata/*` integration. Architecture and phased roadmap:

- [MDV integration](https://taylor-ccb-group.github.io/SpatialData.js/docs/vis/mdv-integration)
- [Headless viewer](https://taylor-ccb-group.github.io/SpatialData.js/docs/vis/headless-viewer)
- [MDV release checklist](https://taylor-ccb-group.github.io/SpatialData.js/docs/vis/mdv-release-checklist)

## State model

MDV owns `chart.config.renderStack` (MobX observable). The spatial chart composes rendering from `useSpatialCanvasRendererFromLayerInputs` + `SpatialViewer` (not the `SpatialCanvasViewer` black box) so MDV can publish the **Image Layer Registry** and wire **App Viv Extensions**. Tooltips remain MDV-owned (`renderTooltip={false}`); do not re-expose upstream internal tooltip paths that are not yet correct for MDV.

Chart root config owns chart/view concerns such as region, MDV overlay settings, and `viewState`. Render-stack entries own layer implementation concerns such as image channel settings (`entry.props.channels`). Viv channel/image settings are not part of the SpatialData chart root config.

The main integration concern is the MDV ↔ SpatialData.js render-stack boundary, not the local file count. MDV currently keeps a small adapter layer around that boundary to preserve object identity for spatial layer configs, cache cloned host deck layers, and force viewer refreshes without re-entering expensive geometry loads on cosmetic edits.

For this PR, keep that adapter local to MDV and make its invariants explicit before proposing SpatialData.js API changes. A follow-up SpatialData.js design opportunity is a render-stack adapter/hook that accepts a mutable stack plus a version token and returns identity-stable layer inputs and host deck layers.

Call the local boundary the **Render Stack Adapter**. It owns conversion from MDV's MobX-backed `config.renderStack` into SpatialData.js viewer inputs, including layer-config identity preservation, host deck layer clone caching, and explicit version-token refreshes. Viewer components should pass stack state into this adapter rather than coordinating cache invalidation, host fingerprints, and MobX observation directly.

Expose the adapter primarily as a React hook, backed by small pure helpers for testable transforms. The hook owns refs, cache lifetimes, memo dependencies, and host-layer fingerprinting; the chart component consumes viewer-ready `layers`, `layerOrder`, and `deckLayers`.

Keep the Render Stack Adapter read-side only. Stack editing remains in the render-stack control layer (`useRenderStackMutation`, `useRenderStackEntry`, insert/remove/reorder/default helpers), so config mutation behavior stays distinct from viewer input adaptation and performance caching.

Keep layer panels type-specific for this PR. A later pass can consolidate repeated panel controls, but this pass focuses on state adapters and helper boundaries around render-stack control and viewer input adaptation.

Organize `src/react/spatialdata` helpers around these responsibilities:

- **Render Stack Adapter** — read-side hook for SpatialData.js viewer inputs; owns layer-input cache, host fingerprinting, host clone caching, and generation-based refreshes.
- **Render Stack Control** — MobX-facing mutation hooks plus pure edit operations; owns patch/insert/remove/reorder behavior for `config.renderStack`.
- **Render Stack Defaults** — stack creation, normalization, available spatial entries, and default layer props. Prefer "defaults" over "seed" in names because it describes the domain role more directly.
- **Image Layer Runtime Bridge** — runtime-only helpers (`image_layer_runtime.ts`): `channelId`-keyed histogram stats, viewer UI array sync, tone → `vivLayerProps` mapping. Persistence is `useLayerChannelState` (upstream), not a local MobX bridge.

Leave orthogonal helpers separate: host overlay IDs, view-state bridging, spatial feature tooltip formatting, and table association placeholders.

Merge the current entry-state and mutation helpers into `render_stack_control.ts`, with pure stack operations first and MobX/React hooks second. This keeps all `config.renderStack` editing behavior under one named responsibility.

Keep `spatialEntryAsLayerConfig` with the adapter/read-side conversion code, not with mutation/control. It projects a stack entry into SpatialData.js `LayerConfig`; control hooks may use it for UI convenience, but it is not part of stack editing semantics.

Move host-layer fingerprinting and clone caching into the Render Stack Adapter. `host_overlay_ids.ts` remains the small vocabulary module for MDV overlay IDs, while the adapter owns the performance-sensitive mechanics that turn host stack entries into viewer-ready deck layers.

Move `createMdvHostLayerResolver` into the Render Stack Adapter too, so the chart component imports one module for the render-stack read path. Keep `host_overlay_ids.ts` purely declarative: MDV overlay IDs, labels, and host-layer ID conversion helpers.

Protect this refactor with a small number of focused Vitest unit tests for adapter/control/defaults behavior, especially object identity and cache invalidation. These tests should create useful friction against accidental performance regressions without exhaustively locking down implementation details. Prefer tests under `src/tests/react/spatialdata/`; defer Playwright coverage unless the user-visible dialog behavior changes.

Keep the adapter mostly MobX-neutral: the caller passes the mutable stack plus an explicit version token, and the adapter returns identity-stable viewer inputs. The token may remain named `renderStackGeneration`; the important point is that it exists to avoid garbage churn from replacing/cloning render-stack objects on cosmetic edits. Mutation/control remains the MobX-aware layer. The token should be clearly marked as an intentional, narrow refresh signal, not as a general state-management pattern.

Add a short code comment next to `renderStackGeneration` explaining that it is an intentional version token for in-place render-stack edits and exists to refresh adapter outputs without replacing stack objects or causing layer/data churn.

Do not leave compatibility re-export files for old helper names. These helpers are branch-local implementation details, so update imports to the new module boundaries and delete dead files rather than preserving aliases.

Remove the unused `refreshRenderStackShell` helper. Replacing only the stack shell can be revisited later if it proves cleaner without reintroducing layer/data churn, but this pass uses the explicit narrow refresh token.

Possible follow-up: consider publishing MDV to npm so SpatialData.js can exercise real MDV integration points without local worktree/link setup. This is an integration enabler, not part of the adapter refactor.

## Local linked `@spatialdata/*` (pre-publish verification)

To iterate on an upstream fix against this MDV worktree before publishing another `@spatialdata/*` patch:

```bash
# optional if checkout is not at ~/code/www/SpatialData.ts or ../SpatialData.ts
export SPATIALDATA_ROOT=~/code/www/SpatialData.ts
(cd "$SPATIALDATA_ROOT" && pnpm build)   # or watch the packages you edit
pnpm link:spatialdata
# restart Vite; clear cache if needed: rm -rf node_modules/.vite
```

Restore registry packages with `pnpm unlink:spatialdata` before committing dependency pins.

Note that `resolve.dedupe` and `server.fs.allow` in `vite.config.mts` are what make a linked checkout usable — without them you get two copies of deck/luma/React (`DECKGL_FILTER_COLOR: no matching overloaded function`) and 404s on the linked packages' non-JS assets. Both are gated on a link being present.

## Who owns fill colour

The viewer does, for any column in the annotating table's `obs`. MDV supplies the
*scheme* — the palette, the domain — and the viewer does the reading and the
encoding. Everything else stays MDV's.

The routing is one question, asked in `obsColumnNamesForElement`: **is this column
in the table's obs?**

| | Colour comes from | Why |
|---|---|---|
| Column in obs | `fillColorByColumn`, with MDV's palette attached | The viewer can read it, so it should |
| Column not in obs | `featureState.fillColorByFeatureId` | Gene scores, `mdv_cell_id`, anything computed at runtime — the viewer has no way to reach these |
| Filtering (`hiddenFeatureIds`) | Always `featureState` | Cross-filtering is MDV's, and no column in obs can express it |

`fillColorSchemeFromDataStore` is what makes the first row safe. It turns an MDV
column into viewer config: a categorical column becomes
`categoricalPalette: { byValue }` — colours named by category, so the viewer cannot
reorder them — and a numeric column becomes `numericRamp` (the bins
`getColumnColors` already produced) plus `numericDomain` from the column's
`minMax`. A column drawn on the canvas therefore matches the same column in every
other MDV chart, log scale included: the log remap is baked into those bins, which
is why nothing sets `numericScale` (doing both would apply it twice).

This replaces an earlier arrangement where MDV computed every feature's colour and
kept `fillColorByColumn` out of viewer inputs entirely. That was defensible while
`fillColorByColumn` could not express an MDV palette — it could only cycle an
index-ordered list, which is not the same thing as naming a category's colour — but
it cost a `Record<string, [r,g,b,a]>` with one entry per cell on every filter
change, and it produced a saved render stack that only looked right inside MDV.
Named palettes and pinned domains landed upstream in the same release as the
categorical/string fixes; see the version note below.

`withPreservedFillColorsWhileLoading` survives, scoped to the per-feature route
alone. It covers MDV's asynchronous `loadColumnSet`, which the viewer knows nothing
about. Columns the viewer owns are covered by the viewer's own last-good retention.

### Tooltip fields

Split along the same line as fill colour. `splitTooltipFields` hands the viewer the
fields in the table's obs, which it reads and formats itself, and MDV keeps the rest:
`useAssociatedShapesLayerInputs` projects each layer's `tooltipFields` down to its obs
fields, loads the others from the datasource, and `mdvTooltipItems(entryId, featureId)`
reads them from the feature's datasource row at hover time. The chart appends those items
to the viewer's tooltip. Without that, a gene score chosen as a tooltip field showed
nothing — the viewer has no way to reach it.

The hover handler goes to `SpatialViewer` as its `onHover` prop. Passing it inside
`deckProps` does not work: `SpatialViewer` spreads `deckProps` and then sets `onHover` from
its own prop, so a handler there is overwritten with `undefined` and no feature tooltip
ever appears.

### Columns that keep moving

MDV's column picker can also return a `RowsAsColsQuery` — an "active link", whose
column is whatever the linked datasource has selected *right now*. A layer config
has nowhere to put that: `fillColorByColumn.columnName` and `tooltipFields` are
plain strings by design, because a saved Render Stack has to mean the same thing to
a reader that has never heard of MDV's links.

So the query stays on MDV's side of the layer props, under `mdvFieldSpecs`, and
`projectMdvFieldSpecs` writes the concrete fields from it whenever it resolves
somewhere new — see `field_spec_projection.ts`. The spec is the source of truth and
the concrete fields are derived, which is why the picker stores a spec even for an
ordinary column: a config where the two could disagree is one where the last writer
wins at random. `withoutMdvFieldSpecs` takes it off at the viewer boundary.

Gene scores live in a linked datasource, never in obs, so an active-link colour
always takes the per-feature route above. Before this existed the picker offered the
tab and the handler dropped anything that was not a string, so choosing an active
link did nothing at all — silently.

## The layer dialog

One place for everything about how layers look. Chart settings hold only chart-wide
options (name, region, rendering backend) and a button that opens the dialog.

- **Inline properties.** Expanding a row (chevron or name) opens that layer's controls under
  the row. There is no separate bottom “select a layer” pane.
- **Full catalog.** Store elements not yet in the stack appear as greyed **available** rows
  (`listSpatialElementsMissingFromStack`) with an unchecked visibility checkbox; enabling one
  inserts a stack entry. Visibility for stack rows is the checkbox (no on/hidden/available
  chips). Status chips mark only **`solo`** and **`error`**.
- **Solo.** Dialog-only: hides every other stack entry, with Exit solo restoring visibility.
- **Filter.** A search box at the top of the dialog filters the catalog by name.

- **SpatialData elements** are sortable rows. **MDV data** lists the host overlays that
  mean something to a user — data points, gates, gate labels — in a section of their own,
  because host layers always draw above SpatialData layers and cannot be reordered among
  them. They cannot be removed either: `mergeHostOverlayEntriesInPlace` puts them back.
  The grey (filtered-out) scatter follows the data points' visibility
  (`DECK_OVERLAY_VISIBILITY_FOLLOWERS`); the selection overlay belongs to the selection tools.
- The **Data points** layer's properties are the GuiSpecs from
  `SpatialDataMdvReact.getDataLayerSettings()` — BaseChart's colour folder plus the shared
  scatter settings — rendered with the settings dialog's controls via `SettingsGuiList`.
  They used to be chart settings; they still write the same config fields.
- **Names.** A layer's name is `props.displayName`, the only open part of a render-stack
  entry (its top level is a strict schema). `withoutMdvOnlyProps` takes it off at the
  viewer boundary along with the field specs. Unnamed layers that show the same element
  are numbered in stack order (`renderStackEntryDisplayName(entry, stack)`), so duplicates
  can be told apart before anyone renames them.
- **Labels appearance** (colour, filled, fill/outline opacity, outline width) is the labels
  layer's `channels`. `patchRenderStackEntryPropsInPlace` merges `channels` field by field,
  so its key list covers the labels fields as well as the image ones; without them those edits
  would be dropped once a layer had any saved channels.

- **Opacity from brightness** (image layers; `AlphaFromIntensityControls`) is sd.js's
  `alphaFromIntensity` (`threshold`, `gain`) on the entry's props. It makes dark pixels
  transparent, so a fluorescence image can be drawn over brightfield. WebGPU's raster layer
  reads the prop itself. On WebGL it needs `AlphaFromIntensityExtension`, which MDV's
  `vivImageExtensionResolver` adds to that layer only: the extension is not neutral when the
  option is off (threshold 0, gain 1 discards black). The two extension lists keep their
  identity, so deck sees a change of extensions only when the option is switched.

### Groups and compositing

The stack is a tree (schema v2). sd.js draws it with `renderStackToDeckLayers`, in the
single view (`VivSpatialViewer`, given `useRenderStackStructure`) and in the density and
colour grids (`SpatialCellGrid`, whose shared layers are then wrapped once more by
`sharedCellLayersGroup`). MDV edits it, and sd.js decides how it draws (ADR 0007 upstream):

- **A group** has `opacity`, `blendMode` and `isolate`. Pass-through (the default) multiplies
  its opacity into each child. Any other mode, or `isolate`, draws the children into a
  target of their own (`IsolatedGroupLayer`) and composites that with the group's opacity
  and mode. Opacity is the row's slider; mode and "Draw as one layer" are in the row's
  blending popover (below). Both are edited in place. Opacity and mode change layer inputs, so they bump `renderStackPropsGeneration`, never
  `renderStackGeneration`.
- **A layer's own blend mode** (`props.blendMode` on a spatial entry)
  takes effect only inside an isolated group, at any depth. There sd.js draws the layer as a
  one-member isolated group with that mode. Elsewhere it draws as normal, and the popover and
  the row badge say so. `normal` is stored as no mode. The mode is placement, not
  appearance: only `useRenderStackStructure` carries it to the viewer, and
  `renderStackSpatialRevision` ignores it. So `setLeafBlendMode` writes it with no
  generation bump, and a change re-renders through the structure key alone. A capture
  with `perf.ts` shows two `adapter.sync` and no `shapes.loadRenderData` per change.
- **Compositing operators** (`intersect`, `cut-out`, `xor`, `clip`) make a layer or group
  a mask on what is below it *inside its isolated group*. A top-level group with one draws
  as normal. The select lists them under "Masks" and warns when they are inactive.
- **Set from the layer list, not the properties pane** (`CompositingButton`). Each row that
  can blend (SpatialData layers, groups, the data points) has one control: a faint icon
  while the compositing is the default, or a badge naming it (`compositingBadge`; dashed
  means "saved, but drawn as normal here"). Clicking it opens a small popover by the row
  (`CompositingControls`), with one plain line on what the setting does. It is one element
  whichever it shows, because the popover is anchored to it while a change turns the icon
  into a badge.
- **The data points** are composited through `group:data-points` (`setDataPointsCompositing`),
  which exists only while their compositing is not the default. It is always top-level, so
  it does not offer the operators. Its popover also has opacity, as the data points row has
  no slider.
- **Runtime fix.** `isolated_group_fix.ts` gives a blended layer's one-member group a
  sublayer id of its own (`-blend`). sd.js gives the wrapper the layer's id, and deck 9.4
  transfers state between same-id sublayers whatever their class. Remove the fix once sd.js
  scopes the wrapper's id itself.
- MDV overlays (data points, density, gates) cannot be moved into user groups: they stay
  above SpatialData layers, and the grid takes the selection, gate labels and density out of
  the shared stack.

### Layer status

The renderer reports each SpatialData layer's `EntryStatus` (`onEntryStatusChange`): load
errors, and notices such as `element-issues` (slow raster layout, or a coordinate system
with no length unit), `table-rows-unmatched` and `preload-truncated`. The chart keeps them
in `entryStatuses` (`entry_status.ts`).

- Errors and notices, other than storage issues (below), are shown in the layer dialog (an
  alert above the layer's properties, and an icon on its row), the status panel and the menu
  pip.
- Retryable errors offer **Retry** (the renderer's `retryEntry`).
- `entryStatusForDisplay` keeps only the shown coordinate system's unit issue. It also drops
  points notices, as sd.js's own viewer does, because the points panel reports truncation.
- MDV words each issue's `Remedy` itself (`describeRemedy`).

- **Storage issues stay quiet.** An element's `element-issues` (no pyramid, oversized chunks,
  no length unit) describe the data, not the layer (`splitStorageIssues` in
  `data_quality.ts`). They never light the row icon or the menu pip. The layer dialog notes
  them on one muted, collapsed line, or not at all with the "Data quality notes in layer
  dialog" preference (`dataQualityNotesSetting`). Load errors and other notices keep their
  alert.
- **Settings › Data › Data quality** (`DataQualitySection`) is the one place they are listed in full.
  It covers every SpatialData store the project's regions point at, with
  `SpatialData.assessIssues()` per element. A missing length unit is one row per coordinate
  system, naming its elements. Each issue shows its remedy. It is a listing only: nothing
  there is dismissed or hidden.
  - Stores are read through the page's shared reader (`sharedSpatialDataReader`), the one the
    charts use. A store a chart has opened is listed at once; any other waits for **Check**,
    so opening Settings never starts reading a remote store.
  - The remedy is data (`Remedy`). That is what a future fix from here would act on: asking
    the server to rewrite the store with spatialdata-js-util.
  - The section also lists every datasource with the validation findings recorded against it
    (`ValidationFindingsStore`), so it shows even in a project with no SpatialData. These are
    datasources.json entries that fail `DataSourceSchema`, and problems found as a column's
    data arrive: a `text`/`text16`/`multitext` column with no `values` (it is shown with
    placeholder labels, `<field>_<code>`), or codes beyond its `values`. Chart configs that
    fail validation are listed there too, and the "Data quality notes in layer dialog"
    setting sits at its foot. Beside it under Data is the project's own JSON (datasources, views,
    state). Data opens first when there are findings.

This replaced MDV's own raster-layout check (`raster_health.ts`), which moved into
`@spatialdata/core` 0.17. It is distinct from `layer_failures.ts`, which turns off layers
that fail while *drawing*.

## A cell per region

`grid: { by: "region" }` draws a cell per region of the chart's datasource (each region with
`spatial` metadata), from one deck (`SpatialRegionGrid`, on `DeckCellGrid`). The chart's
`region` still picks the store its render stack is seeded from and the layer dialog reads.

- **The render stack is a template.** Every cell draws the chart's one stack against its own
  store: an entry names an element, found by name in each region's store. Similar stores (the
  same Xenium panel) need no per-region config. A store without an element just lacks the layer.
- **Each cell is a renderer.** `RegionCellLayers` runs `useSpatialCanvasRendererFromLayerInputs`
  for its region and hands its layers, ids prefixed with the cell's view id, up to the grid. It
  is memoised: the grid renders again on every report, and a cell rendered again would report
  again, in a loop.
- **Only cells in view load.** A cell scrolled out unmounts its renderer and drops its layers.
- **Points.** The chart's `background_filter` is ignored in a region grid
  (`getActiveChartScopeFilters`), so the points layer has every region's rows. The grid takes
  the points' layer as the adapter resolves it (the entry's id and inherited opacity), splits
  its rows and highlighted rows by `region_field`, and clones it per cell, mapping picks back to
  positions in all the rows for the layer's own handlers. Each cell composes its clone with its
  other layers through the stack, so the data-points group's opacity and blending apply.
  Regions with no rows left are left out unless `hide_empty` is false, counted from the chart's
  own points layer while the stack's is hidden.
- **A store that can't be read** shows its error over the cell, with Retry (the reader's
  `retry`, which starts every failed read again).
- **Views are per cell**, fitted to each region when it has none. They are kept on the chart
  (`regionViewStates`), not in the grid, so they survive the grid being turned off and on and
  a region being filtered out and back, and `getConfig` saves them, without regions the
  datasource no longer has. `link_views` moves every cell as the one being moved moves on
  screen (the same change of zoom, the same pan in pixels; `moveRegionViews`), so each keeps
  its own framing. A link to the same world view would suit stores in one aligned coordinate
  system; it is not there yet.
- **No crosshair.** Its lines mark the same offset in every cell, which only means something
  when the cells share a view (the density grid). Single views have none either.
- **Image controls.** The layer dialog's histograms come from one cell's images: the chart's own
  region when its cell is in view, else the first cell in view. That cell publishes the image
  layer registry, with its `region`, and the panel names it. The channel settings themselves are
  the stack entry's props, so they apply to every cell. Overlaying the histograms of every
  region in view would show whether one set of limits suits them all; that is not done yet.
- **Feature tooltips.** Each cell registers a hover handler with the grid, which sends a pick
  to the cell it was made in. The cell strips its view id from the picked layer's id, asks its
  own renderer for the feature, and adds its own region's MDV tooltip items. As in the single
  view, the top pick wins, so where the MDV points cover a shape the shape has no tooltip.
- **Not in cells yet:** selection tools, gates, density, grey (filtered-out) points and layer
  status.

## Colour grids

The chart colours its points by `color_fields` (see `src/react/colorFields.ts`), a list of columns
like `densityFields`, so an active link is just one of its values. One view is coloured by the
first column. `grid: { by: "color_fields", split }` draws cells from it:

- `split: "columns"` (the default): a cell per colour column, each drawing every point coloured
  by its column (`recolorPoints` from `useScatterplotLayer`). Each cell's copy builds all its
  attributes, so the cost grows with the cells in view. The legend is hidden; each cell is
  labelled with its column.
- `split: "categories"`: a cell per category of the first colour column (`text` or `text16`),
  each drawing that category's points (`subsetPointsLayer`, as the region grid does). The rows
  are split once per change of rows (`partitionRowsByCategory`), not per cell.

Both share the density grid's frame (`SpatialCellGrid`, on `DeckCellGrid`): one renderer, one view
state, the render stack drawn once a frame for every cell, but for the stack's points entry,
which each cell draws its own copy of. A cell's points sit over the stack, not in the stack's
order. Picks on a category cell's copy name a position in its rows: its handlers are given the
position in all the rows, and `SpatialLayer` reports the row as the pick's `object`, which the
point tooltip reads.

### A grid by a layer's fill colour

A shapes or labels layer's fill colour can make the cells instead:
`grid: { by: "layer_fill", layer: "<entry id>", split }`. Its colour picker's spec
(`mdvFieldSpecs.fillColorByColumn`) holds several columns only while it does; the layer itself,
and any reader of the saved stack, takes the first (`projectMdvFieldSpecs`).

- `useLayerFillGridCells` makes the cells from the columns of the table annotating the layer's
  element, which need not be the chart's datasource: a cell per column, or per category of the
  first.
- `withLayerFillCopies` replaces the layer in the layer inputs, before the table association,
  with a copy per cell, its id under the cell's view id and its `fillColorByColumn` the cell's
  column. The renderer loads the element's geometry once, keyed by element, and builds each
  copy's attributes; the association builds each copy's feature state (colours from MDV, or the
  viewer's palette for an obs column) as for any layer. Split by categories, every copy takes the
  first column, and the association draws only the copy's category's features
  (`categoryByLayerId`: the visible rows of that category, cached on the rows and the column's
  data).
- `StackCellGrid` draws the stack in two shared groups, below the layer and above it
  (`splitRenderStackAt`), with each cell's copy between. An isolated group holding the layer is
  split with it, so its two halves composite separately, and the copies do not get its blending.

The Grid dropdown offers only layers whose element a table annotates (`layerGridSplit`, the
association the layer panels use), each with the split its colour column's type allows, and the
layer and split the chart is a grid of. In the layer list
that layer's row has a grid icon (`GridByIcon`, placed by `griddedEntry`) beside its table icon, as
does the row of a collapsed group that holds it. The MDV data rows get it the same way: Data points
for a grid of the chart's colour, Density for a grid of density fields.

The copies are made for every cell, not only those in view, and each costs a pass over the
element's features when its column or the filter changes. An active link's change of columns
changes the cells, and with them the copies.

## The points layer panel

`PointsLayerPanel` is a bridge, not a leaf. The layer dialog is a portal with its own
React tree, so it cannot see the renderer hook's result; the chart publishes the live
`PointsDataEngine` on `chart.pointsLayerRegistry` (an effect in
`SpatialDataMDVReactComponent`, cleared on unmount) and the panel wraps its subtree in
`<PointsFeatureStateProvider>`. That engine must be the one the render path owns — it
holds the resident window, the feature catalog and the in-flight scans, so a second
instance would reload everything and answer different questions from the one drawing.
`resolveTarget` comes from the renderer hook for the same reason: panel reads have to
hit the cache keys the render writes.

Two consequences worth knowing before editing either panel file:

- Every component calling `usePointsFeatureState` needs `'use no memo'`. The hook
  re-renders on each engine notify via `useSyncExternalStore`, but the values it
  returns come from mutable engine state the React Compiler cannot see as a
  dependency — it would memoize the JSX and hold the pre-catalog branch on screen.
- The hook throws outside the provider, so the style controls take an
  `engineAvailable` flag rather than assuming one is present.

The feature selection persists as **names** (`featureNames`), never codes. For a
dictionary-only element — a Xenium `transcripts` has `feature_name` and no code
column — the codes are app-assigned from whichever catalog scan ran first, so a saved
code can come back meaning a different gene. The panel writes names and clears any
legacy `featureCodes` so the two can never disagree.

There is deliberately **no colour-by-feature switch**: `colorByFeature: false` does not
reach the deck layer upstream (SpatialData.js#147), so the control would be inert. The
flat colour control stays, with a caption saying what it actually does when the element
has features.

### On-demand feature loading

Selecting a feature whose points fall outside the memory cap triggers a feature-index
scan that fetches them. That scan runs in the **core parquet worker**, which
`ensureParquetWorker` starts alongside the zarr chunk worker. It is not optional:
`loadPointsMatchingFeatureCodes` throws outright without a worker rather than falling
back to the main thread, so without it a selection silently shows only whatever part of
the feature was inside the cap.

The worker was the points worker until `@spatialdata/core@0.9.0` renamed it, with no
aliases: it decodes and scans parquet for shapes as much as for points. MDV starts it
through `ensureWorkers` from `@spatialdata/vis`, which is the seam that hides how
differently the two workers are wired — the codec worker needs no configuration, the
parquet worker needs a URL MDV's bundler produces:

```ts
import { ensureWorkers } from "@spatialdata/vis";
import workerUrl from "@spatialdata/core/parquet-worker?worker&url";

ensureWorkers({ parquet: { workerUrl, requestTimeoutMs: 120_000 } });
```

That import is doing the work — it asks Vite to *build* the worker, shared chunks and
parquet-wasm included. The worker cannot ship self-contained, so there is no default URL
that survives being re-bundled into MDV's `assets/`.

Running a worker at all was impossible before `@spatialdata/core@0.8.0` — the published
worker entry was a CommonJS file in an ESM package, so `new Worker(url, {type: "module"})`
died on `require is not defined` (SpatialData.js#148).

The panel still gates its on-demand messaging on `isParquetWorkerEnabled()`: if the
worker ever fails to start, a greyed row must not invite a click that cannot work. From
0.9.0 that answer is trustworthy rather than optimistic — a worker that errors before
answering anything is recognised as never wired up and switched off, so every other
caller takes its main-thread fallback instead of stalling a request at a time.

Two things about the panel that follow from how the engine reports state, both easy to
misread:

- A feature is **"resident" if it has one point inside the cap**, not if all of its
  points are there. On an 8.07M-point element at the 4M default, all 541 features are
  resident. Rows whose resident count falls short of the dataset total are therefore
  classified `partial` and print `resident / dataset` — un-greyed, because they *are*
  drawn, but never claiming to be whole.
- A **failed** scan still draws: the render path falls back to filtering the resident
  batch, so the canvas shows a subset and nothing about it looks broken. The panel
  reports `matchingLoadState.failed` explicitly with a Retry, rather than letting that
  subset read as the complete answer.

## Minimum upstream version

**`@spatialdata/* >= 0.10.0`, and `zarrextra >= 0.5.0` with it.**

0.10.0 is what the pins ask for, though the *compile* floor is still 0.9.0 — nothing in
0.10.0 is breaking. The reason to pin it anyway is that it is the release where a points
layer stopped freezing the tab, and the numbers are not marginal.

The progressive preload used to run parquet-wasm's `ParquetFile.stream()` on the main
thread from above the worker gate, so enabling the parquet worker did nothing for it
(SpatialData.js#174). It now range-fetches and decodes in the worker and posts batches
back, so the coloured progressive paint survives and the main thread only copies each
batch into its accumulator. Upstream's measurement on a 4.83M-row Xenium transcripts
element capped at 4M, with a 12,448-feature panel: the preload went from *never
completing* (still running at 9.4 minutes) to 75 s, worst single task 113 s → ~4.2 s.

0.10.0 also virtualizes the upstream feature list (SpatialData.js#172), which matters
here only for the panels MDV does not own — MDV#542 did the same for
`PointsFeatureFilterPanel`. On the element above the two together were the difference
between a usable panel and a minute of frozen UI, and neither alone got there.

0.9.0 remains the hard compile floor: the points worker was renamed to the parquet
worker with no aliases, so `@spatialdata/core/points-worker`, `enablePointsWorker` and
`isPointsWorkerEnabled` no longer exist and MDV does not compile below it. It is also
the release that made a production build work at all — core reaches its vendored
parquet-wasm through the `@spatialdata/core/parquet-wasm` export now, so MDV's bundler
emits the wasm itself. Below 0.9.0 that import hid behind a `@vite-ignore`d relative
path no bundler could resolve, every production build 404d on the first parquet read
while dev worked, and MDV carried a plugin copying core's `vendor/` tree into its output
(MDV#539) to paper over it. That plugin is gone.

0.8.0 was the previous floor. It is the first release whose published worker entry is an
ES module and can therefore be started at all, which is what makes on-demand feature
loading work rather than fail silently. It also carries `describeFeatureRowState`
(imported here rather than mirrored) and the resident-vs-dataset feature counts the panel
prints.

0.7.0 first re-exported `PointsFeatureStateProvider` / `usePointsFeatureState` from the
`@spatialdata/vis` entry — below it they are not reachable at all, since the package
publishes only a `"."` export.

0.6.0 remains the floor for the table work underneath that. Do not ship an MDV that
touches SpatialData tables against anything older. Before
0.6.0, `'auto'` mode sniffed values instead of trusting the store's declared column
kind — one `NaN` in a float column made it categorical and gave every distinct float
its own hue — and category colours depended on which features happened to load.
AnnData written by newer tooling is more likely to hit both. Nor is it a
degrade-gracefully situation: the scheme MDV now sends (`categoricalPalette:
{ byValue }`) reaches 0.4.0 as an object where it expects a list, indexes it with a
`NaN`, and throws `Cannot read properties of undefined` three frames away inside the
layer.

`zarrextra` moves in step because `@spatialdata/core` depends on an exact version
(`0.8.0` as of 0.18.0); leaving MDV's own pin behind installs a second copy. MDV no longer
imports it directly: sd.js owns codec-worker setup and the chunk cache
(`ensureCodecWorkers`), and a direct `enableWorkerChunkDecode` call from MDV
would replace that page-global backend without the cache.

The pins in `package.json` are the enforcement; keep them at or above these.

## WebGPU

SpatialData.js 0.12 renders images, labels, shapes and points on WebGPU when the canvas
is given `deckProps.deviceProps = { type: "webgpu", adapters: [webgpuAdapter] }`.
**WebGPU is the default** for SpatialData charts wherever the browser has it. A chart can
choose its own backend (`render_backend`, "Rendering backend" under "Technical settings" in its debug dialog); charts
left at the default follow the "Default rendering backend" browser setting in the Settings
dialog (`src/lib/browserSettings.ts`, stored in localStorage; it replaced the old
`MDV_WEBGPU` flag, which it still reads), and `?webgpu` / `?webgpu=0` overrides that for
one page load — see `src/react/spatialdata/deck_backend.ts`. deck picks its device once,
so changing the backend remounts the canvas.

**Falling back to WebGL.** A chart moves to WebGL for the rest of its session, with the
reason in its debug dialog's "Chart status", when:

- the browser has no WebGPU, no adapter, or the adapter refuses the device deck will ask
  for (probed once per page, `probeWebGPU`);
- deck cannot create the device anyway (luma's device setup, or the canvas's WebGPU
  context), or the device is lost later, e.g. a GPU process crash or reset;
- it follows the default backend and a layer fails on WebGPU, or the canvas throws there.
  The layer stays on, since it most likely works on WebGL; a failure on WebGL is reported
  and the layer turned off as usual. A chart set to WebGPU explicitly stays on it, and the
  failing layer is turned off and reported instead.

Unattributed WebGPU validation errors are reported, not treated as a reason to fall back.
Changing a chart's backend setting gives WebGPU another try.

**Chart status.** A dot on a chart's "more" (☰) menu icon, and on its "debug / report
chart" item, flags problems: red for render errors nobody has dismissed, yellow while
layers stay off or image data is slow. The details are under "Chart status" in that
debug dialog (`BaseChart.setMenuPip` / `getDebugPanel`; `SpatialStatusPanel`).

**Diagnosing WebGPU errors.** A chart's "Chart status" has "Copy details": a plain-text
report of the renderer, GPU, browser and each failure. Validation errors arrive
asynchronously, so their own stack never shows the caller. For those, turn on "WebGPU call
tracing" in the Settings dialog's preferences and reload: `webgpu_trace.ts` then wraps
the WebGPU encoder API before any device exists, reports a pass still open when its
encoder is finished (with both stacks), logs the recent encoder calls before each
uncaptured error, and adds both to "Copy details". Turn it off when done; it slows
rendering a little.

**Tested** (macOS, Apple silicon): Chrome (Dawn/Metal) end to end; Safari and Firefox by
hand. Known issue: Firefox does not support the `float32-filterable` feature, which some
WebGPU code paths need; there a failing layer moves default-following charts to WebGL.

Host layers (MDV's scatter, grey-out, gate and selection overlays) go into the same Deck
unadapted, so they must work on WebGPU themselves:

- deck 9.4 has **no WGSL shader hooks**, so GLSL `inject`-based extensions cannot simply
  carry over. `MdvScatterplotLayer` stands in for them: extensions implementing
  `WGSLLayerExtension` (`src/webgl/wgslLayerExtension.ts`) edit deck's scatterplot WGSL at
  exact anchors, which `src/tests/webgl/wgslLayerExtensions.test.ts` pins against the
  installed deck. The square and gaussian point shapes work this way.
- **`DataFilterExtension` is GLSL-only upstream.** `MdvDataFilterExtension` keeps
  upstream's JS (attribute, uniforms) and supplies a WGSL `dataFilter` module plus a luma
  `ShaderPlugin` vertex input, for the subset MDV uses (`filterSize: 1`, no categories,
  soft range, fp64 or `countItems`). Retire both once deck has WGSL hooks and a WebGPU
  data filter; luma 9.4.2's `filterShaderPlugin` targets a `FILTER_POSITION` hook that
  deck's layers do not call yet, which is the likely shape of an upstream PR.
- **Contours**: `TriangleLayerContours` is GLSL-only, so on WebGPU contours are drawn by
  `@intraspatial/deck`'s `DensityLayer` (KDE splatting in data units, WGSL presentation
  shader). `src/webgl/intraspatialDensity.ts` converts the heatmap props exactly: σ is
  `5 · bandwidth` world units, and heatmap weight is `density · 12√π · σ²`, so MDV's fill
  threshold and contour spacing carry over. For local IntraSpatial development,
  `INTRASPATIAL_ROOT=… pnpm link:intraspatial` links a checkout (`pnpm unlink:intraspatial`
  to undo).
- **Synchronous picking throws on WebGPU** (`readPixelsToArrayWebGL: not implemented`).
  editable-layers picks synchronously on every pointer event, which aborted clicks before
  deck dispatched them to the scatter layer. On WebGPU, `MonkeyPatchEditableGeoJsonLayer`
  computes the selection layer's picks on the CPU (`src/editable-layers/cpuPicks.ts`), and
  the single selection shape is always selected, so translate, modify and draw do not race
  async picks. This is a short-term workaround: GPU picking should be fixed upstream
  (deck.gl, editable-layers) rather than worked around further in MDV.
- Use luma's portable parameters (`depthCompare`, `depthWriteEnabled`), not WebGL ones
  like `depthTest`, which WebGPU rejects.
- SpatialData.js drops Viv image extensions on WebGPU, so `VivContrastExtension`'s tone
  controls have no effect there. The layer dialog disables them while the chart draws with
  WebGPU: the chart publishes its effective backend as `activeBackend` (after any fallback
  to WebGL), and the image panel context passes `toneUnavailable` to `BrightnessContrast`.

## Avivatorish comparison

MDV currently carries a local `src/react/components/avivatorish` implementation and also depends on `@spatialdata/avivatorish`. Treat the local copy as the integration shim for now, not as a desired long-term fork.

The two implementations are close enough to share vocabulary: `VivProvider`, `createVivStores`, `channelsStore`, `viewerStore`, `imageSettingsStore`, `useImage`, `useLoader`, `useMetadata`, and channel selection/state helpers. Both use Zustand-style stores under React providers, and both model channel state as parallel arrays (`colors`, `contrastLimits`, `domains`, `selections`, `channelsVisible`, etc.).

The important differences for MDV:

- MDV's local version is already wired into MDV chart/view concerns: MobX chart config, chart-link view state, OME-TIFF upload/viewer paths, and the existing Viv scatter/image chart controls.
- MDV's local channel stats path stores sampled `raster` data in channel state. The old channel histogram UI uses that raster data to draw histograms and brush contrast ranges.
- `@spatialdata/avivatorish` ships `useLayerChannelState`, `mergeLayerChannelState`, and `getSingleSelectionStats({ includeRaster: true })`.
- SpatialData.js exposes `useImageLayerContext`, `ImageLayerContextProvider`, and Viv extension passthrough on the composed renderer path.
- SpatialData.js image rendering is OME-Zarr oriented. MDV still has OME-TIFF paths on the legacy Viv chart, outside SpatialData image layers.
- MDV's local avivatorish copy remains the UI shim for histogram/tone controls on legacy `VivMdvReact`. The SpatialData chart uses upstream persistence hooks plus a thin runtime bridge.

Histogram brush controls are sensitive to state ownership. Keep the brush value controlled by one state source only: the channel store value that will be rendered (`contrastLimits` for image channels, or the equivalent legend range elsewhere). Avoid adding a local/debounced mirror that also writes through MobX or another persistence layer, because d3 brush movement, React re-render, and persistence rehydration can otherwise chase each other and cause drag jumps. If a bridge persists brush changes into another model, skip self-echo rehydration when the incoming persisted value matches the value just written.

### Image channel controls — state ownership (SpatialData chart)

Channel histogram brush, contrast limits, and tone sliders must respond **immediately** without debouncing. If controls feel laggy or the brush fights itself, that indicates broken wiring — not a need for debounce.

**Persistence (MobX, drives the canvas):**

| Field | Storage | Writer |
|-------|---------|--------|
| `contrastLimits`, colors, visibility, selections | `entry.props.channels` | `useLayerChannelState` → `setChannels` → `patchLayer` |
| Tone (`brightness[]`, `contrast[]`) | `entry.props.vivLayerProps` | `patchToneAtIndex` → `patchVivLayerProps` → `patchLayer` |

`patchRenderStackEntry` patches `channels` and `vivLayerProps` **in place** (field-level MobX `set`) so contrast/tone edits do not replace whole prop objects or invalidate layer-input cache identity.

**Panel UI (zustand, dialog only):** `image_layer_runtime.ts` projects MobX/hook state one-way into per-panel `VivProvider` stores for histograms and Avivatorish controls. Zustand is not a second persistence path.

**Control flow:**

1. Spatial panel controls call the hook write API (`setChannels`, `patchToneAtIndex`) so MobX updates immediately and the viewer receives new `layerConfig.channels` / `vivLayerProps`.
2. Runtime projection syncs hook → zustand for panel display (including `contrastLimitsKey` / `vivToneKey` deps).
3. Do **not** debounce channel/tone writes as a workaround. Do **not** write zustand first and persist later for contrast limits — the hook/MobX path is the single source of truth for the canvas.
4. Tone sliders may update zustand in the same handler as `patchToneAtIndex` for immediate thumb feedback; persistence still goes through `vivLayerProps`.

**Render Stack Adapter:** Keep stable per-layer config object identity (`syncRenderStackLayerInputs` mutates configs in place so image loaders are not re-entered). When `renderStackSpatialRevision` changes, shallow-copy the layers **record** (`{ ...cache.layers }`) so upstream `useLayerData` invalidates — it memoizes Viv props on the record reference, not deep field changes.

**`renderStackGeneration`:** Narrow refresh token for entry-level stack edits (e.g. visibility). In-place `props` patches (`channels`, `vivLayerProps`, `opacity`) must **not** bump generation — MobX field observation and stable `vivImagePropsResolver` identity are enough. Bumping generation on every cosmetic edit recreates `vivPassthrough` and re-initializes the spatial renderer (lag).

Useful follow-up SpatialData.js changes (not blocking this PR):

- Array-of-structs `ChannelConfig` (deferred upstream ADR).
- Optional `onImageLayerRegistry` callback on `SpatialCanvasViewer` if MDV ever returns to the black-box viewer (MDV composes the renderer directly for now).

### Image layer panel pattern (MDV)

Dependencies: `@spatialdata/{core,layers,react,vis,avivatorish}` at **>= 0.10.0** (see the version floor above).

**Viewer (chart tree)**

1. `useRenderStackAdapter` → layer inputs (unchanged read-side cache).
2. `useSpatialCanvasRendererFromLayerInputs` + `SpatialViewer` — single load path; publish **Image Layer Registry** on `SpatialDataMdvReact` (`getImageLoadedDataByElementKey`, load state).
3. `vivImageExtensionResolver` / `vivImagePropsResolver` — `ColorPaletteExtension` + MDV `VivContrastExtension`; tone arrays from saved `entry.props.vivLayerProps`.
4. External tooltips only (`renderTooltip={false}`, MDV deck/feature tooltip portals). Do not wire upstream internal tooltip aggregation.

**Dialog (portal tree)**

[`ImageLayerPanel`](src/react/components/spatialLayers/ImageLayerPanel.tsx) per image stack entry:

1. `ImageLayerContextProvider` from chart registry + `elementKey` (provider colocated on panel, not dialog root).
2. `useImageLayerContext(elementKey)` — loader, defaults, `channelNames`, `selectionAxisSizes`. If `undefined`, show loading placeholder (no OME-metadata fallback).
3. `useLayerChannelState` — persistence to `entry.props.channels` via `patchLayer` / echo-safe hydrate.
4. Per-panel `VivProvider` — zustand projection for histogram/runtime only (`domains`, `raster`, loading flags).
5. **Spatial Image Panel Context** — exposes hook write API to `VivChannelList`; persisted edits (`colors`, `contrastLimits`, add/remove) go through the hook, not `channelsStore`.
6. [`image_layer_runtime.ts`](src/react/spatialdata/image_layer_runtime.ts) — `channelId`-keyed stats cache; rebuild index-aligned zustand arrays when hook state changes; tone sliders persist via `patchLayer({ vivLayerProps })`.

Delete `image_layer_channel_bridge.ts` and `use_image_layer_panel_defaults.ts` (replaced by upstream hook + registry).

**Legacy `VivMdvReact`** — unchanged; `ColorChannelComponents` branches on presence of Spatial Image Panel Context.

### Viv extension passthrough (landed upstream @0.2.3)

SpatialData.js `ChannelConfig` has an open TODO for channel-related extension props ([`packages/vis/src/SpatialCanvas/types.ts`](https://github.com/Taylor-CCB-Group/SpatialData.js/blob/main/packages/vis/src/SpatialCanvas/types.ts)). `VivSpatialViewer` must pass `extensions`, `brightness`, and `contrast` through `detailView.getLayers({ props })` without spreading `layer.props` afterward (drops non-enumerable extension props).

**Design split (same as host overlays):**

- **Serializable** on image stack entry: `channels` (core Viv fields via `useLayerChannelState`); `vivLayerProps` for tone (`brightness[]`, `contrast[]`) and other extension props.
- **Runtime** on composed renderer: `vivImageExtensionResolver` / `vivImagePropsResolver` — MDV supplies `LayerExtension` instances.

**Other upstream (done or deferred):** `useLayerChannelState`, `useImageLayerContext`, `includeRaster` stats — **0.2.3**. Array-of-structs `ChannelConfig` deferred.

MDV root `config.viv` is **not** an upstream concern.

## Upstream integration gaps

MDV workarounds today and what a **single larger SpatialData.js PR** should replace. Written after local integration works in-browser.

### Why MDV composes the renderer

`SpatialCanvasViewer` does not expose registry getters or composed-renderer hooks to host apps. MDV uses `useSpatialCanvasRendererFromLayerInputs` + `SpatialViewer` so it can:

- Publish `chart.imageLayerRegistry` (`getImageLoadedDataByElementKey`, `getLayerLoadState`)
- Wire `vivImagePropsResolver` / `vivImageExtensionResolver` for MDV `VivContrastExtension`
- Keep deck/scatter tooltips MDV-owned

### Workarounds

| Gap | MDV workaround | Delete when upstream ships |
|-----|----------------|---------------------------|
| ~~`useSpatialCanvasRendererFromLayerInputs` / `ImageLayerContextProvider` / `LayerLoadState` not in `@spatialdata/vis` root exports~~ | **Resolved (Track A):** all three are now re-exported from the `@spatialdata/vis` root entry, so the pnpm patch and the deep `spatial-canvas` subpath tsconfig alias have been removed; MDV imports them directly from `@spatialdata/vis`. | done |
| Panel outside viewer React tree | [`image_layer_registry.ts`](../src/react/spatialdata/image_layer_registry.ts) on chart + colocated provider on panel | Registry callback on composed renderer **or** documented standalone provider contract |
| Dual Zustand (`useLayerChannelState` + MDV `VivProvider`) | [`image_layer_runtime.ts`](../src/react/spatialdata/image_layer_runtime.ts) one-way projection + stats cache | `ImageChannelPanelProvider` (extension-flexible) |
| Histogram raster | MDV calls `getSingleSelectionStats({ includeRaster: true })` in runtime hook | Optional `useChannelSelectionStats` in `@spatialdata/avivatorish` |

### Proposed upstream larger PR (copy-paste starting point)

**Problem:** Host apps render layer panels outside the viewer tree but need loader, channel state, histogram stats, and extension props on the same contract as the canvas.

**Deliverables:**

1. Export `useSpatialCanvasRendererFromLayerInputs`, `ImageLayerContextProvider`, `LayerLoadState` / registry types from `@spatialdata/vis` root.
2. Document registry accessor on composed renderer (or fix misleading “must be within SpatialCanvasViewer” error when provider is used standalone).
3. Add `ImageChannelPanelProvider` in `@spatialdata/avivatorish` — wraps `useLayerChannelState`, auto `includeRaster` stats, projects to Avivator zustand for UI; host persists via `onChannelsChange` + open `extensionProps` callbacks (`Record<string, unknown[]>` for `vivImagePropsResolver` keys).

**MDV migration after upstream:**

- Bump `@spatialdata/*`, remove pnpm patch and tsconfig deep imports.
- Delete `image_layer_runtime.ts`; shrink spatial branches in `ColorChannelComponents`.
- Keep MobX `renderStack` + `vivLayerProps` on entries; keep MDV `VivContrastExtension` via resolver.

### Browser verification checklist

Manual acceptance (spatial chart with multi-channel zarr image):

- [ ] Open layer dialog — no spurious default image on persisted stack
- [ ] Add channel — unused image channel name, not `Channel N`
- [ ] Remove channel — row gone; count does not snap back on reopen
- [ ] Change channel A selection — channel B unchanged
- [ ] Histogram shows data; brush updates contrast on canvas
- [ ] Brightness/contrast sliders affect canvas immediately
- [ ] Close dialog, reopen — channels, selections, tone, opacity persist
- [ ] Opacity/visibility responsive (no lag vs duplicated charts)

## Initial PR scope

| Commit stage | Scope | Status |
|--------------|-------|--------|
| 1 | `@spatialdata/*@0.2.3` deps + CONTEXT + this doc | |
| 2 | `SpatialDataMdvRegionReact` — composed renderer + host overlays + Image Layer Registry | |
| 3 | Layer dialog — `renderStack` list + dnd-kit reorder | |
| 4 | Visibility + opacity per stack entry | |
| 5+ | Image layer panel — registry, `useLayerChannelState`, runtime bridge, `vivLayerProps` tone | Done |

Implemented under `src/react/spatialdata/` and `src/react/components/SpatialData*`.

## Deferred (follow-up PR)

- Render stacks saved before `FILL_COLOR_MODE` became `"auto"` still carry `mode: "categorical"` on every colour column, including numeric ones. It is inert while MDV strips `fillColorByColumn` from viewer inputs, so nothing is mis-drawn today — but whoever lifts that strip, or writes an importer for a saved stack, needs to normalise the stale value first (an explicit mode is honoured verbatim by the viewer).
- `@spatialdata/avivatorish` zarr loader delegation (MDV keeps OME-TIFF local)
- Playwright fixture test

## Divergence from prototype branch

`codex/spatialdata.js_first_pass` used deprecated `layers`/`layerOrder` and `SpatialLayerStackConfig`. This worktree uses library `RenderStack` only.
