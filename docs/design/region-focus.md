# Region focus: the view's current regions — proposal

Status: agreed and implemented (2026-12-03).

## Why

A QC pass over a project with many regions wants one view where a researcher steps through the
regions. On each step, the image, the cell annotations, the marker dot plots and the sample's
metadata should all show the same region. Sometimes it is two regions side by side (tumour and
margin), or a set (every region from one patient). Charts with a cell per region
(`grid: { by: "region" }`) already give the overview across every region; this is its focused
partner.

Today every chart holds its own region. A SpatialData chart has `config.region` and
`config.background_filter = { column: region_field, category }`, set together by its settings
dropdown (which notes that keeping them in step "shouldn't be its job"). A dot plot or scatter plot
narrows to a region through its own `background_filter`. Stepping through regions means editing
each chart. A region picker inside each SpatialData chart would not fix that.

## Proposal

**Region focus** is the view's current regions, as an ordered list, for a datasource that has
regions. Charts opt in to following it. Changing it moves every follower, highlights the regions'
rows in a linked samples table, and is saved with the view.

### The value

- **An ordered list of region keys**, usually one: `["region_12"]`. Positions in the list are
  **slots**: with two regions, slot 0 is one side of a comparison and slot 1 the other.
- **Region keys, not category labels.** A key is the region's key in `regions.all_regions`, which
  identifies the region whether it is a category of a merged table (today) or a table of its own
  (the zarr plan, below). On today's projects the key and the region column's label are the same
  string, so nothing changes yet.

### Where it lives

- **Saved on the view, per datasource**, beside the saved highlight:
  `view.dataSources.cells.region_focus = ["region_12"]`. Not a chart setting. A view with two
  region datasources has two independent focuses. An older MDV ignores the key.
- **At runtime, in a small project-level store** keyed by datasource name (`regionFocus.ts`), like
  the page's shared SpatialData reader: not on the `DataStore` and not in `ChartManager`. It is
  restored from the view when a view loads and written back by `getState`, as highlights are.
  Because it sits above the runtime, it survives a runtime swap per sample (see below) and can
  move into the workspace's view state when that is persisted.

### Who follows, and how

A chart opts in with `follow_region_focus`. Absent means it doesn't follow, so every existing view
behaves as today.

| `follow_region_focus` | Meaning |
|---|---|
| a slot number (`0`, `1`, …) | the chart shows that one region. Default for a new single-view SpatialData chart: slot `0` |
| `"all"` | the chart shows every focused region together. Default for a new dot plot, scatter plot or stacked row chart on the datasource, and for a grid-by-region chart that is set to follow, which then shows a cell per focused region instead of every region |

If a slot is empty (the focus has fewer regions), the chart stays where it was. Chart settings get a
"Follow the view's region" control: off, all, or a slot.

What a follower does with its regions:

| Chart | Following |
|---|---|
| SpatialData (single view) and the Viv chart | `chart.setRegion(key)` writes `config.region` (and the title if it was the region's name). The region key means the same thing with merged or per-region tables, so writing it through is safe and keeps the dozen readers of `config.region` (layer dialog, gates, selection overlay, computed layers, grid split) unchanged. The settings dropdown calls the same method, so this logic is in one place; while following, the dropdown sets the view's focus slot rather than the chart alone |
| Charts on the cell table: dot plot, WebGL scatter and density, stacked rows, React scatter charts | **Nothing is written to the chart's config.** Its saved config says only `follow_region_focus`. At runtime one interim function, `followedRegionFilter`, narrows the chart to the focused regions' rows with the dimension's background filter (or the React chart-scope filter in `hooks.ts`). That function is the only code that knows today's tables are merged; under the zarr plan it is replaced by a switch of table, and saved views don't change. While following, the chart's own `background_filter` is not applied |

### What sets it

1. **A region control**: `‹ region ▾ ›` with previous and next, one per slot, plus `+` to add a
   slot for a comparison and `×` to remove one. Previous and next move only that slot. In the pane
   workspace it sits in the cell datasource's menu bar. In the Workspace preview it sits in a view
   bar above the canvas, where the prototype puts the filter bar; the view bar stays in full screen,
   where stepping through regions is most useful. It is shown when the view has a follower.
2. **A grid-by-region chart**: clicking a cell's label focuses that region alone; shift-click adds it
   to, or removes it from, the focus. The canvas is left to the selection tools. Focused cells are
   marked with their slot.
3. **A linked samples table**: highlighting rows sets the focus to their regions, in row order
   (a highlight doesn't keep the order rows were picked in; the same regions keep their slots),
   and changing the focus highlights those rows. A datasource is the cells' samples table when the
   two are linked in either direction and it has a categorical column named like the cells'
   `region_field`. Highlights set by the focus are tagged so that they don't loop back.

## How it fits the workspace redesign

- **View state, not layout or chart state.** In the pane workspace it is saved in `views.json` with
  the highlight. It works the same with the Workspace preview on or off. It adds nothing to `WorkspaceSession`;
  the legacy adapter only lists the datasources that have regions (`regionFocusSources`) so the
  view bar can show the control, so the preview-off behaviour (gate 1) is unchanged.
  When the workspace persists view state (`views_v2`), the focus moves there beside highlights.
- **Persistence checkpoint.** The focus refers to regions by key. It joins the open question of how
  saved views refer to tables and categories, and is one of the things a card's data binding
  resolves through (below).

## How it fits the dataflow graph

Region focus is a value shared between charts, which is what [dataflow-graph.md](dataflow-graph.md)
gives a place: it lists region selection as one of its nodes, and "a second chart group in one view"
as a first step. The aim is for shared settings like this to be part of that wider dataflow rather
than one more mechanism beside it. This change is shaped so that it can move there:

- the focus is a value of its own (a list of region keys per datasource, above the runtime), not
  copied into each chart; it would become a view-level node of kind `categories(region_field)`;
- `follow_region_focus` is a binding by reference, not a copy: a slot or `"all"` of the default
  focus. It would become a `ValueRef` to that node, or to one slot of it;
- the setters (the control, the grid's labels, a samples table's highlight) and the followers only
  read and write the store, so the store can be replaced by a node without changing them.

What the graph would add: more than one focus per datasource in a view (two chart groups, each with
its own regions), and other shared settings (a gene set, a colour scale) through the same binding.

## How it fits table switching from zarr

The data-layer plan (ADR 0023 §4; PLAN.md, "Data and samples" and "Data bindings"; spatial-tables
04 (C)) moves away from one merged cell table:

- a datasource is one table, loaded from the zarr store through the `DataLoader`; `convert-spatial`'s
  by-region merging "carries on for now and is not built on further";
- a card reaches its data through a binding, which may later name a table instance (a sample);
  one view can hold `cells` from several samples, each chart resolving `cells` through its data
  context;
- switching sample is a whole-runtime swap at first, replacing one table later.

Region focus is the view-level value those bindings resolve through. A slot follower binds to one
region's table; an `"all"` follower binds to the focused regions' tables joined, which is a smaller
join than every region. Switching the focus then switches tables instead of filtering. The three
choices above keep that path open:

- non-spatial followers save no region filter, so saved views don't encode the merged table;
- the focus lives above the runtime, so a runtime swap doesn't lose it;
- it stores region keys, which name a table instance in both models.

Two things follow later, not in this change:

- **A switch will cost a table load.** Today a switch is a cheap filter, but every region's rows are
  loaded up front. With per-region tables each step loads that region's table, so followers will
  need the per-table loading states PLAN.md already plans (computing, stale, unavailable).
- **Charts that don't follow still need the union of all regions** (a project-wide UMAP), which
  depends on the "join tables on demand" work.

## Where it is in the code

- `src/links/regionFocus.ts`: the store, the pure rules (slots, stepping, saved values) and
  saving with the view.
- `src/links/regionFocusFollow.ts`: which charts can follow, defaults for new charts, the
  follow setting, and `followedRegionFilter`, the interim merged-table function.
- `src/links/regionFocusSamples.ts`: the samples table link.
- `src/react/components/RegionFocusControl.tsx`: the control, in `DataSourceMenuBar` and the
  workspace `StatusBar` (through `WorkspaceRuntime.regionFocusSources`).
- `ChartManager`: restores the focus before charts are added, links the samples table after the
  view's highlights, follows each chart it adds and writes the focus in `getState`.
- The synthetic spatial generator's `--region-qc` makes a project to try it on.

## Found while building it

- **Stacked rows ignored a background filter.** `catWorker`'s stacked counts now skip rows outside
  the dimension's background filter, as `catColWorker` already did.
- **Overlapping stacked-row requests got the same reply.** `CategoryDimension.getSankeyData` added
  a listener per request on a shared worker, so two in flight both took the first reply; stepping
  quickly showed another region's counts. Requests are now queued.
- **Element names per region.** A SpatialData chart's layers name elements. Where every region's
  elements have the same names in their own stores, a region switch works. Where one store holds
  every region with different element names (the synthetic generator's coordinate systems), the
  layers keep the first region's elements and report that they have no transformation to the new
  coordinate system. The settings dropdown and the grid behave the same; this is not new.
- **A valueset link filters on highlight.** A samples table linked to the cells by `valueset`
  filters the cells to every highlighted sample. Since the focus highlights its regions' rows,
  such a link narrows every chart on the cells, followers or not. Open: whether highlights made by
  the focus should skip that filter.

## Possible next steps

- **A chart or dialog for choosing regions.** A variant of the SpatialData chart whose interaction is
  picking regions rather than selecting cells: thumbnails or outlines of every region, laid out or
  sorted by a samples-table column, where a click focuses a region and shift-click adds one. A dialog
  with the same content would serve views without room for it. The grid-by-region chart's label
  click is the small version of this.

## Not in this change

- An empty focus meaning "all regions": the grid-by-region chart is the overview.
- Keyboard shortcuts for previous and next.
- Following on datasources other than the one with regions (beyond highlighting sample rows).
- A single-view SpatialData chart drawing several focused regions (it follows one slot; a
  grid-by-region chart shows several).
