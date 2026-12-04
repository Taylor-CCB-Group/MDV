# Region selector

Status: implemented (2026-12-04). Replaces the region focus proposal (a view-level focus that
charts opted in to follow), which needed new plumbing in `ChartManager` and in legacy charts.

## Why

A QC pass over a project with many regions wants to step through them: on each step the image and
every chart of the cells should show the same region. Projects have done this with a view per
region, or one view with a selection dialog on the region column, which filters every chart.
Switching with a selection dialog is awkward (unselect one value, select another), and the
dialog is not tailored to regions.

## What

A **region selector** is a SpatialData chart whose picked regions filter its datasource to their
rows, as a selection dialog on the region column does. Everything else follows through the filter
it already obeys; no other chart changes.

- **Grid by region** (added as "Region selector"): every region is a cell, whether picked or not.
  Picking follows the image table: a click picks a region alone, Ctrl/Cmd adds or removes one,
  Shift picks a range from the last region clicked. The arrow keys move the pick a cell, or a
  row, at a time (Shift extends it), instead of panning. Picked cells are outlined. A new selector
  has small square cells (`grid_layout`: 120 px, square, 4 px apart), to pick from rather than to
  look at closely.
- **Single view** (the "Region selector" setting on a SpatialData chart): `‹ region ›` over the
  chart steps through the regions, or picks one from the menu; so do the arrow keys. Each step shows the region and
  filters to it, so one chart replaces the pair of a SpatialData chart and a selection dialog.
- Other charts narrow through the filter: a grid by region that hides empty cells (the default)
  shows just the picked regions, larger than the selector's cells; dot plots, scatter plots and
  row charts show the picked regions' cells.

## How

- `config.region_selector` turns it on; `config.selected_regions` holds the picked regions by key
  and is saved with the chart, as a selection dialog saves its `filters`.
- `filterToSelectedRegions` (`src/react/spatialdata/region_selection.ts`) gives the chart a category
  dimension of its own and applies `filterCategories` on the region column while regions are
  picked. A view that is loading waits for it (`storedFilters`). "Reset all filters" and the chart's
  reset button clear the picked regions.
- The selector's own filter applies to it too: its unpicked cells keep their images but lose their
  points. It doesn't hide unpicked cells, which would leave nothing to pick.
- Grid picking is a click in a cell (`DeckCellGrid`'s `onCellClick`), not a drag, so panning and
  zooming a cell with the pointer still work. The rules are the image table's (`selectTile`,
  `selectByKeyboard`).
- Keys reach a selector while the pointer is over it or focus is in it
  (`useRegionSelectorKeys`). It listens before the canvas does and stops the arrow keys it uses,
  so they don't pan; keys typed into a field or a menu are left alone.

## Limits

- **Two selectors on one datasource AND together**, as two selection dialogs do: picking different
  regions in each leaves nothing.
- **A single-view SpatialData chart that isn't a selector keeps its own region**; it doesn't follow
  the filter. A grid by region that hides empty cells does.
- **Element names per region** (not new): where one store holds every region under different
  element names, a region's layers find nothing to draw after a switch. The settings dropdown and
  the grid behave the same.

## Later

Picking regions is a selection like any other filter. In [dataflow-graph.md](dataflow-graph.md) it
becomes a `categories(region_field)` source that charts are bound to, which also allows more than
one group of charts per view (a selector each, without the AND). Under the zarr table plan
(ADR 0023 §4), picking a region may switch tables rather than filter a merged one; the saved
`selected_regions` name regions by key, which holds in both models.
