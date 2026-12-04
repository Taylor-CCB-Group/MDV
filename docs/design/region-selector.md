# Region selector

Status: implemented (2026-12-04).

A SpatialData chart whose picked regions filter its datasource, as a selection dialog on the
region column does, but made for stepping through regions. Other charts follow through the filter;
none of them change.

## Use

- **Grid** ("Region selector" in Add chart): a small cell per region. Click picks one, Ctrl/Cmd
  toggles, Shift picks a range; the arrow keys move the pick (Shift extends it). Picked cells are
  outlined.
- **Single view** (the "Region selector" setting): `‹ region ›` or the arrow keys step through the
  regions, showing each and filtering to it. The view refits to each region once its layers draw
  (as it does for any change of region).
- A grid by region that hides empty cells shows just the picked regions.

## How

- Saved as `region_selector` and `selected_regions` (region keys) in the chart's config.
- `filterToSelectedRegions` (`region_selection.ts`) applies `filterCategories` on the region column
  through the chart's own dimension. A loading view waits for it; Reset all and the chart's reset
  button clear it.
- Picking rules are the image table's. Keys are taken while the pointer or focus is on the chart
  (`useRegionSelectorKeys`), before the canvas, so the arrows don't pan.

## Limits

- Two selectors on one datasource AND together, as two selection dialogs do.
- A single-view SpatialData chart that isn't a selector keeps its own region.
- Not new: where regions name their elements differently, a switched region's layers draw nothing.

## Later

In [dataflow-graph.md](dataflow-graph.md) the picked regions become a `categories(region_field)`
node charts bind to, allowing several chart groups per view. Under the zarr table plan, picking may
switch tables instead of filtering; region keys hold in both.
