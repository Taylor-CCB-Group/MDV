# Multi-line chart in React, with `values` and a grid — plan

Status: plan (2026-11-20); 1, 2 and 3 implemented, with the optional merge of sibling charts. Spread over several PRs; each one stands on its own. Tracked in #694.

## Why

A marker QC view we have in use has 13 `multi_line_chart`s, one per marker, each with
`param: ["zscore_clipped_<marker>", "sample_id"]` and identical settings
(`scaletrim: "0.05"`, `band_width: 0.1`, `intervals: 100`). That is one chart with 13 values
drawn as small multiples, which is what `grid: { by }` (#683) was made for. The same view also has
a `heat_map` over the same 13 columns, which is the pairing the cross-PCF prototype (#645)
suggests for composite charts.

The classic chart (`MultiLineChart.js`, removed in #692) was a D3 `SVGChart` that took one
value column and one category column through `config.param`.

## Target config

Semantic props, not `param` (as `cross_pcf` in #645 does):

```ts
type MultiLineConfig = BaseConfig & {
    type: "multi_line_chart";
    /** Category column: one line per value of it. */
    categories: FieldName;
    /** Numeric fields: one density curve per category, per field. A live query or column group works too. */
    values: FieldSpecs;
    /** `values`: a cell per field (default when there is more than one). `categories`: a cell per category, a line per field. */
    grid?: { by: "values" | "categories" } | null;
    /** One x scale for every cell, for comparable units; otherwise one per cell. */
    share_x: boolean;
    /** Brushed range per value field; each filters the other charts and cells. */
    brush: Record<FieldName, [number, number]>;
    stacked: boolean;
    fill: boolean;
    /** Trim the x axis to this quantile; null for the column's full range. */
    scaletrim: "0.001" | "0.01" | "0.05" | null;
    band_width: number;
    intervals: number;
    color_legend: { display: boolean; pos?: [number, number] };
};
```

Notes:

- `ChartGridConfigSchema.by` is a single enum (`"densityFields"`) shared by every chart. It
  should become per chart type: each chart says which of its props can make cells.
- The schema says `scaletrim` is a boolean; configs store a quantile string. Fix it with the schema.
- With several values and `grid: null`, overlaying values × categories is unreadable. Proposal:
  treat it as `{ by: "values" }`, so `grid` only chooses the layout.
- y is already normalised per line (each curve is scaled to its own peak), so cells can share a
  y axis for free. x is not: with `scaletrim` the domain is the trimmed range of each column.
  Default to an x scale per cell, with a shared option for comparable units (z-scores, as here).

## PRs

### 1. React chart, one value (parity) — #690

Same three layers as the compound dot plot ([compound-dot-plot.md](compound-dot-plot.md)):

1. **Compute** (`multiLineStats.ts` + worker): kernel density per category for one value column,
   pure TS, testable against the legacy `boxPlotWorker` output. Each request gets its own reply.
   `CatRangeDimension.getKernalDensity` reassigns `worker.onmessage` per call, so concurrent
   requests (one per cell) would drop all but the last. It also overwrites `config.scaletrim`
   with the quantile value it looks up.
2. **`MultiLinePanel`**: plain React SVG, draws curves from data, scales and size. No loading or
   settings, so a composite chart can embed it (see 6).
3. **Chart**: `BaseReactChart` with `categories` / `values`, settings at parity (categories,
   stack, fill, trim, band width, intervals, legend), tooltip, export.

Registered as `multi_line_chart_react`, named "Multi Line Chart". The legacy `multi_line_chart` is
now "Multi Line Chart (Classic)", marked legacy, and converts to it (`legacyCharts.ts`), moving
`param` to `categories` and `values`.

### 2. Several values, and `grid: { by: "values" | "categories" }` — #691

- Cells through `ChartArrayLayout` / `useChartArrayGrid`, which the density grid already uses
  and which already reports `visibleCellIndices`.
- One category legend for the chart, not one per cell.
- Acceptance: the marker QC view's 13 charts as one chart, matching the old ones by eye.

What landed:

- `values` takes several number columns, picked with a multi-column control. One value draws a
  single plot as before; several draw a cell each. `grid` is `{ by: "values" } | null` and only
  chooses the layout, as proposed above.
- A cell is mounted only while it is in view (`visibleCellIndices`), so only those cells compute
  densities. Every value's data is still loaded up front (that is 4).
- Image export draws every cell, 16 at a time, and exports the whole grid, not the scrolled
  part. With lazy values (4) that loads every value, which a large grid shouldn't do unasked.
- x: a domain per cell by default; `share_x` gives every cell the union of their domains, and the
  same kernel width in data units. The band width slider reads the first cell's domain.
- `ChartGridConfigSchema.by` is now built per chart type (`chartGridConfigSchema([...props])`);
  the multi-line chart's only prop is `"values"`.
- Making grids generic across charts and props is sketched, with its risks, in
  [chart-grid.md](chart-grid.md).
- Not yet: `grid: { by: "categories" }` (a cell per category, a line per value). Lines of
  different values only share an axis when x is shared, so it needs `share_x` or a normalised x.

**Brushing: a range dimension per value.** `brush` is a map of field to range, and each brushed
value has its own `range_dimension`, so brushing one cell filters the other charts *and the other
cells*, as 13 separate charts did. Each cell uses `useOwnedFilteredIndices` with its own
dimension, so its curves stay whole while it is brushed. One combined filter (all ranges ANDed in
one dimension) would be fewer dimensions, but a chart can only leave out its own filter as a
whole, so brushing one cell would no longer show its effect on the others, which is what a marker
QC view is for. Dimensions are made on a value's first brush, not per value (a `RangeDimension`
starts a worker), and destroyed when the value is removed. The brushes are applied from the
chart, not the cells, so a saved brush on a cell out of view still filters on load. The reset
button and "remove all filters" clear every brush. A saved single range (from 1) is read as the
first value's.

### 3. Take over `multi_line_chart` — #692

What landed:

- The conversion always runs when a view loads (`always: true`, as for the classic 3D scatter), so
  saved `multi_line_chart`s open as `multi_line_chart_react`. Saving the view keeps the change.
- `multi_line_chart` is also registered as the React chart, hidden from Add Chart, for charts made
  with that type without loading a view (mdvtools' `MultiLinePlot`, for instance).
  `adaptMultiLineConfig` sets the type to `multi_line_chart_react`, so such a chart saves as that.
- `MultiLineChart.js` is removed. The `multi_line_chart` zod schema stays, describing the legacy
  config the conversion reads.

**Merging sibling charts into one grid chart** (optional, never automatic):

- `findMultiLineMerges` (`multiLineMerge.ts`) is pure: given one datasource's chart configs as a
  view saves them, it groups the multi-line charts (legacy ones converted first) that share
  `categories`, `scaletrim`, `band_width`, `intervals`, `stacked`, `fill` and `share_x`. Each
  group of two or more becomes one chart with `grid: { by: "values" }`, the union of their
  `values` in visual order (rows top to bottom, each left to right; a chart a few pixels out of
  line still reads as the same row), every chart's `brush`, and the rectangle covering them all,
  which starts at the first chart's position when they are laid out as a grid. Gridstack charts
  are ordered and sized in grid units. The merged chart keeps the first chart's id and other
  settings; its x axis label is cleared (each cell names its value), and it keeps a title the
  charts share or is named for the categories. Charts that differ, lone charts and charts with no
  categories are left as they are.
- The datasource menu bar shows a merge icon only while the datasource has such a group; its
  menu has an entry per group ("Merge 13 charts by sample into one grid chart"), so the user
  picks which. The bar is where a datasource's chart actions already are (add chart, layout,
  patch grid, which also appears only when it applies), and merging is per datasource. Charts
  converted on load are not merged: the user sees the conversion first, and saving the view keeps
  either.
- `ViewManager.mergeMultiLineCharts` replaces the group's charts with the merged one, keeping the
  links of the first chart; links of the others go, as when a chart is removed. If the merged
  chart can't be made, the charts are put back. Saving the view keeps the change.
- Not yet: the workspace preview has no entry point for it (the `ViewManager` methods are
  there to call).

### 4. Lazy `values` — #693

The chart loads a value's data when its cell is about to be seen, not all of them before it
draws. Field names, colours and min/max/quantiles come from column metadata without loading
data, so labels, layout and x scales are ready at once. Cells without data show a placeholder.

- A hook over `useFieldSpecs`: given the specs and the indices wanted now (visible plus some
  overscan), returns `(LoadedDataColumn | undefined)[]` in spec order, and loads the rest as they
  come into view. Loaded columns stay loaded.
- `chartManager.loadColumnSet` takes one callback for a whole set. Scrolling a 1000-gene grid
  needs requests that can be dropped when cells scroll away, and the most recent ones first.
- Then the same hook for the density grid (`useDensityGridCellLayers` already filters by
  `visibleCellIndices`) and for selection dialog entries.
- Anything that needs every value at once (a shared auto scale computed from data, clustering)
  has to come from metadata or wait for all of them; flag it per feature. Image export is one: it
  draws every cell today, so with lazy values it needs a limit or a warning for a large grid.

### 5. Column groups as a `values` source (#413)

`DataStore.columnGroups` exists (and `ChooseColumnDialog` reads it) but nothing else uses it, and
conversion rarely writes any (the marker QC project above has none).

- A `FieldSpec` variant naming a group, resolved live like `RowsAsColsQuery`, so `values` can be
  "the markers" and pick up columns added to the group.
- Pick a group in the column selector.
- Conversion writes groups: for SpatialData, a table's var axis (e.g. proteins) becomes a group.

### 6. Composite charts (no PR yet)

The constraint on 1–2: panels (`MultiLinePanel`, a future heatmap panel) take data and scales as
props and know nothing about charts, so a chart like `cross_pcf` can hold several. How values
flow between sub-charts belongs to the dataflow-graph sketch in #645
(`docs/design/dataflow-graph.md` on that branch).

## Semantic config: a checklist for chart refactors

Worth recording as an ADR, as this is the SOP and not written down anywhere yet:

- Props named for their role (`categories`, `values`, `split_by`), typed in the chart's zod schema
- `adaptConfig` maps legacy `param` to them, so old views keep opening
- Loading through `useFieldSpecs` (or the lazy hook), not `@loadColumnData` on `param`
- Settings use FieldSpec controls bound to the props, not `getParamsGuiSpec`
- Add-chart dialog builds the props
- Links that write a chart's `param` (`chart_columnval_link` with `set_param`) call the chart's
  `setParamAt(index, column)` when it has one, so implement it to set the matching prop
