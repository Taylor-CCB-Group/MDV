# Legacy chart survey

Survey of chart types registered in `BaseChart.types`, where each stands on migration to
React/TypeScript, and how much saved views use it. Snapshot as of `985cbb6d3` (2026-11-30).
Work is tracked in #729.

Usage counts come from the `views.json` of 79 local development projects. They are a sample
of dev/test data, not field data, and over-represent spatial work; treat them as a rough
ranking only.

## Already superseded, with a conversion

These are `legacy: true` (hidden from Add Chart) and have an entry in
`src/charts/legacyCharts.ts`. Conversion is opt-in (the "Convert legacy charts" setting in
Preferences, or the chart's context menu) unless marked *always*.

| Type | Replacement | Charts / projects | Notes |
|---|---|---|---|
| `table_chart` | `table_chart_react` | 152 / 43 | Most-used legacy type. React has add column, find/replace and cell edit; the classic edit mode's fill-up/down overlay (`Overlays.onFillUpDown`) has no React equivalent found. |
| `VivMdvRegionReact` | `SpatialDataMdvRegionReact` | 200 / 31 | Only where the region is SpatialData; legacy only for SpatialData stores. |
| `wgl_scatter_plot` | `DeckContourScatter` | 95 / 16 | Lossy: pixel radius → relative radius; dimension-wide vs chart-local background filter. |
| `multi_line_chart` | `multi_line_chart_react` | 79 / 3 | #728 (#692) makes it *always* convert, registers the type as the React chart, and removes the classic chart. |
| `wgl_scatter_plot_dev` | `DeckContourScatter` | 22 / 11 | Same class, older name. |
| `wgl_3d_scatter_plot`(`_dev`) | `DeckScatter3D` | 11 / 5 | *always* converts on load. |
| `viv_scatter_plot` | SpatialData or Viv React | 0 | |
| `density_scatter_plot` | `DeckContourScatter` | 1 / 1 | Not when it has `viv`. |

## React replacement exists, no conversion yet

| Type | Replacement | Charts / projects | Missing before conversion |
|---|---|---|---|
| `dot_plot` | `compound_dot_plot` | 25 / 12 | Row/column clustering, background filter, threshold UI (see `docs/design/compound-dot-plot.md`). |

## Classic only, in use

| Type | Base | Charts / projects | Notes |
|---|---|---|---|
| `row_chart` | `CategoryChart` → `SVGChart` | 41 / 13 | Core filter chart. Shares `CategoryChart` with `ring_chart`, `wordcloud`; `stacked_row_chart` is close. |
| `ring_chart`, `wordcloud`, `stacked_row_chart` | `CategoryChart` / `SVGChart` | 3–3 each | Would come with `row_chart`. |
| `violin_plot`, `box_plot` | `WGLChart` | 44 / 2, 4 / 3 | `BoxPlot extends ViolinPlot`. |
| `custom_box_plot` | `SVGChart` | 4 / 1 | |
| `single_heat_map`, `heat_map` | `SVGChart` | 44 / 1, 29 / 4 | |
| `bar_chart` (histogram) | `SVGChart` | 2 / 1 | Low in this sample but a default filter chart. React `HistogramWidget` + `useBrushX` already exist (selection dialog). |
| `flexible_network_chart`, `cell_network_chart`, `cell_radial_chart` | `SVGChart` | 1–2 | |
| `row_summary_box`, `igv_browser`, `ucsc_browser` | mixed | 1 | IGV/UCSC are already `BaseReactChart`. |

Registered but unused in the sample: `sankey_chart`, `deeptools_heatmap`, `genome_browser`,
`image_table_chart`, `ImageScatterChart`, `image_scatter_plot`, `density_box_plot`,
`single_series_chart`, `sv_circos_plot`, `category_heatmap`, `viv_volume_*`.

## Dead or broken registrations

- Never imported, so never registered: `MultiPieChart.js`, `DensityPlot.js`,
  `MultiBoxPlot.js`, `SingleHeatMapGroup.js`, `src/webgl/VivVolume.js`.
  (`src/legacy/hyperion.js` names some of these types but imports none.)
- `TreeDiagram.js` registers under `"row_summary_box"`, a copy-paste of
  `RowSummaryBox.js`'s key. `RowSummaryBox` is imported later and wins, so the tree diagram
  is unreachable.
- One sample project saves `wgl_scatter_plot_regl`, which no code registers.

## Config schemas

`src/charts/schemas/ChartConfigSchema.ts` registers schemas under keys that have drifted from
the chart types: `heatmap`, `table`, `scatter_plot`, `density_scatter`, `pie_chart`, `sankey`,
`histogram`, `text_box`, `abundance_box_plot` match no registered type. Among the most-used
types, `table_chart`, `wgl_scatter_plot`, `heat_map`, `single_heat_map`, `ring_chart`,
`VivMdvRegionReact` and `SpatialDataMdvRegionReact` have no schema. #615 (conversion as a zod
transform) needs both ends of each conversion to have a schema keyed by its real type.
