# DataStore / ChartManager review

Review ahead of a TypeScript pass on `src/datastore/DataStore.js` (2204 lines) and
`src/charts/ChartManager.js` (2316 lines). Snapshot as of `985cbb6d3` (2026-11-30). Line
numbers refer to that commit.
Work is tracked in #730.

## Main finding: column loading is in the wrong layer

Column *storage* is in DataStore. Column *loading* is in ChartManager: `loadColumnSet` (1326),
`_loadColumnData` (1379), `_getColumnsAsync` / `_getColumnsThen` (1846 / 1888) and a
`columnsLoading` map. Data-layer code reaches back up to it through the global:

- `datastore/decorateColumnMethod.ts:112` → `cm._getColumnsThen`
- `links/link_utils.ts:355,470,615`
- `dataloaders/DataLoaderUtil.ts:190-197`

Whether a column "has data" is split three ways: `dataStore.columnsWithData`, `col.data != null`
and ChartManager's `columnsLoading`. Leases, refcounts, unloading and observable column objects
all need one owner for this, so a `ColumnLoader` is the seam the rest depends on.

Known races in it:

- `_init` resets `columnsLoading` (700) while loads may still be running. Charts can then be
  built without their data (`MissingColumnDataError`).
- `_haveColumnsLoaded` polls every 500 ms (1986).
- Callers such as `TableChart.js:58` call `loadColumnSet` directly, and it doesn't skip columns
  that are already loading.

## DataStore

| Group | Lines | ~Size | Seam |
|---|---|---|---|
| Construction, config copied onto `this`, link parsing | 53–218 | 170 | Link parsing (183–217) |
| Listeners / events | 245–370 | 80 | Typed event map |
| Filter state + filtered-index worker | 225, 274–309, 834–988 | 260 | `FilterState`; the worker part (842–959) is self-contained |
| Column registry, metadata, dirty tracking | 418–790, 1748–1765, 1874–2052 | 450 | Metadata/dirty tracker |
| Per-datatype encode/decode | 517–552, 1309–1526 | 330 | `columnCodec.ts` |
| Colours | 1528–1746, 2055–2201 | 380 | Pure functions: easiest extraction |
| Offsets (mutate `x.data`/`y.data` in place) | 990–1211 | 220 | `ColumnOffsets`; callers are only `WGLScatterPlot.js` and `ChartManager.js:580` |
| Stats | 1649–1658, 1785–1872 | 110 | With the codec |

Surface used from outside (production code only):

| Member | Refs | Files |
|---|---|---|
| `columnIndex` | 161 | 54 |
| `getColumnValues` | 91 | 25 |
| `getColumnColors` | 41 | 28 |
| `addListener` / `removeListener` | 40 / 20 | — |

Raw data is reached in about 150–200 places, mostly through an alias such as
`const c = ds.columnIndex[f]; c.data[i]`. Code also writes column data in place in
`TagModel.ts`, `GateManager.ts` and `table/DataModel.js`. Dimensions use the store's internals
(`filterBuffer`, `filterArray`, `_callListeners`).

Events are string keys with untyped payloads, and adding a listener returns no disposer. One
internal cache invalidation depends on listener insertion order. `ChartManager.js:831` mutates the
payload that is shared between listeners. `charts.d.ts:37–45` declares the wrong typed-array types
for `integer` and `multitext`. `checkJs` is off, so none of the JSDoc is enforced.

## ChartManager

| Group | ~Size | Seam |
|---|---|---|
| Bootstrap: `window.mdv`, DataStores, DOM shell, IPC, gates | 190 | — |
| Datasource links (valueset, interaction, colour sync, offsets) | 270 | `datasourceLinks.ts` |
| Layout / popout / theme | 150 | Into `GridstackManager` |
| View session: `_loadView`, `_init`, readiness | 330 | Into `ViewManager`, with an `AbortSignal` per load |
| State / serialisation | 200 | Pure `getUpdatedColumns`; `getState` without side effects |
| Column loading | 420 | `ColumnLoader` (above) |
| Chart registry + `addChart` / `_addChart` | 370 | What stays |
| Info alerts, menus, dialogs | 140 | `InfoAlerts` (pure DOM) |

Coupling:

- Charts reach ChartManager through `window.mdv.chartManager`: 47 references in 32 files.
- `ViewManager`'s constructor and `GridstackManager.positionChart` read the global. The first
  works only because of construction order. The second is where #706 fails.
- The React `ChartManagerProvider` falls back to the global and is used by 3 files. It is meant
  as the abstraction layer: code that goes through it can later be repointed without touching
  callers, so new React code should use the context, not the global. Its fallback can go once
  everything that renders charts mounts the provider.
- Anything that changes how ChartManager is reached (the global, the context, a `ChartHost`)
  overlaps with the workspace work in #719. That PR's direction is not to build further on
  ChartManager, so check its state before any step here that touches the global.
- No test imports ChartManager; six tests stub the global by hand.

Config handling:

- Zod validation in `initialiseChartConfig` (`chartConfigUtils.ts:166`) only logs, and as it
  stands it is mostly noise:
  - It runs before the chart is given an `id` (178), and the schema requires one
    (`ChartConfigSchema.ts:75`). So every newly added chart fails validation.
  - `OrthographicViewStateSchema` requires a 3-element `viewState.target` (308). Many saved 2D
    deck charts have 2 elements: 46 in the local sample (`DeckDensity`, `DeckScatter`,
    `DeckContourScatter`, `SpatialDataMdvRegionReact`). Some have no `viewState` at all.
  - Schema keys have drifted from chart types (see `legacy-chart-survey.md`), so several common
    types are checked only against `BaseConfigSchema`.
- No schema is applied before legacy conversion, to `getState` output, or to views.
- Plan: make validation part of loading rather than a log line, together with legacy conversion
  (#615). That means:
  - validate after the `id` and defaults are filled in, or accept a "new chart" input shape
    without them
  - fix the schemas against real saved configs, starting with `viewState.target`
  - put the schema on the chart type: `ChartType<T>` carries a `schema` whose inferred type is the
    chart's config, so the config type and its check have one source, and `initialiseChartConfig`'s
    generic `C` comes from it
  - throw or report (to `validationFindings`) only once the false failures are gone
- `_addChart` rewrites `config.param` in place, inside `viewData.initialCharts` (2025).
- Legacy fix-ups are spread over about eight places: ChartManager 657, 903, 1606, 810, 2125;
  `BaseChart.ts:165`; `normalizeLegacyColorLegendConfig`; per-type `adaptConfig`.
- Chart removal logic exists in four copies: 1758, 2046, 868 and `ViewManager.removeChart`.

## Bugs found (checked against the source)

- `ChartManager.js:303–306`: a link to a missing datasource `return`s from the constructor's
  link loop. That skips the remaining links and the gate setup.
- `ChartManager.js:984`: `i + (1 % 100) === 0` is never true, so the progress message never updates.
- `ChartManager.js:2193`: `removeAllCharts` reads `ch.window`, but `Popout.ts:106` sets `.win`.
  Popped-out charts are not closed on a view change.
- `ChartManager.js:1133`: `getState` writes `panelWidth` into `viewData` as a side effect, and
  can throw if the width isn't a `calc()` value.
- `DataStore.js:1158`: `resetColumnOffsets` tests `fc[n]` instead of `fc.data[n]`, so the
  filter is ignored.
- `DataStore.js:1037`: the max starts at `Number.MIN_VALUE` (the smallest positive number), so the
  rotation origin is wrong when all coordinates are negative.
- `DataStore.js:1342`: `setColumnData` pushes duplicates into `columnsWithData` when a column
  reloads.
- `DataStore.js:1222`: the `indexes` cache is never invalidated on `dataChanged`.
- minMax and quantiles are not recomputed after edits or offsets.
- The highlight field is misspelt `highightedData` (12 references, including
  `react/selectionHooks.ts:93`).

## Suggested order

Each step can merge on its own.

1. **Bug fixes** above, each with a test. Add a `getChartManager()` accessor and declare
   `window.mdv` in a global `.d.ts`. Fix #706.
2. **Typed interfaces, no behaviour change:**
   - a `ChartManagerApi` with the members counted above, so test stubs are typed
   - a `DataStoreEvents` map with `on(type, fn) → dispose` alongside `addListener`
3. **Pure extractions:**
   - colours → `columnColors.ts`
   - `InfoAlerts`
   - `getColumnsRequiredForChart` / `getUpdatedColumns`
   - one `removeChart(id)` used by all four removal sites
4. **`ColumnLoader` in TS.** A promise per in-flight column replaces polling and fixes the reset
   race. One `ensureColumns(ds, specs)`; `decorateColumnMethod`, `link_utils` and
   `DataLoaderUtil` point at it. Leases and the data-context provider come next.
5. **DataStore modules:**
   - `columnCodec.ts` (collapses most datatype switches)
   - `ColumnOffsets` (owns `originalData`; later a derived column, see `computed-columns.md`)
   - `FilterState` behind a `DimensionHost` interface
6. **Column accessors.** Add `getColumn(field)`, then codemod the 161 `columnIndex` reads file by
   file, starting with `DataModel.js`, ChartManager, `GateManager` and the WGL charts. Observable
   column objects plug in here.
7. **Move the view session into ViewManager.** Introduce `parseChartConfig` at the `addChart`
   entry point, which is where #615's zod transform belongs. Add View/State schemas (#293).
   Before that, fix the false validation failures above and move schemas onto `ChartType`.
   That part doesn't depend on the ChartManager steps and can go first.
8. **Rename the remainders to `.ts`.** Split `DataSource` into `DataSourceConfig` and the runtime
   panel object. Inject a narrow `ChartHost` into charts instead of the global, through the
   existing React context where possible. This step and the global accessor in step 1 should be
   agreed with #719.

Legacy chart migration (see `legacy-chart-survey.md`) mostly sits apart from this. One link:
each migrated chart is a chance to read data through column objects or hooks instead of
`columnIndex[f].data`, so React charts should go through whatever step 6 introduces.
