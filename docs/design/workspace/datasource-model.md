# Workspace and derived datasources

Status: proposal for review (2026-12-03). Builds on [plan.md](plan.md) ("Integration boundary"),
[computed-columns.md](../computed-columns.md) (step 4, #736) and
[spatial-tables/04](../spatial-tables/04-views-datasources-chartmanager.md), whose views,
datasources and ChartManager options this note picks up.

## Principle

The workspace is a new kind of view on a blank canvas, and a chance to rethink the app lifecycle
and chart management without being held to the old style. So:

- **The workspace's own designs come first:** its view format, its datasource and views model, and
  how charts are created and hosted. Each is designed without asking what `ChartManager` needs.
- **`workspace/legacy/` translates; it is not a constraint.** It turns the new structures into what
  the old runtime needs (a synthesised `viewData.dataSources`, a staging `contentDiv`) until each
  part of the old runtime is replaced. Nothing it produces is saved or shapes a new interface. When
  translating gets awkward, replace that part of the old runtime for workspace views rather than
  bend the new design.
- **The only compatibility owed is to preview-off users**, whose views keep the old path unchanged.

## Why now

The workspace preview is on `main` (#719), and so are derived datasources (#736). With the preview
on, the two meet in ways the plan left for later:

- **A recompute that changes a derived table's row count empties its cards.** `replaceDataStore`
  removes and rebuilds the charts on that datasource without any event. The old chart divs are the
  ones the cards hold, and nothing tells the workspace about the new ones.
- **Opening a patch table rebuilds the whole view.** `addDataSourceToView` re-runs `_init`, so the
  workspace treats it as a new view and loses its unsaved layout.
- **The workspace can't add a chart on a datasource without a legacy pane.** `chartSources()` only
  offers datasources with a `contentDiv`, because `ChartManager.addChart` builds the chart inside
  that pane first.
- **New derived datasources don't appear in the Data tab** until the view reloads.

Review of #736 set a direction: no new `ChartManager` events. Instead, an observable,
project-level model of datasources (and later views) that the rest of MDV reacts to. This note
proposes the smallest version of that model the workspace needs now, and what it leaves for v2.

## What exists on `main`

- **`DerivedDataSourceHost`** (`src/computed/derivedDataSources.ts`): `derivedDataStore`,
  `addDerivedDataSource`, `replaceDataStore`, `removeDerivedDataSource`. `ChartManager` implements
  it; tests use a fake.
- **A derived datasource's `dataStore` is `observable.ref`**, so a replacement can already be
  observed. The patch-grid layer reads it inside a reaction and follows a replacement without being
  rebuilt.
- **`cm.dataSources` is a plain array**, not observable (`makeObservable` leaves it commented out).
  So adding or removing a datasource can't be observed.
- **`replaceDataStore` sets `ds.dataStore = next` before it rebuilds the charts**, and returns a
  promise that settles when they are rebuilt. A reaction to the store therefore fires before the
  new chart objects exist.
- **The workspace reaches `ChartManager` only through `workspace/legacy/LegacyChartAdapter.ts`**,
  which listens with `cm.addListener` (`view_loaded`, `chart_added`, `chart_removed`, `filtered`).

## The proposal: four changes

Not proposed now: moving datasource ownership out of `ChartManager`, charts adapting to a new store
in place, or a new datasource format. Those stay v2 data-layer work. The aim is to fix the shape of
the interface now, so later work changes what's behind it rather than the code that calls it.

### 1. A small observable datasource model (`ProjectData`)

"The model" in this note means one object holding the project's datasources, which the workspace
watches instead of asking `ChartManager`. `plan.md` calls it `ProjectDataAdapter` and places it
"before runtime construction", later. Bring forward its read side:

```ts
type DataSourceOrigin =
    | { kind: "stored" }                                // the project's own tables
    | { kind: "spatial"; store: string; table: string } // read from a SpatialData store
    | { kind: "derived"; node: string };                // made by a computed-graph node

type DataSourceEntry = {
    readonly name: string;
    readonly origin: DataSourceOrigin;
    readonly dataStore: DataStore;   // observable ref: replaced when the row count changes
    readonly keyColumns?: readonly string[];  // together unique; see change 4
};

interface ProjectData {
    readonly dataSources: readonly DataSourceEntry[];   // observable list
    get(name: string): DataSourceEntry | undefined;
}
```

- **Three origins.** Stored tables, tables read from a SpatialData store
  ([spatial-tables/01](../spatial-tables/01-js-dataloader.md); its `backing` idea becomes this
  provenance now that ADR-0023 replaces "write to h5" with Icechunk), and derived tables (#736).
  Doc 04's "datasources derived from spatial objects at runtime" is the same idea; derived tables
  are its first real case. Only `stored` and `derived` exist today.
- **Which datasources a view uses is a views question**, not a datasource property, so it is left
  out of the entry (see change 3).
- **Backed by `ChartManager` at first.** The entries wrap the existing `cm.dataSources` records,
  made observable with `observable.shallow` in `ChartManager`'s `makeObservable`; its in-place
  `push` and `splice` already keep one array identity.

  **Direction (xinaesthete):** this backing is pragmatic and short-term. The target is observable
  datasources and views structures migrated out of `ChartManager`. So the workspace reads only
  `ProjectData`, never `cm.dataSources`, and swapping the backing later changes nothing that calls it.
- **The workspace reads it with reactions.** The Data tab, a newly registered derived table and a
  replaced store all arrive the same way. The adapter keeps `addListener` only for chart lifecycle
  (`chart_added`, `chart_removed`) and `view_loaded`, which it already uses.
- **Write operations stay where they are** for now: `DerivedDataSourceHost` for derived tables,
  the existing upload path for stored ones. A later version of the model takes them over.
- **The SpatialData store cache belongs here eventually.**
  [spatial-tables/03](../spatial-tables/03-shared-spatial-contexts.md) proposed hanging it off
  `chartManager` or `ProjectContext`; the project-level model is a better owner. Legacy charts still
  render in separate React roots, so it must stay reachable as a project singleton, as doc 03 says.
- **With the preview off nothing reads it**, so the only change is that `cm.dataSources` becomes
  observable.

### 2. Fix the emptied cards, as the model's first user (#736)

- **The adapter reacts to `entry.dataStore` changing** for a datasource with cards on screen, and
  marks those cards as rebuilding (a placeholder, not an empty box).
- **The rebuild signal (decided, xinaesthete): the promise on the record.** `replaceDataStore` keeps
  the promise of the rebuild in progress on the datasource record (`ds.rebuilding`, cleared when it
  settles). The adapter's reaction to the store change awaits it, then hosts the rebuilt charts in
  their existing cards. A test with the fake host can await the same promise. (The alternative, an
  observable rebuild counter, was not chosen.)
- **A chart that fails to rebuild** (proposed). Today `replaceDataStore` only logs the failure, and
  the chart disappears. Instead, the promise settles with each chart's outcome. Charts that rebuilt
  are hosted in their cards as usual. A card whose chart failed shows a failed-chart placeholder
  with the error, and offers Retry (add the chart again from its kept config, on the current store)
  and Remove. Its config is kept, so saving doesn't silently lose the chart.
- **Overlapping replacements are serialised** (proposed). Today nothing stops a second
  `replaceDataStore` on the same datasource while the first is still adding charts, so a chart can
  be built on a store that has already been replaced. Instead, replacements of one datasource run
  one after another, and a waiting replacement is superseded by a newer one, so only the latest
  store is built. A chart counts as rebuilt only if it was built on the datasource's current store;
  one built on a superseded store is removed and built again. `ds.rebuilding` is the promise of the
  whole queue. A test with the fake host starts two replacements back to back and checks that every
  chart ends up on the second store.
- **Positions.** `replaceDataStore` reads each chart's position from its div's offsets. With the
  preview on, that div is inside a card, so the numbers are card-relative. The workspace ignores
  them (the card keeps its place), but they become the rebuilt chart's `config.position`, which a
  legacy save would write. The workspace records each hosted chart's real pane position as
  `paneGeometry`, but only the save path (`viewChartConfigs.ts`) reads it, and the rebuilt chart is
  a new object without it. ~~The fix should carry `paneGeometry` over to the rebuilt chart in the
  adapter.~~ Done instead in `replaceDataStore`: it reads `paneGeometry` when a chart has one, as the
  save path does, so the rebuilt chart is created at its pane's place and size, and a chart that fails
  keeps a config with them too. With the preview off no chart has one, so nothing changes.
- **Lost filters and selections** on the old rows are expected, as in #736. The card should not
  imply otherwise. Once filtering runs on workers
  ([spatial-tables/05](../spatial-tables/05-dimension-async-filtering.md)), replacing a store must
  also cancel filter work still running on the old one.
- **Everything stays in `workspace/legacy/`**, except the rebuild signal itself.
- **Status:** the rebuild signal, the rebuilding and failed placeholders with Retry and Remove, and
  positions are done, without `ProjectData`: the adapter watches each datasource whose store is
  observable (derived ones) directly, which `ProjectData` replaces later. Overlapping replacements
  are not serialised in `replaceDataStore`; `DerivedDataSourceBinding` already applies a newer
  result only after a rebuild finishes, which covers the one caller today. If two did overlap, the
  cards would report once, when the last settles.

### 3. Workspace views have no `dataSources` section

In the workspace there is one canvas, but `ChartManager` underneath still splits `cm.contentDiv`
into one pane per datasource in `viewData.dataSources` (`_init`), and `addChart` builds each new
chart's div inside that datasource's `ds.contentDiv` before the adapter moves it into a card. So a
datasource the view doesn't list has no pane:

- the workspace can't offer it in Add chart (`chartSources()` filters it out);
- "New patch table" must call `addDataSourceToView`, which re-runs `_init` and rebuilds every chart.

**Direction (xinaesthete): workspace views don't have a `dataSources` section.** A view's datasources
follow from what it uses: each chart's `dataSource` binding, plus derived tables referenced by
layers on spatial charts. "Adding a datasource to the view" stops being a step; adding a chart on
it is enough. ADR 0026's candidate format kept `dataSources` keys by oversight; the superseding ADR
at the persistence checkpoint drops them (see change 4 for highlights).

Two routes for the legacy runtime, which still needs `viewData.dataSources` to build panes, gates
and filter listeners:

- **Translate (smaller).** With the preview on, the adapter keeps `viewData.dataSources` as runtime
  state, filled from what the view uses, never saved. A chart on a datasource without a pane is
  built in a hidden staging `contentDiv`, then moved into its card as usual. No `_init`. "New patch
  table" creates the node, then adds a table card, or none when the table is only used as a layer
  on a spatial chart (the common case).
- **Replace `_init` for workspace views (larger).** The workspace loads a view's charts itself,
  from its own model, as one surface that still uses real `DataStore`s: doc 04's "cheaper path" for
  a new view kind. This removes the need for most of the translation, and is where the principle
  above points. Cost: the readers doc 04 lists (`_init`, `getState`, `hasUnsavedChanges`, the
  change-view and add-view flows) need workspace-side equivalents rather than a synthesised input.

**For review:** start with translate and replace `_init` next, or go straight to replacing it.
Either way, with the preview off, `addDataSourceToView` and `_init` stay as they are.

A docking layout doesn't change this: a dock panel hosts a chart's div as a card does, so docking
changes where a new chart lands, not how it is built.

**Still to check,** whichever route: what else reads `viewData.dataSources` and where each gets its
answer once the section is gone. Doc 04 audits the pane-related readers; beyond those:

- highlights (change 4);
- `computed.prepareView`, which decides which derived tables to compute when a view opens;
- `removeDerivedDataSource`'s "still in the view" guard;
- ADR 0030, which sends filter events only for datasources the view shows.

Layer-only use of a derived table must still keep it computed and registered; the computed graph's
own references may be the right source for that, rather than the view.

### 4. Saving: the computed graph and highlights join the persistence checkpoint

The persistence checkpoint in `plan.md` gains these requirements:

- **The workspace's save must write the computed graph** as `getState` does today, and refuse to
  overwrite a graph this runtime couldn't read (`computed.savedGraph()` returns nothing then).
- **The graph shouldn't stay one big file for good (xinaesthete).** Like `views.json`, one
  `computed_graph.json` grows with every analysis, conflicts when several users edit, and shows
  every node to everyone. Splitting it is harder than splitting views, because nodes feed each
  other and views share derived tables. Mostly out of scope for this note, but it should be
  reviewed before code depends on one file. ADR 0028 lists it as an open question.
- **Editing the graph is an unsaved change** in the workspace's own unsaved-changes state, as it is
  for the legacy view.
- **Data references in the new view format** refer to a derived datasource by name, and must not
  assume one name means one fixed table: its rows change with its params. The plan already says
  bindings may later name a table instance; derived tables make that a real case now.
- **No `dataSources` section** (change 3). Highlights move to their own top-level map keyed by data
  binding, with entries only for tables that have highlighted rows.
- **Highlights are stored by key, not row index.** Row indices are wrong as soon as a derived table
  recomputes with different rows. Each table should declare its key (`keyColumns` above), which
  may span several columns and must be unique across the datasource. Spatial tables already have
  one: the `region_key` and `instance_key` pair, since an instance id is only unique within its
  region. They are the first straightforward case, and the open "pick into shared highlights" half
  of [spatial-tables/00](../spatial-tables/00-table-element-association.md) builds on it. A table
  without a key can't save highlights.
- **Converting an old view drops highlights it can't key** (ADR 0028). Row indices on a table with
  a key become keys at conversion; on a table without one they are dropped, and the conversion
  alert says so.

And one known cost: `_init` awaits `computed.prepareView` before a view is ready, so a slow derived
table holds up the whole view. "Readiness per table" stays a later item, now with a concrete reason.

## Order of work

1. **Review this note** with xinaesthete. Settled so far:
   - an observable `cm.dataSources` as a short-term backing only, behind `ProjectData`;
   - the rebuild signal: the promise on the datasource record;
   - workspace views have no `dataSources` section.

   Still open: translate or replace `_init` for workspace views (change 3).
2. **PR: the model and the #736 fix** (changes 1 and 2), with an adapter test that replaces a store
   under a hosted card.
3. **PR: charts on any datasource as cards** (change 3, by the chosen route).
4. **The persistence checkpoint**, with change 4's requirements and an ADR superseding 0026.

Layout modes (grid or tiling per view) don't depend on any of this and continue in parallel.

## Left for v2

- Replacing a store as the model's own operation, with charts adapting in place (an optional
  `adoptDataStore` on charts), which depends on the chart migration.
- Observable datasources and views structures that own their state, migrated out of
  `ChartManager`, which then reads from them. This is the target the short-term model points at.
- The `spatial` origin: a zarr-reading `DataLoader` (spatial-tables/01) and the project-scoped store
  cache (spatial-tables/03) behind the model.
- Column objects, column types, Icechunk and the rest of the saved-view format.

These go in the v2 review as data-layer items, with this model as their starting point.
