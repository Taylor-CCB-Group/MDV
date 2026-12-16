# Computed columns and derived datasources

Status: design (2026-11-30). Builds on [dataflow-graph.md](dataflow-graph.md). The motivating
case is reproducing the TNBC "continuous anchor" analysis in the browser with intraspatial's
region statistics:

- R1: histogram op;
- R3: zonal statistics;
- R4: SIMBA's patch grid;
- R5: the anchor screen with a permutation null.

The executable form of the specs below is [`src/computed/computedSpec.ts`](../../src/computed/computedSpec.ts).

## Problem

Today MDV's columns are computed in Python and written to the project. That works for things
computed once. It does not work for an analysis whose inputs are what the user is exploring: patch
size, which anchor, which region set, which cells. Each of those would mean a new Python run and a
new baked-in table. Nothing in the table would record that, say, `collagen_median` came from a
300 µm grid over Leap034 with SIMBA's support rules.

intraspatial can now compute these per-region tables in the browser. On this case they match
SIMBA:

- patch bounds and ids exactly;
- Cu medians exactly;
- ρ to the bit.

So MDV needs two things:

- a way to hold the results as columns and datasources that **know how they were derived**;
- a way to **recompute** them when an input changes.

The starting point is the direction already set:

- a runtime-computed column is a `MultiColumnQuery` (`src/links/link_utils.ts`), as
  `RowsAsColsQuery` is;
- it has a serialised form that records its provenance and how to recompute it.

## Two kinds of output

The R-series results are not all the same shape, and the shape decides where they live.

| Output | Rows | Example | Lives as |
|---|---|---|---|
| **Columns** | the input datasource's rows | per-cell distance to the nearest collagen fibre; a gene-set score; an expression (ADR-0007) | a `MultiColumnQuery` on that datasource |
| **Datasource** | new rows, one per region / sample × feature | the patch table; the ROI table; the anchor screen's long table | a **derived datasource** whose definition is the spec |
| **Value** | none: a tensor a chart draws | the cross-PCF matrix; a TCM raster | a chart-owned node (cross-PCF today) |
| **Element** | one per feature of new geometry | the patch grid; a wand region; a new segmentation | a **computed spatial element**, annotated by a derived datasource (see [Computed spatial elements and layers](#computed-spatial-elements-and-layers)) |

A per-region table is a new datasource, not columns on cells: it has its own rows and its own row
count, which changes with the patch size. Charts on a derived datasource name its columns as plain
`FieldName`s, exactly as they do for any datasource, because the datasource itself is the computed
thing. A `MultiColumnQuery` is needed only when computed columns sit beside stored ones on an
existing datasource.

Single- versus multi-column output is not a distinction worth an interface. A query yields
`columns: DataColumn[]`, and a single-column one yields an array of length one. That is
`MultiColumnQuery` as it stands, and the unused `ColumnQuery` sketch in `link_utils.ts` can stay
deleted.

## The spec

Every computed thing is a **node**: an op, its inputs by reference, its params, and its output
schema. The shape matches intraspatial's serialised `GraphNode` (`{ id, op, params, inputs }`,
`src/gpu/graph/graph.ts` `toJSON`). As the dataflow doc asks, that keeps the vocabulary shared, so
the intraspatial composer could open an MDV analysis.

```ts
type ComputedNodeSpec = {
    id: string;                    // stable, unique within the project
    label?: string;
    op: string;                    // "patchGrid", "zonalStats", "anchorScreen", …
    opVersion: number;             // bumped when an op's output changes for the same inputs
    inputs: Record<string, InputRef>;
    params: Record<string, unknown>; // validated by the op's own zod schema
    output: OutputSpec;
    live?: { filters: "follow" | "snapshot" };          // default "snapshot"; see Liveness
    materialised?: { key: string; at: string; snapshot?: string; library: string }; // see Storage
};
```

### Inputs are references, never copies

```ts
type InputRef =
    | { kind: "column"; datasource: string; field: FieldSpec }     // a name, or a query
    | { kind: "columns"; datasource: string; fields: FieldSpec[] }
    | { kind: "rows"; datasource: string; rows: "all" | "filtered" | { gate: string } }
    | { kind: "domain"; datasource: string; ref: DomainSourceRef } // reused as is
    | { kind: "frame"; datasource: string; region?: string; micrometresPerUnit?: number }
    | { kind: "image"; region: string; element: string }           // an image source
    | { kind: "regions"; from: "shapes"; region: string; element: string }
    | { kind: "node"; node: string; port?: string };               // another node's output: the edge
```

- `node` refs are the edges, and they make the spec a graph. Patch grid → zonal stats →
  anchor screen is three nodes, each referring to the one before. **A dependency on another node
  is always a `node` input**: nothing else is an edge. `port` names one of the node's output
  columns, for an input that wants only that column.
- `domain` is today's `DomainSourceRef`, unchanged, so a cross-PCF config already has the right
  shape for its domain input. `datasource` names the table whose gates, charts and regions the
  ref means. Its key is the window's geometry (`DomainSource.key`), so the same polygon drawn as
  a selection or saved as a gate is the same input.
- `frame` is the analysis frame (µm) of a datasource's region: its SpatialData transform, else
  `regions.scale`, with `micrometresPerUnit` applied only when the store leaves its unit unstated.
  Its key is the resolved matrix and unit, not where they came from.
- `image` and `regions` name SpatialData elements by region key and element name, the same
  identity the spatial viewer uses. They never name a URL or a local path. An `image` ref is an
  **image source**: its channels, levels and placement are read from the store, and the reading
  node chooses in its params which channels, at which level and where pixels count (its **read
  options**), so two nodes can read one image differently. Earlier MDVs saved one `raster` ref
  per channel; those still parse, but binding refuses them.
- `column` and `columns` take `FieldSpec`s, so an input can itself be a query over stored
  columns, such as a `RowsAsColsQuery`, wherever a chart could use one. A `column` input that
  resolves to more than one column is an error at resolve time. They do not take a
  `ComputedColumns` ref, which belongs to chart config only.
- **Node-made data is read through edges.** A node reads a column another node made through a
  `node` input to that node, with `port` naming the column. The worked example's `screen` reads
  `imc_collagen_i_median` through an edge to `patch_stats`, and `sample` through one to `patches`.
  `column` and `columns` take stored columns only: one that names a derived datasource is
  refused when inputs are bound. A `rows` input may still name a derived datasource, to follow
  its filter, but only if the reading node reaches the table's producers through `node` inputs,
  so evaluation order and content keys never miss a dependency that is only written as a name.
- `rows` is the selection input that ADR-0005 calls a `support`. `"filtered"` means the
  datasource's current filter; `{ gate }` means a saved gate. Later, `rows` should also accept a
  reference to a selection node, so a node can follow a local selection rather than the
  datasource's one global filter. That is the dataflow doc's "more than one of everything", and the
  anchor screen does not need it.

### Params belong to the op

Each op registers a zod schema for its params. The spec stores the params as plain JSON and the
op validates them. That gives a discriminated union by `op` without every op's schema living in
`ChartConfigSchema`.

An MDV op is intraspatial's **op descriptor** (`intraspatial/graph/descriptor`, intraspatial
ADR-0026) plus MDV's host runtime: `defineOp(descriptor, runtime)`. The descriptor gives the op's
name, version, label, category, help, declared ports and params; the runtime says where it runs
and how its results are cached. A param's UI metadata (label, help, units, warp, step, widget) is
its zod `.meta()`, which intraspatial's `paramsJSONSchema` carries into the params' JSON form. A
patch size is `units: "µm"` with an `"exp"` warp, so the slider spends its travel evenly over
50–600 µm. MDV and intraspatial share one zod, so they share one meta registry.

### The output schema is known before running

An op declares its output from its params and its inputs' metadata, without running:

```ts
type OutputSpec =
    | { kind: "columns"; datasource: string; columns: ColumnSpec[] }
    | { kind: "datasource"; name: string; key: string; columns: ColumnSpec[] }
    | { kind: "value"; type: string }
    | { kind: "element"; elementType: "shapes"; name: string; coordinates: { datasource: string };
        table: { name: string; key: string; columns: ColumnSpec[] } }; // see Computed spatial elements
type ColumnSpec = { field: string; name: string; datatype: DataType };
```

So the add-chart dialog and the column pickers can list `collagen_median` before the first
compute finishes. It also lets a saved view be validated against a datasource that does not exist
yet. Zonal statistics, for example, has `<channel>_<stat>` columns for each channel in its
inputs and each stat it was asked for. `ColumnSpec` becomes ADR-0024's column-type contract when
that lands.

### Op identity and determinism

The **content key** of a node is a hash of:

- `op`;
- `opVersion`;
- the canonical JSON of its params;
- the content keys of its inputs.

This is the same rule as intraspatial's memo key (`op | params | inputKeys`).

The hashed text is the node's **recipe**: canonical JSON of op, params and input keys, readable,
and what the provenance panel shows. An upstream node appears in it by its key, a fixed-size
digest, not by its own recipe. Otherwise each level would embed and re-escape everything
upstream, and keys would grow exponentially with depth.

- An input's key is derived as follows:
  - a source-store column or raster: its path in the store and its element, since source stores
    are never written (ADR-0023);
  - a project column: its version, until Icechunk; then the snapshot it was read at;
  - a row selection: its filter or gate generation;
  - a node: that node's key.
- Ops must be deterministic under their key. Two cases matter:
  - **Random nulls take their seed as a param.** `anchorScreen` derives each sample's stream from
    `seed` and the sample's key, so a sample's p does not depend on which other samples ran.
  - **Runtimes must agree to share a key.** For these ops they do, so "CPU or GPU" is a
    scheduling choice, not part of the key:
    - `anchorScreenGpu` with its default shuffle gives the CPU's p exactly;
    - the zonal counts, and the exact-pass quantiles, are the same on both runtimes.

    Zonal sums and means are the exception: the GPU accumulates them in f32 per tile, so they
    differ from the CPU's in the last bits. Each op should declare such tolerances. An op whose
    runtimes differ by more than that must take the runtime as a param.

## Where it executes

An op registers one or more runtimes. The executor chooses among them:

```ts
type ComputedOp<P> = {
    id: string;
    version: number;
    params: z.ZodType<P>;
    inputs: Record<string, InputKind>;
    output(params: P, inputs: InputMeta): OutputSpec;
    run: Partial<Record<"worker" | "gpu" | "main", (ctx: RunContext, inputs: Resolved, params: P) => Promise<Outputs>>>;
};
```

- **worker**: CPU ops (`anchorScreen` CPU, `patchGrid`, `zonalHistogramCpu`). This generalises
  what `crossPcfWorker.ts` did: plain data in, typed arrays out, transfer rather than
  copy, and an `AbortSignal` that terminates the worker. One generic worker module dispatches
  by op id, so each op does not need a worker file of its own.
- **gpu**: `zonalStatsTiled`, `anchorScreenGpu`, `patchSupportGpu`. These run on the main thread.
  - **Prefer one device shared with deck.** With separate devices, a raster the viewer has
    already uploaded is uploaded again for the op. Results that a layer draws, such as a
    density or a patch colouring, also have to be read back and uploaded again. Both cost memory
    and time, and the redundant copies are what this should avoid.
  - **This is not a blocker.** deck's current limits may make sharing hard. Until they are fixed,
    ops run on intraspatial's own device and pay for the copies. The op interface takes the
    device from the executor rather than choosing one, so switching later changes no op.
  - Running GPU ops in a worker with a device of its own would rule out sharing. That makes it
    the wrong move while sharing is the aim.
- **main**: only for trivial ops.

A broader direction, beyond this design: `raster` inputs and outputs are a case of **extending a
layer through ops**. A density, a mask or a patch colouring derived on the GPU would be drawn by
the layer that already holds the source raster, on the same device, without a copy. The anchor
screen does not need this, but the node and device choices above are made so as not to rule it
out.

intraspatial's op graph is used **inside** an op, where it helps: zonal statistics drives a
`ZonalAccumulator` tile by tile. It is not MDV's graph. This is option A in the dataflow doc,
where MobX handles change and laziness and heavy nodes lower to intraspatial calls. The node shape
is intraspatial's, so moving to option B later changes the runtime, not the saved specs.

The dataflow doc's fourth possibility also stays open: luma.gl's GPU graph (`@luma.gl/graph`,
released in luma.gl 10.0.0) as the execution layer under GPU ops. It is not evaluated yet. It fits this design because the op
takes its device and execution from the executor, so a luma.gl-backed runtime would be one more
entry in `run`. It also bears on sharing a device with deck: luma.gl 10 can attach a `GPUDevice` the
application created (visgl/luma.gl#3313), which luma.gl 9.4 cannot. Both questions need closer contact
with the deck.gl and luma.gl maintainers.

## Liveness and invalidation

The dataflow doc settles the behaviour: change propagates, and work happens on demand.

- **Each node is a lazily observed resource.** Its content key is a MobX `computed` over its
  inputs' keys. When the key changes, the node is **stale**. It recomputes only if something
  observes its output: a chart, a table, or a downstream node that is itself observed. Nothing
  off screen computes.
- **Stale while revalidating.** A stale node keeps serving its last result, marked stale, until the
  new one arrives. Charts on the patch table keep drawing while a new grid computes. A newer key
  aborts the run in flight; there is no debounce. Dragging the patch-size slider therefore aborts
  runs and starts new ones, and the result for the last value wins.
- **Results are cached by key** in an in-memory LRU, so going back to 300 µm after trying 150 µm
  is free.
- **Params and node edges are always live.** Changing patch size invalidates the patch grid,
  then zonal stats, then the anchor screen.
- **Filters are a choice per node**: `live.filters: "snapshot" | "follow"`, default `"snapshot"`.
  An anchor screen that reran on every brush stroke would be a surprising default: about 10 ms per
  sample on the GPU for ST, but seconds for a full-resolution zonal pass. With `"snapshot"`, the
  row selection is captured when the node is created or recomputed by hand. With `"follow"`, its
  generation is part of the key.
- **Derived datasources are computed on demand too.** That is when a view that uses one opens,
  not when the project opens. Today a view expects each of its datasources to have a row count
  before its charts are built, so opening such a view waits for the first compute, or uses a
  materialised result. The add-chart dialog runs inside a view that already references the
  datasource, so it adds nothing new. The coming view system is less datasource-oriented and
  should loosen this. A chart could then draw a placeholder until its datasource has rows.
- **Size changes.** A derived datasource's row count changes with its params. A DataStore's size is
  fixed today, so recomputing a datasource **replaces its DataStore**. Charts bound to it by name
  re-initialise against the new one. The same mechanism is needed for runtime datasources in
  general (spatial-tables doc 04, (C)). It is the largest prerequisite here.

  Rebuilding reaches only the charts whose own datasource was replaced. Anything that reads a
  derived datasource as a second store, such as a layer drawing it on another datasource's
  spatial chart, should look it up by name inside a reaction instead: the datasource record's
  `dataStore` is an observable ref, so a reader that resolves it there follows a replacement
  without being rebuilt. That is the direction to prefer; rebuilding is for charts that hold their
  store as a field.

Two counters on DataStore stand in for data in keys (step 3):

- `columnVersion(field)`, bumped by `dataChanged`, by removing the column and by adding rows;
- `filterGeneration`, bumped by every `filtered` event.

Both are observable, so a node that binds an input re-keys when it changes.

## In chart config

- **Charts on a derived datasource** use plain field names: `{ type: "table", datasource:
  "collagen_patches", param: ["patch_id", "collagen_median", "cu_median"] }`. `FieldSpecSchema`
  needs no change for the motivating case.
- **Computed columns on an existing datasource** are referenced, not inlined:
  `{ type: "ComputedColumns", node: "<id>", outputs?: string[] }`. This is a new member of
  `FieldSpecSchema`'s union beside `RowsAsColsQuerySerialized`. The node's spec lives in the
  project's computed graph (below), so two charts showing the same computed column share one node and one
  computation. This is the dataflow doc's "bindings, not copies": `RowsAsColsQuerySerialized`
  inlines its params, and should move behind a ref the same way (dataflow step 2).
- **Deserialisation dispatches on `type` through a registry.** It does not compare against
  `"RowsAsColsQuery"`, as `deserialiseParam`, `deserialiseValueRecursive` and `deserialiseConfig`
  each do today. A zod discriminated union is the schema. Each member's `fromSerialized` turns it
  into a live `MultiColumnQuery`.
- **Charts receive column objects, not field names.** A data context hydrates a chart's config.
  Every `FieldSpec` (a name, a rows-as-columns query, a computed-columns ref) becomes a lazy,
  observable column object that holds its data while the chart uses it. A chart reads the
  column object. It does not look up `columnIndex[field].data` by name, and it does not need to
  know where the column came from unless it wants to show that.
- **`computed:<node>:<output>` field names are legacy-only.** Each part is URI-encoded. Charts
  that still take strings, and `getConcreteFieldNames`, need a concrete name. For them, a computed column gets a reserved
  prefix, following `subgroup|name|index` for rows-as-columns, and is held as a dirty column on
  the DataStore. This is a shim for unmigrated charts. New code does not use these names, and
  no design should depend on them. The shim should go through the data layer's column loading,
  not grow `ChartManager`. It goes when the last string-based chart is migrated.

### Where specs are stored

- **Every node lives in one project-level registry**, the project's computed graph:
  `{ schemaVersion, nodes: ComputedNodeSpec[] }`. It is stored in the project's repository as
  **analyses** (#782, #811): one group per closed connected component of nodes, its body that
  component's `{ schemaVersion, nodes }`, committed from the browser through the repository proxy
  (ADR-0033). The runtime holds one flat graph; it is split into analyses when saved, and each
  analysis is validated on its own when loaded, so an invalid one blanks only itself. A save
  commits the graph captured with the view, before the view is posted; a static build reads a
  copied repository but doesn't save to it. It sits
  apart from the datasources list rather than in it; why is explained under schema versions,
  below. Node ids are unique across the project, so any node can be the end of an edge, wherever
  its output lands. `computed_graph.json`, the first cut, is no longer read or written.
- **Derived datasources are not listed separately.** They are the `datasource` outputs of nodes in
  the graph, assembled by name and joined on their `key`. A derived datasource has no `size`
  until computed. A view refers to it by name, like any datasource.
- **Computed columns on a stored datasource** are the `columns` outputs of nodes in the same
  graph. They are not kept in that datastore's config. A node reading them from a derived
  datasource's node is then an ordinary edge, not a reference across two stores that could drift.
  They survive switching views, which is the dataflow doc's persistence rule.
- Views hold nothing extra. They bind to datasources and nodes by name and id.

### Schema versions, so older runtimes are not confused

A project saved by a newer MDV will be opened by an older one: a deployment that has not upgraded,
or a static build made earlier. Today nothing tells the older runtime that it is reading something
it does not understand. It finds a datasource with no `size` and no stored columns, and fails
somewhere unrelated, or worse, shows something wrong.

- **Every datasource entry, stored or derived, carries a `schemaVersion`.** A runtime that meets
  a version newer than it knows shows that datasource as unavailable ("made by a newer MDV"),
  and the views that use it say so. It does not try to read it. Older versions are transformed
  forward by the zod schema.
- **Runtimes already deployed do not check versions.** They read every entry in the datasources
  list. So derived datasources are defined in the computed graph, which those runtimes never read. The views
  that use a derived datasource then fail on the missing name rather than on a half-understood
  entry. Once the check has shipped, the separation is only a convention.
- **A view loads without the datasources it can't have.** Whether a datasource is newer or simply
  missing, the view leaves it and its charts out and says why. When the view is saved, those
  charts are written back as they were loaded, so an older runtime does not lose them
  (`dataSourceSchemaVersion.ts`).
- **Nodes have the same rule at their own level.** If a runtime does not know a node's `op`, or
  knows only an older `opVersion`, the node is unavailable: it shows its materialised result if
  there is one, marked as not recomputable here. It does not break the rest of the view.
- **The version check comes first.** It is step 1 below, ahead of anything that writes a derived
  datasource.

The spike has the computed graph and its checks (`parseComputedGraph`): the version first, then
the shape, then missing nodes and cycles, nodes that disagree on a derived datasource's key or both
make a column, and reads by name that no edge covers.

## Materialised or recomputed

Recomputing is the default. Every output is reproducible from its spec, and a result's validity is
just "its stored key equals the current key".

A node's result is **materialised** when one of these holds:

1. **The user saves it.** "Keep this result" in the provenance panel.
2. **It is expensive.** For example a full-resolution zonal pass over a whole resection, where
   reopening the project should not cost tens of seconds.
3. **It must outlive what can compute it.** Static export, or a reader without WebGPU and with a
   CPU fallback too slow to use.

Materialised results follow ADR-0023:

- **They are written through the server to the project's Icechunk repository** as project
  columns. The derived datasource is a table there like any other.
- **The node spec and key are stored in the array attributes** (`mdv.computed`). The commit's
  snapshot id is recorded in `materialised.snapshot`.
- **On load:**
  - if the stored key equals the recomputed key, the materialised result is used and nothing
    runs;
  - if the keys differ, the result is shown as stale and recomputes when it is observed.
- **Icechunk's history is the result's history.** "What did this table say last week" is a
  snapshot, not a feature MDV builds.
- **Static export flattens materialised results into plain zarr** with their attributes. The
  static build shows them, and can recompute only if it has the runtime.

Until ADR-0023 lands, nothing is materialised: specs are saved and results are recomputed. No
new h5 write path is added for this.

## Provenance a user can see and edit

**Now:** the **graph view** (#784 variant A, spec #810) is the read-only provenance view. It's a
panel over the bottom of the view, in the legacy UI and the v2 workspace, opened by "Show in
graph" on a computed layer's row, in its settings and in a derived table's menu bar, and by a
launcher tab. It draws one **chain** at a time (nodes joined by edges or by the derived tables
they write; a source several chains read doesn't join them), with a picker for the others and
"All chains". React Flow draws it, laid out by depth with ELK's layered algorithm (loaded on
first use), so sources, nodes and tables sit beside what they connect to rather than in columns
by kind. Its inspector, in folding sections, shows each node's op and version, inputs, params
read through the op's zod schema (`paramFields`) and state, without pulling anything
(`graphView.ts`, `ui/GraphViewPanel.tsx`, `ui/graphLayout.ts`). A node run per sample
(`partition`, [analyses across regions](analyses-across-regions.md)) says so on its card ("per
sample of cells", or "only Leap034"), and its inspector lists each sample pulled with its own
state. Folding big chains, and what the launcher tab should become, are open.
Its inspector edits the params of nodes this MDV can run (V4, #818): each field's editor comes
from the op's zod schema, by its `.meta()` widget (`imageRead`, `pyramidLevel`, `columns`) or
else its kind, and every edit goes through `editNodeParams` (`nodeEdits.ts`), which checks the
op's schema and the graph and rewrites an output that follows the params (zonal statistics'
columns) through a function beside the op, until the descriptor's `deriveOutputs` (D2). Edits
are saved with the view. Inputs aren't edited there yet. The rest of this section is the
longer-term design.

Users do not get a node editor. They get a **provenance panel**, opened from:

- the column header menu ("How was this computed?");
- the datasource's menu, where a derived datasource carries a badge.

The panel shows the chain as a short vertical list, one card per node:

- **Op and status**: fresh, stale, computing (with tile progress from `onTile`), error, or
  materialised at a given date.
- **Inputs**, as links: a column, a gate, a SpatialData element. A `node` input opens that node's
  card.
- **Params**, as controls generated from each op's `ParamSpec`: a µm slider for patch size, a
  column picker for the anchor, a number field for permutations. Editing one updates the spec.
  The key changes, downstream nodes go stale, and observed ones recompute.
- **Actions**:
  - "Recompute" (needed for `"snapshot"` filter inputs);
  - "Follow filters";
  - "Keep this result" (materialise);
  - "Copy spec": the JSON, for a methods section or a bug report;
  - "Duplicate with…", which forks a node to compare 150 µm with 300 µm side by side as two
    datasources.

For a figure, the spec is the methods text: op, version, params, and inputs by element name.

Later, the intraspatial composer could open the same JSON for debugging. That is a developer view,
not this panel.

## Computed spatial elements and layers

Many of the per-region tables above describe geometry: a patch, an ROI, a wand region, a newly
segmented cell. The table is half the result; the other half is the shapes it describes. In
SpatialData those are an **element** and the **table that annotates it**, and MDV already treats
that pair as one thing (spatial-tables doc 00): a shapes layer is coloured, filtered, highlighted
and tooltipped through its table's DataStore. A computed region should arrive the same way, as a
layer on the spatial chart with its table behind it, not as a datasource that happens to have
coordinate columns and a pane of its own.

### An element output

```ts
type ElementOutput = {
    kind: "element";
    elementType: "shapes";          // "labels" later, for a segmentation
    name: string;                   // the element's key, e.g. "collagen_patch_grid"
    coordinates: { datasource: string }; // drawn where this datasource's spatial charts draw
    table: { name: string; key: string; columns: ColumnSpec[] }; // the annotating table
};
```

- **The table is a derived datasource** like any other. It is registered under `table.name`,
  charts can be added on it, it is replaced when its row count changes, and other nodes can add
  columns to it with `datasource` outputs joined on `key`, as zonal stats does in the worked
  example. Row *i* of the table is feature *i* of the element, matched by `key`, which is how a
  zarr element and its table are associated.
- **The geometry is part of the result, not columns of the table.** A patch is a rectangle, but a
  wand region or a segmented cell is a polygon; keeping geometry out of the table keeps the table
  plain columns. The patch grid keeps `x0`…`y1` and `cx`, `cy` as columns as well, because they
  are worth plotting and filtering by.
- **The element is in an analysis frame**: that of `coordinates.datasource`'s region, which is
  its SpatialData coordinate system where the store has one (else `regions.scale` µm). Geometry
  and the table's bounds (`x0`…`y1`) are both in it. A chart on **any** datasource in that frame
  draws it: the layer maps frame → chart through the chart's own frame's inverse, so a patch grid
  over IMC cells sits on a FLIM or ST chart of the same sample. Where the store leaves the unit
  unstated (as on the TNBC IMC data, where a "300" patch is 300 global units), the layer panel
  says so. A SpatialData coordinate system name takes the place of `coordinates` when elements
  move into sd.js (route 2 below).
- **An element may give a display footprint.** Patches at SIMBA's half-size stride overlap, so
  drawn whole, each covers two grid steps and the map looks twice as coarse as it is. The patch
  grid also returns each patch's stride-sized centre square (`tiles`), which cover the region
  once; the layer draws those by default, with whole patches as an option.
- **Downstream nodes read it by `node` edge**, as now. A `regions` input may also name a computed
  element, so zonal statistics over patches and over a hand-drawn ROI take the same kind of input.

### In the layers panel

- **Adding.** The spatial chart's layers panel lists the SpatialData elements in the region's
  coordinate system. Computed elements in that coordinate system join the list, with a badge, and
  so do the ops that make one: "Patch grid…", later "Wand region…" and "Segment this area…".
  Choosing an op creates its node with default params over the chart's region and cells, adds the
  element to the render stack, and opens its details.
- **Details.** A computed layer's details are the shapes panel (fill, stroke, colour by a column
  of its table) plus the node's params, generated from the op's `ParamSpec`: patch size on an
  `"exp"` slider, minimum cells. This is the provenance panel's card for that node, shown where
  the user is already looking. Editing the size recomputes the element and its table; the layer
  redraws, and charts on the table follow.
- **No datasource pane is needed.** The table is registered, so it can be charted, linked and
  brushed, but nothing requires a pane of its own. The first slice adds one only because a view
  cannot yet show a datasource without a pane, and its datasource toolbar was the nearest place
  for the control. The workspace in #719 removes per-datasource panes, which settles this.

### How it is drawn

Two routes, the first as a stepping stone to the second:

1. **An MDV host layer per computed element**, resolved by the render stack adapter as the scatter
   and gate overlays are (`deck:` host ids, `insertHostRenderStackEntry`). It draws the element's
   geometry from the node's result (deck's `SolidPolygonLayer` for patches) and colours, filters
   and highlights through the table's DataStore with the same row-indexed functions the points
   path uses. It works with the render stack as it is.
2. **An in-memory element in `@spatialdata/core`**, so a computed element is a `spatial` entry like
   a zarr one, and the shapes layer, its colour-by-column routing and per-feature state apply
   unchanged. This is the end state, and follows the preference for fixing things upstream rather
   than growing MDV-side layers. It needs sd.js to accept an element that no store backs, with an
   associated in-memory table.

Either way the render-stack entry is identified by the node id, so moving from the first route to
the second changes how the entry is resolved, and converting saved entries is mechanical.

The layer reads the table's DataStore by name, observably (see Liveness, "Size changes"): the
spatial chart belongs to the cells' datasource, so rebuilding the patch table's charts would not
reach it.

### Annotations

A computed region is a spatial annotation with provenance (see How this relates to what exists):
its params and inputs say how it was made, and brushing or a gate turns it into row membership on
a table. Editing a computed element by hand detaches it from its node: it becomes a stored
annotation that records the node and key it started from.

## Worked example: patch grid → zonal stats → anchor screen

The Leap034 analysis from the mock-up, as MDV would hold it:

- **Anchor**: median collagen I per 300 µm patch.
- **Correlated against**:
  - LA-ICP-MS metals and FLIM per patch;
  - ST genes per ST ROI;
  - IMC cell-type fractions.
- **Per specimen**, with 999 shuffles.

### Nodes

```jsonc
// 1. Patch grid over the IMC acquired area (SIMBA's collagen rules).
//    Output: datasource "collagen_patches", one row per kept patch.
{ "id": "patches", "op": "patchGrid", "opVersion": 1,
  "inputs": {
    "footprint": { "kind": "raster", "region": "Leap034", "element": "imc_roi_labels", "channel": 0 },
    "cells":     { "kind": "columns", "datasource": "cells", "fields": ["x", "y"] },
    "cellRows":  { "kind": "rows", "datasource": "cells", "rows": { "gate": "labelled_imc_cells" } }
  },
  "params": { "size": 300, "stride": 150, "units": "um", "footprintTest": "nonZero",
              "rules": [
                { "kind": "fraction", "name": "imc_acquired_fraction", "mask": "footprint", "min": 0.5 },
                { "kind": "count", "name": "n_imc_cells", "points": "cells", "min": 50 } ] },
  "output": { "kind": "datasource", "name": "collagen_patches", "key": "patch_id",
              "columns": [
                { "field": "patch_id", "datatype": "unique" },
                { "field": "sample", "datatype": "text" },
                { "field": "x0", "datatype": "double" }, // y0, x1 and y1 the same way
                { "field": "edge", "datatype": "integer" },
                { "field": "imc_acquired_fraction", "datatype": "double" },
                { "field": "n_imc_cells", "datatype": "integer" } ] } }

// 2. Zonal statistics per patch, one node per image. Each adds columns to the same rows.
//    IMC channels count only where it was acquired and the ROI labels are non-zero.
{ "id": "patch_stats", "op": "zonalStats", "opVersion": 2,
  "inputs": {
    "regions": { "kind": "node", "node": "patches" },
    "imc": { "kind": "image", "region": "Leap034", "element": "imc" },
    "imc_roi_labels": { "kind": "image", "region": "Leap034", "element": "imc_roi_labels" }
  },
  // Read options by image port; the level is the whole node's (above 0, a coarse preview).
  "params": { "images": { "imc": { "channels": ["Collagen I"], "acquiredArea": true, "mask": "imc_roi_labels" } },
              "level": 0, "stats": ["median", "iqr", "supportFraction"], "exact": true, "minSupportFraction": 0.5 },
  "output": { "kind": "datasource", "name": "collagen_patches", "key": "patch_id",
              "columns": [ { "field": "imc_collagen_i_median", "datatype": "double" } ] } } // … one per channel × stat

//    LA-ICP-MS on its own grid: any of its metals non-zero is SIMBA's acquired-area rule, on by default.
{ "id": "la_stats", "op": "zonalStats", "opVersion": 2,
  "inputs": {
    "regions": { "kind": "node", "node": "patches" },
    "laicpms": { "kind": "image", "region": "Leap034", "element": "laicpms" }
  },
  "params": { "images": { "laicpms": { "channels": ["Cu", "Zn", "Fe", "Mg", "Mn"], "acquiredArea": true } },
              "level": 0, "stats": ["median", "iqr", "supportFraction"], "exact": true, "minSupportFraction": 0.5 },
  "output": { "kind": "datasource", "name": "collagen_patches", "key": "patch_id",
              "columns": [ { "field": "laicpms_cu_median", "datatype": "double" } ] } } // … one per channel × stat

// 3. Anchor screen. Output: a new datasource, one row per sample × feature.
{ "id": "screen", "op": "anchorScreen", "opVersion": 2,
  "inputs": {
    // The features are columns of this edge's result (here the LA-ICP-MS node's), named in params
    // until port groups land. The anchor is an IMC column, from the other image's node.
    "table":   { "kind": "node", "node": "la_stats" },
    "anchor":  { "kind": "node", "node": "patch_stats", "port": "imc_collagen_i_median" },
    "samples": { "kind": "node", "node": "patches", "port": "sample" },
    // Which patches are screened: the patch table's own selection, not the cells' one upstream.
    "rows": { "kind": "rows", "datasource": "collagen_patches", "rows": "filtered" }
  },
  "params": { "features": ["laicpms_cu_median", "…"], "regionKey": "patch_id",
              "permutations": 999, "minFinite": 3, "seed": 0 },
  "output": { "kind": "datasource", "name": "collagen_screen", "key": "row",
              "columns": [
                { "field": "sample", "datatype": "text" },
                { "field": "feature", "datatype": "text" },
                { "field": "modality", "datatype": "text" },
                { "field": "rho", "datatype": "double" },
                { "field": "p", "datatype": "double" },
                { "field": "n_finite", "datatype": "integer" },
                { "field": "skip", "datatype": "text" } ] } }
```

Nodes 1 and 2 (both zonal nodes) write the same datasource. The patch table is one datasource
whose columns come from three nodes, joined on `patch_id`. Each column records which node made
it. That is why `output.columns` is per node rather than per datasource. The nodes must agree on
the key, and no column may come from two of them. A zonal node reads one image: the IMC and
LA-ICP-MS images sit on different grids, so they are two nodes, and the screen takes its anchor
from one and its features from the other.

`screen` reads every column it uses through an edge to the node that makes it, and matches rows
across its edges on `patch_id`. Its `rows` input names `collagen_patches` only to follow its
filter, which is valid because its edges reach both producers of the table.

The ST branch is the same shape with different regions:

- the regions are the ST ROI polygons (`{ "kind": "regions", "from": "shapes", … }`);
- its features come from an aggregate-by-region op over the ST spot datasource;
- the screen node takes both blocks, reading features from two datasources through edges to
  their nodes.
  Each block is screened against its own anchor column, which is per patch for one and per ROI
  for the other.

### Charts

| Chart | Datasource | Config |
|---|---|---|
| Patch map (the cells' spatial chart, computed patch layer) | `collagen_patches`, as the layer's table | colour by `imc_collagen_i_median`; image underneath |
| Anchor screen table | `collagen_screen` | `feature`, `modality`, `rho` (bar display, sort by \|value\|, #723), `p` |
| Anchor vs feature scatter | `collagen_patches` | x = `imc_collagen_i_median`; y set by the link below |
| ρ per sample strip | `collagen_screen` | `rho` by `sample`, filtered to the selected feature |

The interactions all use existing links:

- **Clicking a row in the screen table** sets the patch map's colour and the scatter's y to that
  row's `feature`. This is `chart_columnval_link` with `column: "feature"`, `set_color` and
  `set_param`. The values of `feature` name columns of `collagen_patches`, which is what the link
  needs.
- **Brushing patches on the map** filters `collagen_patches` as usual. The screen reads that
  selection through its `patchRows` input. With the default `"snapshot"`, the selection is
  captured when the screen is recomputed, so the provenance panel's "Recompute on the brushed
  patches" is that input re-captured. With `live.filters: "follow"`, the filter generation of
  `collagen_patches` is in the screen's key, so brushing reruns the screen and nothing upstream.
- **Patch size** is a param of `patches`, in its card or in the patch layer's details. With an
  element output, `patches` outputs `kind: "element"` with `table.name: "collagen_patches"`; the
  other nodes are unchanged. Changing it
  to 150 µm does three things:
  - it invalidates all three nodes;
  - it replaces both DataStores (new row counts);
  - it re-initialises the four charts against the new rows.
  `imc_collagen_i_median` still exists at the new size, so the configs stay valid.

### Relations

`collagen_patches` relates to:

- cells, by spatial containment: patch rectangles overlap at half stride, so this is
  many-to-many;
- the image, by its pixel frame.

Showing "the cells in this patch" is an element relation (#555) with a containment kind. It is not
something this design adds. Until relations exist, a patch selection can become a `DomainSourceRef`
(`kind: "selection"` on the patch map), which already drives cross-PCF.

## How this relates to what exists

- **`RowsAsColsQuery`.** Two things change:
  - it becomes one member of the `type`-keyed query registry;
  - its serialised form later moves behind a node ref.

  Its laziness (`initialize()` waits for the link's rows) is the per-node "resolve inputs, then
  compute" step.
- **Cross-PCF** (`src/spatial_stats/`) is a node with a `value` output.
  - Its options map onto the spec as follows:
    - `rMax`, `nBins`, `edgeCorrected` and the region become params;
    - `DomainSourceRef` becomes a `domain` input;
    - the x/y, cell-type and region columns become `column` inputs. The type column is data, so it
      is an input, keyed by its version, not a param.
  - `AnalysisFrame` is a `frame` input whose key is its matrix. Its `provenance` string stays the
    readable record of where the µm scale came from; the key makes changing the scale source
    invalidate the result.
  - The generic compute worker's first op is cross-PCF (`src/computed/workerOps.ts`).
  - The chart builds its node from its config (`crossPcfNodeSpec`); nothing stores the node yet.
    It is the first migration, because it proves the executor on a computation that already
    works.
- **intraspatial's op graph** (`src/gpu/graph/`):
  - the node shape and memo-key rule are borrowed;
  - its execution is used inside GPU ops;
  - it gains nothing MDV-specific.
  - If option B in the dataflow doc happens, nodes would lower to graph nodes one to one.
- **Expression IR (ADR-0007)** gives an `expression` op whose params are the IR's serialised form.
  `log1p(CD8) − log1p(CD4)` is then a computed column like any other. Nothing here waits for the
  IR, and nothing here invents an expression language ahead of it.
- **`support` (ADR-0005)** is the `rows` input. Once MDV's filters are `support` values (the filter
  engine work, #433), a node's row input is a mask or an index of the filter. Its generation
  becomes part of the key only when `live.filters` is `"follow"`.
- **Zod and legacy conversion.** Specs are zod schemas from the start (`computedSpec.ts`).
  Versioning lives in two places, so a spec never needs a hand-written adapter:
  - **`opVersion`** versions an op's output;
  - **the zod schema** versions the spec's shape, with a transform from older shapes, as legacy
    chart conversion is moving to (`legacyCharts.ts`).
- **Gates and spatial annotations.** Editable layers on the spatial chart are **spatial
  annotations**. A user may have several, each for its own purpose. A gate is one manifestation
  of an annotation: its regions turned into row membership on a table. It is not the annotation
  itself. So:
  - an annotation should be an input in its own right, referenced as an element, like `regions`;
  - gate-like membership is then an op over that annotation and a datasource's coordinates;
  - the `{ gate }` form of `rows` and the `gate` kind of `DomainSourceRef` follow today's model.
    They stay valid, but they are one route among several.

  Annotation layers are not all hand-drawn polygons. intraspatial has a magic wand:
  - **The design:** `docs/wand-contours-and-lofted-geometry.md`, and xinaesthete/intraspatial#40.
  - **The region:** pixels whose standardised channel vector is within a tolerance of a picked
    pixel's. The metric is in `src/gpu/spatial/gramTerrain.ts`.
  - **Its uses so far:** wand masks are already cross-PCF domains (xinaesthete/intraspatial#43), and there is a
    distance histogram and area-vs-tolerance curve for choosing the tolerance (xinaesthete/intraspatial#78).

  Mask painting would be another kind of layer. Such a layer has **provenance of its own**: the
  image and channels, the picked point, the metric and the tolerance. That makes it a node like
  any other, with a spatial element as its output.

  The wand is one of several ways to derive a region, each suited to a different purpose:
  - **Raster data:** the wand over image channels.
  - **Transcript density:** gram modes over transcripts, as in intraspatial's `transcriptmodes`
    playground.
  - **Cell topology:** TDA on cells.
  - **Combinations:** regions synthesised from any of the above.

  intraspatial's wand note presents TDA on cells as the wand's likely successor. Here they are
  alternatives, not replacements. Each is an op, and each one's output is an annotation layer. Editing the region by hand afterwards turns it into a stored annotation
  that records what it started from.

  Another manifestation is "compute a new cell segmentation in this area". That is a node whose
  input is the annotation and an image, and whose output is new derived spatial elements (labels
  or shapes) with their tables. `OutputSpec` has no kind for a spatial element yet (see Open
  questions).
- **The dataflow graph's `Value` kinds.** A computed node with a `columns` output is that doc's
  `columns` / `expression` value, and a `datasource` output adds a kind the doc lacked: "a table".
  The `ValueRef` in a chart config is `{ type: "ComputedColumns", node }`.

## First steps

Each step is useful alone:

0. **Release intraspatial 0.4.0 and adopt it in MDV.** Done in #725:
   - `intraspatial` and `@intraspatial/deck` were bumped together;
   - lassos become domains with `fillRule: "evenodd"`.

   The cross-PCF `Array.from` copies were dropped in #727.
1. **Spec schemas, schema versions and the query registry.** Done:
   - `computedSpec.ts` and its test, including the project's computed graph and its checks (#726);
   - every datasource entry may carry a `schemaVersion` (absent means 1). A runtime leaves out
     versions newer than it knows, records a validation finding, and views that use them load
     without them (`dataSourceSchemaVersion.ts`);
   - `deserialiseParam`, `deserialiseValueRecursive` and `deserialiseConfig` dispatch on `type`
     through `fieldQueries.ts`. Its schema is `SerialisedFieldQuerySchema`, a discriminated union
     that `FieldSpecSchema` uses;
   - `RowsAsColsQuery` is its first entry.

   No behaviour changes for current projects. Python does not write `schemaVersion` yet; it need
   not until something writes a version 2 entry.
2. **Cross-PCF as a node.** Done:
   - the generic compute worker (`computeWorker.ts`, dispatching on `workerOps`) and the
     executor (`ComputedNodeRun`, `executor.ts`);
   - the content key (`nodeKey`) and a per-op in-memory LRU (`ResultCache`);
   - stale-while-revalidate, with abort terminating the worker;
   - the frame as a keyed input; domain sources carry a geometry key.

   The cross-PCF chart still evaluates its own node (`useComputedNode`); it has no edges, and is
   not in the project graph yet.
3. **DataStore version and filter-generation counters.** Done, with step 2, since column inputs
   are keyed by version.
4. **Runtime derived datasources**, including replacing a DataStore when the row count changes.
   Done:
   - **The graph runtime** (`ComputedGraphRuntime`, `graphRuntime.ts`): one evaluation per node,
     shared by all its observers; `observe(id)` is ref-counted, starts what the node reaches
     through `node` inputs, and the last release aborts the run in flight. `node` inputs resolve
     from the upstream run (`inputs.ts`), whose key is in the downstream key. A run is `running`
     from the moment an input changes, so downstream waits for it to settle rather than reading a
     result that is about to be superseded. Edits (`addNode`, `setParams`, `replaceNode`, `removeNode`) go
     through `parseComputedGraph` first, so an invalid one throws and changes nothing. Ops are
     found by id in a registry (`opRegistry.ts`); a node whose op this runtime lacks reports
     itself unavailable.
   - **Derived datasources** (`derivedDataSources.ts`): a node with a `datasource` output returns
     a table (`DerivedTable`), which becomes a DataStore registered with ChartManager under the
     datasource's name (`addDerivedDataSource`). A recompute of the same size is written in place
     as a data change, so charts redraw. One of another size **replaces the store**. Results that
     arrive while a replacement is rebuilding charts are dropped except the newest.
   - **Replacing a DataStore** (`dataStoreReplacement.ts`, behind `ChartManager.replaceDataStore`):
     the charts bound to the datasource are read back as config, removed, and added again by
     name, in the same pane and layout. Links from them are set up again; nothing is reported as
     an edit to the view. The datasource's record keeps its pane; its `dataStore` is an
     observable ref, so the menu bar follows it. Filters and selections on the old rows are not
     carried over. ChartManager gains four short methods and two hooks: `_init` awaits
     `computed.prepareView` before deciding which datasources the view can show, and `getState`
     leaves derived datasources out of the columns it saves.
   - **On demand.** A view's derived datasources are computed when the view loads, and those it
     no longer uses stop being followed (their store stays, with its last rows). One that fails
     is left out of the view with its charts, like any missing datasource.
   - **Where the graph is stored**: `computed_graph.json` in the project folder, beside
     `datasources.json`. It is loaded with the project (a missing file is an empty graph) and
     saved with the view: `getState` adds `computed_graph`, and `MDVProject.save_state` writes it
     (`MDVProject.computed_graph`). Editing the graph counts as an unsaved change to the view.
     - Only the nodes are saved; results are recomputed when the project opens (materialising is
       step 7).
     - The server checks only the outer shape (a positive integer `schemaVersion`, nodes with
       unique string ids), before writing anything, so an invalid graph fails the whole save.
       The frontend owns the schema.
     - A graph this runtime could not read (made by a newer MDV, invalid, or unreadable) is not
       sent, so it is not saved over; the server also refuses to replace a graph with one of a
       lower `schemaVersion`. A project that never had a graph gets no file until it has nodes.
     - Older frontends do not send the key, so they leave the file alone. Static exports copy it
       with the rest of the project folder.
     - An older server saves the view but drops the graph without saying so, and on reload its
       layers find no node. So `/save_state` answers `computed_graph_saved: true` when it stored
       one, and the frontend warns when a graph it sent was not acknowledged. To try server
       changes from a worktree, run that worktree's server and point the dev server at it with
       `MDV_FLASK_URL` (the Docker app runs the main checkout's Python).
   - **Several nodes may write one derived datasource**, joined on its `key` (step 5,
     `joinDerivedTable`): the node whose output declares the key column makes the rows, and the
     others return the key column with their own columns, matched by value. The store is written
     once every writer has settled, so it never shows new rows with columns computed for old ones;
     a writer added while the table is bound is followed. A writer other than the base that fails
     leaves its columns empty and the binding reports it. Because the binding waits for every
     writer, a patch table whose stats are added at the same time appears only when the stats are
     in.
5. **`patchGrid` → `zonalStats` → `anchorScreen` as ops.** They need an adapter from SpatialData
   images to intraspatial's `TiledRaster` (one tile cache per source). The worked example then
   runs end to end against SIMBA's numbers, via the parity data intraspatial already checks.

   First slice done: a `patchGrid` op (`ops/patchGrid.ts`, intraspatial's `patchGrid` in the
   compute worker) over one region's cells, with a minimum-cell-count rule. Its footprint is the
   cells' bounding box until rasters can be inputs. "New patch table" in a spatial datasource's
   menu bar creates the node and adds the patch table to the view with a table and a scatter of
   patch centres; "Edit patch grid" on the patch table changes the size, region or cell minimum
   live. Patch sizes are in the frame's unit: on project data whose SpatialData transform leaves
   the unit unstated, that is the store's global units, not µm.

   The patch table's own pane and its toolbar control are interim. The host-layer route (see
   Computed spatial elements and layers) is started:
   - `patchGrid` has an `element` output: its table is a derived datasource as before, and its
     result carries each patch's corners, and its centre tile's, in the analysis frame;
   - "Patch grid…" in a spatial chart's layers panel (under "Computed from the project's data")
     adds the node and a `computed:<node>` host entry for it. It is laid over the chart's own
     cells when they have positions, but any datasource with positions can be chosen, with its
     region matched to the chart's sample by SpatialData file;
   - the entry's details open with the computed table it is annotated by (name, rows, computing
     or failed), then the cells and region, the node's params (size, minimum cells), a colour-by
     column of its table, and tiles or whole patches; its row has a computed-table badge (the
     table icon with Σ, dimmed while computing), the usual opacity slider and a remove button;
   - `useComputedElementLayers` draws it as a deck `PolygonLayer`: it holds the table while the
     layer is in the stack (`ProjectComputed.acquire`, now ref-counted, so the table needs no
     pane), reads the store by name, takes geometry from the result that store holds
     (`DerivedDataSourceBinding.applied`), and draws the rows the table's filters pass.

   Removing a layer removes its node, and what only that node read, once nothing uses them
   (`pruneComputedNodes`, `nodeReferences.ts`). In use means: a layer or computed field naming
   the node in any view (the current one as it is, the others as saved, so a cloned view keeps
   it), a view with a pane for its table, or a node that stays and reads it. If any view cannot
   be read, every node is kept. A table no node writes any more is unregistered, freeing its
   name. Nodes are not swept otherwise: one just made and not yet placed is left alone.

   Duplicating a chart gives its computed layers nodes of their own (`forkComputedLayers`,
   `forkNodes.ts`): the node a layer draws and everything that reads it (statistics, a screen)
   are copied under new ids, writing new tables named as a new grid's are (`cells_patches-3kf9q`),
   and the copy's config names them. A new grid's table, and a fork's, carries a short random part
   (`names.ts`), and the nodes and tables made from it share that part: two people who each add or
   duplicate a grid before either saves make names that differ, so both saves land rather than the
   second being refused for a node or table the other's analysis has. Editing either chart's layer leaves the other's. Cloning a
   view (or saving it as another) does the same for the clone (`forkComputedView`): its layers,
   and its panes of computed tables, are forked, and the panes show the forks' tables. Nodes
   shared on purpose between charts or views may come with richer editable graphs; until then a
   copy is independent.

   Making a patch grid is a **feature preview**: "Patch grid…" in the layers panel and "New patch
   table" in the menu bar are offered only while Settings › Preferences › Feature previews is on,
   and are marked Preview, as is the layer's details panel (`canMakePatchGrid`). As with preview
   chart types, what a saved view already has loads, draws and can be edited either way, and the
   graph is saved whatever the setting.

   Not yet: picking (hover, click to highlight a patch), a legend, renaming the table when its
   source changes, and the in-memory sd.js
   element, upstream. A chart whose frame falls back to `regions.scale` µm and a source in a
   SpatialData coordinate system are not reconciled: both must be in the same frame.

   `zonalStats` and `anchorScreen` are done, as the worked example's nodes 2 and 3:
   - **Image inputs** (`inputs.ts`, `raster/`): an `image` input is keyed by the store's path,
     the coordinate system and the element; which channels and level are read are the node's
     params. `pixelSourceRaster` adapts each channel of the element's pyramid, read through
     zarrextra's `loadOmeZarrMultiscalesFromStore` on the store sd.js memoises (so the viewer's
     chunk cache is shared), to intraspatial's `TiledRaster`: raw values, each tile at its real
     extent, one tile cache per channel, kept together per image (`RasterSources`). Its frame is
     the element's transformation to the region's coordinate system, by the same rule as a
     region's frame, and the zonal op refuses an image whose unit differs from the patches'. No
     published intraspatial module adapts an OME-Zarr pyramid: its playground's
     `spatialDataLoader` normalises values and places images for display. The adapter is generic
     and structural (it imports nothing from zarrextra but a type), so it belongs upstream in
     `intraspatial/datasource`.
   - **`zonalStats`** (`ops/zonalStats.ts`, version 2): one image a node, its channels picked by
     OME label (by index only where a label is missing or repeated), as
     `<image port>_<channel>_<stat>` columns. Patches in the analysis frame become polygons in
     the image's level-0 array space, and `zonalStatsTiled` runs on intraspatial's own device,
     exact quantiles by default, reporting tile progress (`RunContext.progress`, shown in the
     layer panel). A pixel counts where every restriction holds: the **acquired area** (any
     channel non-zero; on by default), a **mask** (a labels element or another image, where any of its
     channels is non-zero; one not on the image's pixels is placed by its transformation and
     sampled at each pixel's centre, `placedMask`), and
     a channel's support channels. intraspatial takes one any-of list of support rasters, so MDV
     combines them into one 0/1 raster per channel (`allOfAnySupport`) when more than one
     applies. `minSupportFraction` leaves a patch's statistics empty under SIMBA's 50 % rule. Its
     table is joined to the patch table. Above level 0 the result is a **coarse preview**, and its
     columns' names say so. Abort passes `RunContext.signal` to `zonalStatsTiled` (since
     intraspatial 0.5.0), which checks it before each block and hands it to the loader, which
     passes it to the pixel source's `getTile`. Coarse levels are placed by their OME-NGFF
     transforms (intraspatial 0.6.0). There is no CPU fallback: the CPU golden needs the whole
     level in memory. A version 1 node (a `raster` input per channel) fails with a message to
     remove it and add it again. An image with several `z` or `t` planes is refused: the adapter reads
     plane 0 of every axis but x, y and c, and choosing planes is a read option still to come.
   - **`anchorScreen`** (`ops/anchorScreen.ts`): intraspatial's CPU screen in the compute worker,
     one row per sample and feature (`row` = `<sample>|<feature>`, with `|` and `\` escaped in
     each). It reads the patch table's columns through edges (version 2): the features from its
     `table` edge's result, the anchor and samples by port, with rows matched on the table's key.
     `rows` selects every row or, for a node that follows filters, those the table's filter
     passes (by key on a derived table). Snapshot selections are not supported yet. A version 1
     screen, which read the columns by name, fails and must be made again.
   - **UI:** the patch layer's details keep a slim strip (`ui/PatchStatsStrip.tsx`,
     `ui/patchStats.ts`) for what makes and connects nodes: add an image's statistics (its first
     channel makes the node; the first colours the layer by its median), pick its mask, and "Show
     screen" with an anchor, the image its features come from and the filter, opening the screen's
     table in the view. Each opens the graph view on the node it made, whose inspector edits the
     params (channels, statistics, resolution, acquired area, minimum support, features,
     shuffles; V4, #818). Removing the patch layer removes the stats and screen nodes that read
     it, unless a view still shows their tables.
   - **Parity on Leap034** (project `Leap034_v2_aoi`, in the browser): on SIMBA's own 387
     collagen-level patches (from `Leap034_patch_regions.csv`), collagen median, Cu and Zn p50 match
     SIMBA's tables within 6e-8 relative (the CSV's rounding) and the acquired fraction exactly, in
     6.7 s at full resolution; with the 50 % tissue rule the screen gives SIMBA's ρ for Cu and Zn
     bit for bit (n = 383). On MDV's own lattice (cells' bounding box, ≥ 50 cells, 50 % acquired)
     the screen gives collagen vs Cu/Zn/Mg ρ −0.52/−0.56/−0.51 (SIMBA −0.51/−0.57/−0.53); at
     150 the chain recomputes in about 10 s from cached tiles, giving −0.38/−0.46/−0.42 (SIMBA
     −0.39/−0.47/−0.42). The remaining difference is the lattice: SIMBA anchors patches to its
     footprint's components.

   Still to do in step 5: the patch grid's footprint as a raster input (`imc_roi_label_map`), with
   the acquired-fraction rule, for SIMBA's exact patches; the ST branch (`regions` inputs from
   shapes, aggregate by region); and, upstream, decoding a multi-channel chunk once for all its
   channels (today each channel decodes the whole chunk).
6. **The provenance panel.**
7. **Materialising to Icechunk**, once ADR-0023's write path exists.

## Open questions

- **What a shared device needs from deck.** The preference is settled, but the specific deck
  limits are not mapped yet. That mapping is needed before shared-device work is scheduled.
- **luma.gl's GPU graph as an execution layer.** Whether `@luma.gl/graph` covers enough of the
  heavy ops to run them, and what adopting it costs on MDV's deck and luma upgrade path. This is
  the same conversation with upstream as the shared device.
- **Multi-node datasources.** The worked example has two nodes writing one datasource; the
  join on key is done (step 5). Whether a derived datasource may also have stored columns,
  such as user annotations of patches, depends on what happens to those annotations when the
  patch size changes and the keys change.
- **Spatial elements as outputs.** The `element` output and its layer are sketched above. Still
  open: labels elements (a segmentation), where derived elements sit in the SpatialData side of
  the project, how they and their tables are related (#555), and how they are materialised:
  presumably as a shapes or labels element in the project's Icechunk store, with the table beside
  it.
- **What sd.js needs for in-memory elements.** Whether `@spatialdata/core` can hold an element
  that no store backs, with an in-memory associated table, and what that means for its loaders
  and picking.
- **Who may edit a shared project's nodes.** Same rules as gates and annotations, presumably.
