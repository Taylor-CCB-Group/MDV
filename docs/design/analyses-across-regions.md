# Analyses that span every region, computed per region

Status: design for review (2026-12-14). Nothing here is decided until the user picks among the
options. Builds on [computed-columns.md](computed-columns.md),
[workspace/datasource-model.md](workspace/datasource-model.md) and the plan in
Taylor-CCB-Group/MDV#796 (map #777).

## Problem

A patch grid is pinned to one region when its layer is made. `addPatchGridNode`
(`src/computed/ui/patchGridLayer.ts`) calls `patchGridNodeSpec` (`src/computed/ops/patchGrid.ts`),
which writes that region into three places:

- the `region` param, with a `regionColumn` input that filters the cells to it;
- the `frame` ref's `region`;
- the element output's `coordinates.region`.

Zonal statistics (V2, #809) reads an `image` ref, `{ kind: "image", region, element }`, which names
the same region a fourth time. If the spatial chart switches to another region, its layer still
draws the old region's grid. The patch table holds one region's patches, so nothing can screen
across samples, even though the anchor screen already runs per sample, with each sample's
permutation stream seeded by the sample's key.

**The direction is decided:** an analysis spans regions, like a cells table with a region column,
and each region is computed only when something needs it. A `_patches` table must not compute
every region's zonal statistics just because it exists.

**Rejected:**
- one chain per region: the graph and the tables multiply, and nothing can screen across samples;
- a node that follows a chart's region: nodes belong to the project, and charts are view state.

## Facts this design rests on

- **Regions come from datasources.** A spatial datasource has `regions.all_regions`, keyed by
  region, each entry with `spatial: { file, coordinate_system }`, and `regions.region_field` for
  the column naming each row's region. `appInputEnv.regionStore` already maps a region key to a
  store and coordinate system.
- **Element names are usually the same in every region, but not always.** With one store per
  sample (Leap20261124, cg_run13_spatial, Casmir) the image names repeat (`laicpmsi_processed` in
  each store). With one store that has a coordinate system per sample (kings_*, the synthetic
  `coordinate_system_N` projects), names carry the sample (`Leap034_imc_cell_shapes`).
- **Patch ids are already unique across regions.** `patch_id` is prefixed with the sample, and the
  patch table has a `sample` column.
- **The patch grid is cheap. Zonal statistics are not.** A patch grid over cells takes
  milliseconds per region in the worker. Zonal statistics take seconds per region at full
  resolution on the GPU (6.7 s for Leap034).
- **In MDV, laziness lives in columns, not rows.** A `DataStore` has a fixed size. A column is
  loaded when a chart asks for it (`loadColumn`, `columnsWithData`), and rows-as-columns subgroups
  are AnnData's `X`, with `var` as lazily loaded columns. Growing a store (`addDataToStore`,
  `data_added`) is marked experimental, and few charts handle it. #815 moves column loading behind
  the chart host (`columns.load` / `columns.ensure`), which is where a pull would arrive.
- **The shared model leaves the node container open.** intraspatial ADR-0026 (0.9.0) defines the op
  descriptor but leaves "the serialised node container (`{ id, op, opVersion, params, inputs }`)"
  to its next increment. Host refs are opaque to intraspatial.

## Q1. What a node's spec looks like when it runs per region

### Where "per region" is written

| | Shape | For | Against |
|---|---|---|---|
| **A. A `partition` slot on the node** (recommended) | `partition: { kind: "regions", datasource: "imc_cells", only?: string[] }` | One place, explicit, easy to diff. The value is a kind-tagged host ref like the inputs, so intraspatial sees only "run per partition value". `only` lets an analysis cover some samples, and migration uses it (below). | Changes the node container, so it has to be proposed upstream as part of the container increment ADR-0026 leaves open. |
| B. A partition input port | `inputs.over: { kind: "regions", datasource }`, plus the rule "a node with this input runs per member" | No change to the container. | Hides how the node runs inside one input. The descriptor would need a port kind meaning "fan out", which is the same upstream request under another name. |
| C. Implicit, from inputs | Every region-aware ref without a `region` is resolved per region | Nothing new to store. | Ambiguous: a spec doesn't say whether it runs per region or pooled. Pooling is meaningless for spatial inputs, whose coordinates are per region. |
| D. A template token | `region: "$region"` in each ref | Easy to read. | String templating inside host refs, repeated in every ref. |

**Recommendation: A.** Every node that runs per region says so. The graph check requires a node's
`node` edges to come from nodes with the same partition. The one exception is a node with no
partition, which **gathers**: it reads every region of its upstream (a pooled screen, or a
summary across samples), so pulling it pulls every region.

### Region-dependent host refs

Refs drop `region`, which now comes from the partition:

- **`frame`**: `{ kind: "frame", datasource }` resolves to the frame of the region being run.
- **`image`**: `{ kind: "image", element }` resolves in the region's store and coordinate system.
  A `region` on the ref stays allowed and means a **fixed** region, such as a reference image read
  by every region's run.
- **`column` / `columns`**: on the partition's datasource, they resolve to the region's rows
  (where `region_field` equals the region). Patch grid's `regionColumn` input and `region` param go
  away.
- **Element output**: `coordinates.region` goes away. The geometry of each region's run is in that
  region's frame.
- **Element names that differ by region** (the kings_* layout): **recommended, use the exact name
  now.** A region without that element fails on its own, and its rows' values stay empty with the
  error shown. If a project needs it, a per-region override (`element: "imc", byRegion: { R: "R_imc" }`)
  can be added later without changing anything stored. Matching by role (channel↔`var`, #555) is
  out of scope here.

### What an op's `run` receives

**Recommended:** the same `ResolvedInputs`, for one region, plus `ctx.region`.

- An op stays unaware of other regions. Fanning out is the runtime's job, so an intraspatial
  runtime could later do the same.
- A `node` edge resolves to the upstream node's result for the same region.
- A gathering node receives its upstream's per-region results in region order.
- **Patch grid** changes its run, since it no longer filters by region itself: version 2.
- **Zonal statistics** does not change: it reads one region's quads and one region's image.
  Results are the same, so there's no version bump.
- **Anchor screen** is already per sample. Partitioned, each region's run screens one sample.

**Whether an op may be partitioned** (one region's result depends only on that region's inputs)
is a property of the op. For now it goes on MDV's host runtime part (`perRegion: true`), not in a
descriptor type, per `src/computed/AGENTS.md`. It's raised upstream for the descriptor.

### Migrating single-region nodes

A load transform, in the zod-transform pattern that `legacyCharts.ts` is moving to, run when the
graph (or, after S2, each analysis) is read. The graph `schemaVersion` goes to 2, so older runtimes
report "made by a newer MDV" rather than failing on an unknown field:

- **A patch grid** with `region: R` becomes `partition: { kind: "regions", datasource: cells,
  only: [R] }`. It drops `regionColumn`, the `region` param and the `region` on its frame and
  coordinates. Its results are unchanged, and the user can widen `only` to every region.
- **A zonal node** whose `regions` edge leads to that grid takes the same partition. An `image` ref
  whose `region` is R drops it. One whose region differs keeps it, as a fixed region.
- **An anchor screen** on that grid takes the same partition.
- Only preview users have these graphs, and #777 puts migration out of scope. So the transform is
  a courtesy: nodes it can't map fail with today's "remove it and add it again".

## Q2. What pulls a region, and the unit of pull and of cache

**The unit of pull is (node, region).** `runtime.observe(id, region)` is counted per pair. Pulling
a node for region R pulls its upstream for R, or every region for a gathering node.

What pulls what:

| Who | Pulls |
|---|---|
| A spatial chart showing region R with a computed layer | R's geometry (the row-making node) and, for colour, R's chunk of the column it colours by, so only the node that writes that column |
| A table, histogram or scatter on the derived table | Every region's chunk of each column it shows, and only those columns |
| A filter on the table's region column | Narrows the above to the regions that pass. The region column needs no compute, because its values come from the partition |
| A gathering node (pooled screen, summary across samples) | Every region of its upstream |
| A partitioned anchor screen pulled for R | Patches for R and the zonal columns it reads, for R |

**The unit of run, result and cache is also (node, region).** A region's key is op, version,
params and that region's input keys. So:

- a param edit makes every region stale, but only the pulled ones recompute;
- a new sample added to the project computes only that sample;
- switching a chart from R1 to R2 and back costs nothing (the per-op LRU, whose entry count must
  grow with regions).

Where something needs one key for the node (provenance, a whole-table materialisation), it is the
digest of the per-region keys in region order.

A region that fails reports on its own. Its rows' values stay empty, and the layer or table shows
which regions failed and why.

## Q3. What a partly computed table is to `DataStore`

| | What changes | Rows, filters, highlights | Cost |
|---|---|---|---|
| **A. Fixed rows, lazy columns by region chunk ("like `X`")** (recommended) | The row-making node runs for every region whenever the table is held, which is cheap for a patch grid over cells. Rows are ordered by region, so each region is a contiguous row range: a chunk along the rows. The expensive writers (zonal statistics) fill **their columns' chunks** when pulled. Until then, a chunk holds missing values. | Size is fixed, so row indices, filters and keyed highlights work as today. The store is replaced only when the rows change (patch size), as today. | `DataStore` gains **partly loaded columns**: per column, which chunks are filled, and a `data_changed` per chunk. Charts treat missing values as they do NaN today, and show a "computing R" status. Column requests through the host (#815) become the pull. |
| B. Grow as regions arrive | Append each pulled region's rows (`addDataToStore`) | Rows depend on pull order, and a recompute of a region in the middle isn't an append. Most charts don't handle `data_added`. | Builds on experimental code, and every chart has to handle growth. |
| C. One store per region behind one name | `collagen_patches@R` | A chart over all regions needs a union, which is the problem again. | Multiplies datasources, close to the rejected one-chain-per-region. |
| D. Placeholder rows with counts guessed in advance | — | Wrong until computed. | No source for the counts. |
| E. Region as `var` (wide) | One column per region, `rho|Leap034`, loaded like rows-as-columns | For outputs whose rows don't depend on region (screen features, histogram bins). Loses "filter by region column". | Useful as a view of the screen. Not a general answer. |

**Recommendation: A.** It turns the question around: rows are what you can declare cheaply, and
values are what you pull. Where row counts come from before a region's values are computed:

- **Declared from params and the partition**, with no compute: the anchor screen (sample ×
  feature), or a per-region histogram (region × bin). This is the row-set equivalent of "outputs
  declared before running".
- **Computed for every region, because it's cheap**: a patch grid over cells.
- **Open:** a row-making node that isn't cheap, such as a patch grid with a raster footprint, a
  segmentation or wand regions. Either its rows appear per region when pulled, growing at chunk
  boundaries (B, limited to these), or a cheap first pass gives the rows. Nothing needs this until
  SIMBA's raster footprint lands.

Consequences:

- **Opening a view is faster.** `prepareView` waits for rows, not for zonal statistics. That
  answers part of datasource-model.md's "slow derived table holds up the whole view".
- **Finer than today's binding.** `DerivedDataSourceBinding` now waits for every writer before
  showing anything. Under A, colouring by `n_cells` needs only the patch grid, and colouring by a
  zonal median needs only that zonal node, for the regions on screen.
- **Join by key stays.** Each writer's chunk is matched to the base's rows on `patch_id`, which
  is already unique across regions.

## Q4. Per-unit storage (S1, S2) and the graph shared with intraspatial

- **Analyses (S2, #811/#813) don't change.** Partitioning is per node and doesn't change which
  nodes connect. An analysis's schema version goes up with the graph's, and the transform in Q1
  runs per analysis when it is read. S2 already leaves an analysis with a newer version alone.
- **Materialising later (step 7) is per chunk.** A derived table written to Icechunk has
  region-contiguous rows, chunked by region, with each region's key in the attributes
  (`mdv.computed.keys: { R: key }`). A stale region is recomputed and rewritten on its own, and
  adding a sample adds a chunk. Chunks along rows are how zarr and Icechunk store things anyway.
- **intraspatial (ADR-0026, port groups #98).** Asks for the node-container increment:
  - an optional `partition` slot whose value is a host ref (opaque, host-defined);
  - the rule "evaluate once per partition value, keyed per value";
  - a descriptor flag saying an op's results are separable by partition.

  Port groups are unaffected. A group's members are per node, not per region. MDV writes nothing
  in the descriptor ahead of this. Until then, `perRegion` lives on the host runtime part.
- **Host refs stay free of node ids**, and now free of regions too: they read like templates
  resolved per region.

## Q5. Sequencing against the open stack

The open stack is #809 (V2), #807 (S1), #813 (S2) and #816 (V3), plus D1 (#817) and V4 (#818) in
progress.

**Finding: nothing in V2's stored shapes has to change before it merges.**

- Everything above is **additive**: a new `partition` slot, and `region` on refs becoming
  optional, which accepts a superset of what is stored now.
- What it **removes** (the patch grid's `region` param and `regionColumn` input,
  `coordinates.region`) goes through the version-2 load transform, which maps V2's shapes exactly
  (Q1).
- So landing this first would only reorder the work, not save a migration. The rebase ripple the
  user was willing to accept isn't needed.

What each open PR meets later:

| PR | Effect |
|---|---|
| #809 V2 | Merges as it is. The image port name comes from the element name, which is the same in every region in the common layout, so column names stay the same across regions. |
| #807 S1 | None (proxy and ADR). |
| #813 S2 | Merges as it is. The partitioning increment bumps the analysis schema version and registers the transform in S2's per-kind store. |
| #816 V3 | Merges as it is. Later its Sources column shows "per region of imc_cells (2)", or "only Leap034", instead of a region per ref. |
| #818 V4 | The patch grid's `region` param (tagged `wiring`) disappears. Editing `only` becomes an inspector control. |
| #817 D1 | None. The `perRegion` flag stays on the host runtime until the upstream descriptor has one. |

**Proposed increments** (each to `/to-spec` once chosen):

1. **R1. Per-region runs.** The `partition` slot, `observe(id, region)`, per-region keys and cache,
   graph schema version 2 with the transform, patch grid version 2, and zonal and screen
   partitioned. The layer pulls its chart's region, so switching regions works. Until R2, a table
   pulls every region and is shown when they're all in.
2. **R2. Partly loaded columns** (Q3 A). A per-chunk filled state in `DataStore`, pulls through the
   host's column loading (#815), and a per-region status on layers and tables.
3. **R3. Gathering nodes and `only` editing.** A pooled screen across samples, and choosing samples
   in the inspector.
4. **Upstream:** the partition slot and the separable-op flag, proposed on intraspatial for the
   node-container increment.

R1 can follow V2 directly. It touches the runtime and the ops, not S1's or S2's files, apart from
registering a transform.

## Open questions

- **Expensive row-makers** (Q3): grow at chunk boundaries, or a cheap first pass?
- **Per-region element names** (Q1): is the exact name enough for the projects we have now? The
  kings_* projects would need `byRegion`.
- **Which datasource defines the regions** when an analysis reads several, such as IMC cells and
  ST spots for one sample. Probably the partition names one datasource, and others are matched by
  SpatialData file, as `matchingRegion` does now. It needs a real two-modality case to settle.
- **What a table shows for regions not yet computed** (Q3 A): empty cells with a status per
  region, or rows dimmed. This is best settled with a prototype.
- **Glossary.** If A is chosen, **Partition** (or "per region") and **Gather** join
  `GLOSSARY.md`'s computed-graph terms.
