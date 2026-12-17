# Analyses that span every region, computed per region

Status: design (2026-12-14). Confirmed so far: the decisions below. The first slice of R1 (patch
grids per sample, drawn in grid cells and the single view) is built in #820; see
[The R1 grid slice as built](#the-r1-grid-slice-as-built-820). The rest are recommendations until a
prototype or a spec settles them. Builds on [computed-columns.md](computed-columns.md),
[workspace/datasource-model.md](workspace/datasource-model.md) and the plan in
Taylor-CCB-Group/MDV#796 (map #777).

## Decisions (confirmed 2026-12-14)

1. **Partition by sample, not by a datasource's region key.** A sample is a SpatialData store plus
   coordinate system: where images and frames are found, and what IMC cells, ST spots and
   LA-ICP-MS share (their region keys differ, as in `Leap034.zarr_imc_cell_shapes` and
   `Leap034.zarr_st_day_a_roi_label_map`). Each datasource's region is matched to its sample by
   file and coordinate system, as `matchingRegion` does now. A node says
   `partition: { kind: "samples", datasource, only?: … }`. Until the samples table exists
   (decision 2), `datasource` names whose regions are the samples, and each of its regions is one
   sample. A project whose samples aren't spatial (cg_run13,
   adenoma: a sample column) partitions by that column's values, as a second kind. Below, "region"
   in the runtime's terms means this sample.
2. **The samples table is a host datasource, not a computed node.** It comes from the project's
   sample metadata through `ProjectData` (the `spatial` origin), and nodes refer to it only by host
   ref. A node edge from every analysis to one shared node would join every analysis into one
   connected component and undo S2's storage per analysis. Per-analysis status is a view over it.
3. **The paper's long tables have fixed rows: every sample × feature.** They're declared from
   params and the sample list, so they need no compute (120 × 50 is 6k rows, 30k × 50 is 1.5M).
   Values fill in as samples are pulled. Picking in the samples table filters the long table
   through a link and never rebuilds it. The samples-as-`var` matrix and the long table read the
   same per-sample results.
4. **Nothing pulls beyond what is on screen or picked without asking.** The budget counts
   **everything a view pulls**, not each puller: six spatial charts each on one sample, or a region
   selector's grid with a computed layer in every cell, would otherwise compute everything without
   asking. The prototypes settled its form (user, 2026-12-14):
   - it is an **estimate of time**, not a count of samples: about 10 s for the samples in view,
     estimated from each node's samples so far, at the number of samples a view computes at once.
     A patch grid at a few hundred ms per sample never asks; zonal statistics at seconds will;
   - a **go-ahead holds** for the view and those params while the view scrolls, and a param edit
     asks again;
   - samples already computed for the current params cost nothing and are pulled at once.

**Picking is the region selector's** (user, 2026-12-14). "Picked" in decisions 3 and 4 is the
region selector chart's `selected_regions` (docs/design/region-selector.md): already a filter on
the region column, applied with `filterCategories`, and saved with the view. There is no second
picking UI. The samples table and the selector are one pick (the prototype writes the selector
from the samples table). For filtering by sample metadata (group, lesion status), the stored
samples table filters the region column the same way. The region selector doc's "later" (picked
regions as a `categories(region_field)` value that charts bind to) is where scope as a selection
(R4) goes. Like the samples table, it has to be a host ref, not a node that every analysis
reads (decision 2).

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
| **A. A `partition` slot on the node** (chosen) | `partition: { kind: "samples", only?: string[] }` (decision 1) | One place, explicit, easy to diff. The value is a kind-tagged host ref like the inputs, so intraspatial sees only "run per partition value". `only` lets an analysis cover some samples, and migration uses it (below). At scale it becomes a selection on the samples table (Q3). | Changes the node container, so it has to be proposed upstream as part of the container increment ADR-0026 leaves open. |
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

**Recommended:** the same `ResolvedInputs`, for one region, plus the sample (`ctx.sample`).

- An op stays unaware of other regions. Fanning out is the runtime's job, so an intraspatial
  runtime could later do the same.
- A `node` edge resolves to the upstream node's result for the same region.
- A gathering node receives its upstream's per-region results in region order.
- **Patch grid** changes its run, since it no longer filters by region itself: version 2.
- **Zonal statistics** does not change: it reads one region's quads and one region's image.
  Results are the same, so there's no version bump.
- **Anchor screen** is already per sample. Partitioned, each region's run screens one sample.

**Whether an op may be partitioned** (one region's result depends only on that region's inputs)
is a property of the op. For now it goes on MDV's host runtime part (`perSample: true` on
`ComputedOp`), not in a descriptor type, per `src/computed/AGENTS.md`. It's raised upstream for
the descriptor.

### Migrating single-region nodes

A load transform, in the zod-transform pattern that `legacyCharts.ts` is moving to, run when the
graph (or, after S2, each analysis) is read. The graph `schemaVersion` goes to 2, so older runtimes
report "made by a newer MDV" rather than failing on an unknown field:

- **A patch grid** with `region: R` becomes `partition: { kind: "samples", only: [the sample of
  R] }`. It drops `regionColumn`, the `region` param and the `region` on its frame and
  coordinates. Its results are unchanged, and the user can widen `only` to every region.
- **A zonal node** whose `regions` edge leads to that grid takes the same partition. An `image` ref
  whose `region` is R drops it. One whose region differs keeps it, as a fixed region.
- **An anchor screen** on that grid takes the same partition.
- Only preview users have these graphs, and #777 puts migration out of scope. So the transform is
  a courtesy: nodes it can't map fail with today's "remove it and add it again".

As built in #820: a grid with a `regionColumn` input and a `region` param gets
`only: [region]`, and drops the frame's and coordinates' region where they name the same region.
Nodes downstream take their upstream's partition, in evaluation order. A grid with a frame region
but no `regionColumn` stays unpartitioned, with its fixed frame; editing it keeps the frame. Zonal
image refs are not rewritten: image refs only arrived with #809, and R1b makes new ones per
sample (below).

## Q2. What pulls a region, and the unit of pull and of cache

**The unit of pull is (node, region).** `runtime.observe(id, region)` is counted per pair. Pulling
a node for region R pulls its upstream for R, or every region for a gathering node.

What pulls what:

| Who | Pulls |
|---|---|
| A spatial chart showing region R with a computed layer | R's geometry (the row-making node) and, for colour, R's chunk of the column it colours by, so only the node that writes that column |
| A grid by region with a computed layer | The same, for each cell **in view**, once the grid knows which cells are in view (built in #820) |
| A table, histogram or scatter on a long table (Q3 A) | Each in-scope region's chunk of each column it shows, and only those columns. In scope: every region, narrowed by the samples table |
| A chart on a regions-as-`var` table (Q3 B) | The regions whose columns it shows: those picked in the samples table |
| A filter on a long table's region column | Narrows its pulls to the regions that pass. The region column needs no compute, because its values come from the partition |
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

Decision 4 applies to every row above: what a view pulls, past its budget of uncached samples,
asks first, with an estimate.

A region that fails reports on its own. Its rows' values stay empty, and the layer or table shows
which regions failed and why.

## Q3. What a partly computed result is to MDV's tables

**The unit that's computed and cached is one region's result** (Q2). Tables are views over those
results, so the question is which views, and what each shows before every region is in. Outputs
come in two shapes, and they want different answers.

- **Region-level outputs:** one value per region for each stat or feature. Examples are the anchor
  screen's ρ and p for each sample, and per-region summaries (median collagen over a region's
  patches, number of patches). Their rows (features, stats) don't depend on the region.
- **Within-region outputs:** rows that belong to one region, such as patches or cells. The patch
  table is one, and so are per-cell derived columns.

### The samples table (decision 2)

Both views need the samples to be a table of their own: one row per sample (decision 1). It is a
**host datasource** from the project's sample metadata (`regions.all_regions` of every spatial
datasource, matched by store and coordinate system), so it needs no compute, and it is not a node
(decision 2). Where the project
has a stored per-sample table (adenoma's `stats` keyed by `sampleID`), it joins to it for sample
metadata such as condition or patient. It also carries a status column for each analysis:
computed, computing, failed or not pulled. It is the partition made visible:

- picking, filtering or highlighting regions there is how a user chooses which regions a view
  covers, as genes are chosen for rows-as-columns now;
- at scale, Q1's `only` becomes a selection on it (a `rows` ref, by gate) instead of a list. A list
  stays for the small case and for migration.

### Options

| | What it is | Rows, filters, highlights | Cost |
|---|---|---|---|
| **A. Long table, fixed rows, lazy column chunks** | Rows are known for every region in scope before anything expensive runs: declared from params and the partition (the screen's sample × feature), or cheap (a patch grid over cells, ms per region). Rows are ordered by region, so a region is a contiguous row range, a chunk. Expensive writers (zonal statistics) fill **their columns' chunks** when pulled. Until then, a chunk holds missing values. | Size is fixed, so row indices, filters and keyed highlights work as today. The store is replaced only when the rows change (patch size). | `DataStore` gains **partly loaded columns**: per column, which chunks are filled, and a `data_changed` per chunk. Column requests through the host (#815) become the pull. |
| **B. Samples as `var`** (the user's idea) | A table whose rows are the stats or features, with a rows-as-columns link to the samples table. Each region is a column per subgroup (`rho|Leap034|i`, `p|Leap034|i`). Picking regions in the samples table exposes their columns (`observableFields` already follows the linked table's filter and highlight). Loading a column pulls that region's run. | Rows are fixed and declared. Filtering by region is done in the samples table, which is where it belongs here. | A derived table's column loader is the graph: `loadColumn` on `rho|R|i` pulls R. Existing rows-as-columns pickers, heatmaps and dot plots work on it. |
| C. Grow as regions arrive | Append each pulled region's rows (`addDataToStore`) | Rows depend on pull order, and a recompute of a region in the middle isn't an append. Most charts don't handle `data_added`. | Builds on experimental code, and every chart has to handle growth. |
| D. One store per region behind one name | `collagen_patches@R` | A chart over all regions needs a union, which is the problem again. | Multiplies datasources, close to the rejected one-chain-per-region. |
| E. Placeholder rows with counts guessed in advance | — | Wrong until computed. | No source for the counts. |

**Recommendation: B for region-level outputs, A for within-region outputs. Both read the same
per-region results and are scoped by the same samples table.**

- **B scales the way genes do.** Nothing computes until regions are picked, so 30k regions is like
  30k genes, and a heatmap of ρ (features × the picked samples) is an existing chart.
- **The paper's tables are a long view of B's results.** "sample, feature, modality, ρ, p", one row
  per picked region × feature, has rows declared from params and the picked regions, so it is
  A over region-level outputs. Melting B's columns gives those rows. Both views exist because both
  are useful: the matrix to compare samples, the long table to sort, filter and report.
- **A stays for patches and cells**, whose rows can't be shared across regions. "In scope" means
  every region today. At a scale where making rows for every region costs too much, it means the
  regions picked in the samples table (see Scale).
- **Open: a row-making node that isn't cheap**, such as a patch grid with a raster footprint, a
  segmentation or wand regions. Either its rows appear per region when pulled, growing at chunk
  boundaries (C, limited to these), or a cheap first pass gives the rows. Nothing needs this until
  SIMBA's raster footprint lands.

Consequences:

- **Opening a view is faster.** `prepareView` waits for rows, not for zonal statistics. That
  answers part of datasource-model.md's "slow derived table holds up the whole view".
- **Finer than today's binding.** `DerivedDataSourceBinding` now waits for every writer before
  showing anything. Under A, colouring by `n_cells` needs only the patch grid, and colouring by a
  zonal median needs only that zonal node, for the regions on screen.
- **Join by key stays.** Each writer's chunk is matched to the base's rows on `patch_id`, which
  is already unique across regions.

## Beyond two dimensions

A stat isn't one column. Zonal statistics give several summaries per channel (median, IQR, mean,
min, max, support fraction), and the screen gives ρ, p and n per feature. So per-region results are
really n-dimensional:

| Output | Its axes |
|---|---|
| Zonal statistics, one region | patch × channel × summary |
| Zonal statistics, summarised per region | region × channel × summary |
| Anchor screen | region × feature × {ρ, p, n} |

MDV's tables are two-dimensional, so today the extra axes are flattened:

- **into column names**: `<port>_<channel>_<stat>` is a patch × channel × summary array with its
  index written as a string;
- **into subgroups**: the regions-as-`var` view (Q3 B) would have one rows-as-columns subgroup per
  summary (`median|R|i`, `iqr|R|i`), so the subgroup stands in for the third axis, as AnnData's
  layers do for `X`.

**Proper `ndarray` support is later work.** It would mean:
- an output kind with named dimensions and labelled coordinates, like xarray;
- tables that are two-dimensional views of it: a melt (the paper's long table), two axes picked as
  rows and columns, and the rest as subgroups or filters.

It touches ADR-0024's column types, the `value` output (cross-PCF is already a tensor),
intraspatial's port kinds, and storage, where zarr arrays are n-dimensional and would be chunked
along the region axis (Q4).

**For now (recommended):** keep the flattening, but do it **in one place**. Each op says what axes
its result has, for each region (`deriveOutputs`, D2, is where this goes upstream). Column names,
subgroups and the long table's columns are produced from that by a single MDV function. Then:
- the region axis stays the chunking axis everywhere;
- views don't each parse `<port>_<channel>_<stat>` strings;
- an `ndarray` output later replaces one function rather than the views.

## Scale

The project this is for will have more than 100 samples. In the long term, collections reach tens
of thousands of slides (the 30k-slide TCGA viewer on Icechunk). That isn't for now, but the shapes
chosen now shouldn't rule it out.

**At 100+ regions (this project's data):**

- **Making rows for every region is fine.** 100 patch grids at a few ms each.
- **Pulling every region's zonal statistics isn't.** At ~7 s per region at full resolution, a
  table that silently pulled every region would mean more than ten minutes of GPU. So:
  - a view pulls only regions in its scope (B's picked columns; A's chunks, narrowed by the regions
    table);
  - a pull above a threshold, or a gathering node over many regions, asks first, with an estimate;
  - **a coarse preview first, then refine:** every region in scope at a coarse level quickly, each
    marked provisional, then full resolution for the regions on screen.
- **The status is summarised, not one chip per region:** "84 of 120 computed, 2 failed", with the
  detail in the samples table's status column.
- **Caches are budgeted by bytes, not entry count.** The per-op LRU's 64 entries would hold less
  than one table's regions.
- **Materialising comes sooner.** 100+ regions of full-resolution statistics shouldn't be
  recomputed every time the project opens. Step 7's per-region chunks in Icechunk (Q4) matter for
  this project, not just in principle.

**Shapes that keep tens of thousands open:**

- per-region keys and per-region chunks in storage;
- the region set as a table, chosen by selection (B and the samples table), not a JSON list;
- no step that has to enumerate every region for each pull, for each node or when the project
  opens. Under A, making rows for every region is the one such step, so at that scale A's scope
  becomes the picked regions;
- a gathering node over every region is a batch job then, not a pull. Out of scope here.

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
  in the descriptor ahead of this. Until then, `perSample` lives on the host runtime part.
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
| #817 D1 | None. The `perSample` flag stays on the host runtime until the upstream descriptor has one. |

**Proposed increments** (each to `/to-spec` once chosen):

1. **R1. Per-region runs and the samples table.** Its grid slice is #820; the rest is R1b (see
   [the slice as built](#the-r1-grid-slice-as-built-820)). The `partition` slot, `observe(id, region)`,
   per-region keys and a cache budgeted by bytes, graph schema version 2 with the transform, patch
   grid version 2, and zonal and screen partitioned. A declared samples table with a status column.
   The layer pulls its chart's region, so switching regions works. Until R2 and R3, a table pulls
   every region in scope, asks first above a threshold, and appears when they're all in.
2. **R2. Region-level outputs as regions-as-`var`** (Q3 B). The anchor screen's ρ, p and n as
   subgroups linked rows-as-columns to the samples table, the graph as their column loader, and the
   paper's long screen table as a view over the picked regions. This is the first thing the 100+
   sample project needs: screening across samples.
3. **R3. Partly loaded columns** (Q3 A). A per-chunk filled state in `DataStore`, pulls through the
   host's column loading (#815), and a coarse preview first, then refine, across regions.
4. **R4. Gathering nodes and scope as a selection.** A pooled screen across samples (asking first
   over many regions), and `only` as a gate on the samples table.
5. **Upstream:** the partition slot and the separable-op flag, proposed on intraspatial for the
   node-container increment.

R1 can follow V2 directly. It touches the runtime and the ops, not S1's or S2's files, apart from
registering a transform.

## Prototype findings (2026-12-14)

Throwaway prototype on `prototype/analyses-across-regions` (`src/react/prototypes/samplesAnalysis`,
`?samples=A|B|C`). It ran on Casmir (7 Xenium slides) and on cg_spatial_qc (96 IMC samples, with a
stored `samples` table). For each sample it runs a real patch screen over gene or marker means, with
a simulated zonal cost.

- **Samples as `var` and the long table both work at 7 samples.** At 96 samples, a matrix 96 columns
  wide can't be read, and one filter chip per sample swamps the panel. Picking has to come from the
  region selector and the samples table's metadata, not from lists of samples.
- **C (spatial first, with a summary across samples) reads most like the paper:** median ρ, and in
  how many samples p < 0.05, as "k of N samples in". It wants splitting by a samples-table column
  (lesioned or not).
- **The budget is per view** (decision 4, amended above).
- **Re-sorting as samples land makes the long table jump.** Mark new results rather than re-sort
  live.
- **On a param edit, values vanished instead of showing stale** until recomputed. The real version
  keeps stale-while-revalidate per sample.
- **Two charts on one sample share one pull**, as designed.
- **Grid cells don't draw computed layers** (found on cg). A grid by region is the natural way to
  see a per-sample layer across samples, and a region selector turns one into a pick of samples.
  But `SpatialRegionGrid` gives each cell only the render stack's SpatialData layers and the points
  ("without the MDV overlays"), so a `computed:` host entry reaches no cell, and the layer vanishes
  as soon as a chart becomes a grid. A first fix gave cells the computed layers whose output named
  their region, which kept region a fixed input. #820 replaces it: each cell pulls (node, its
  sample) from one region-free node.
- **Frames and images can disagree on units** (found on cg). Its SpatialData stores state no unit.
  The cells' frame takes µm from the datasource's `regions.scale` fallback (0.325 µm per pixel),
  but an image input has no such fallback and stays in unitless "global units". Zonal statistics
  then refuse the mismatch ("The regions are in µm, but morphology is in global units"), and every
  patch's value is empty. A per-sample run hits this on every sample at once, so where a region's
  physical scale comes from has to be one rule for every input that reads the region: the frame,
  images and rasters alike. (0.325 µm is cg's real pixel size: the fallback is right, the image
  just never got it.) A fix stacked on #809 (not yet a PR) reads an image whose system states no
  unit in the unit of its region's frame, since the viewer draws both in that system. Not reachable today, but the same question: a frame made µm by the
  cross-PCF chart's `micrometresPerUnit` setting, if a node ever read an image with one.

### Region-free grid (2026-12-14)

`?regionfree` on the prototype branch (`src/react/prototypes/regionFreeGrid`): one patch grid
template with no region, drawn as one render-stack entry in a grid by region. Each cell in view
pulls (template, its region) from a private runtime, which stands in for the partition slot. Run
on cg (96 samples):

- **It works as the design says.** One entry and one set of params, and each cell shows its own
  sample. A region is computed on its first pull (0.1–0.4 s per sample for a patch grid) and
  costs nothing after: scrolling back redrew six samples with no runs. Picks in the region selector
  narrow the grid, so they narrow the pulls too, with no other picking UI.
- **"In view" starts as every cell.** The grid's visible cells are all of them until its
  IntersectionObserver reports, and in a background tab it never does: the first pull asked for
  all 96. Pulls must wait for settled visibility, and the budget is the backstop that caught it.
- **A fixed count asks on almost every scroll.** At two columns, each scroll brings about four new
  samples, more than a limit of three. The budget should be an estimate of time per op (a patch
  grid at a few hundred ms per sample needn't ask; zonal statistics at seconds should), and a "go
  ahead" should hold for the view and its params while the user scrolls, not for one batch.
- **A param edit asks, then keeps old results on screen** dimmed and outlined until each sample
  recomputes. Only the samples in view recompute; the rest do when pulled.
- **One colour scale across the cells in view shifts as cells arrive,** as the long table's
  re-sort did. A layer across samples needs a colour domain that doesn't follow what's in view: a
  fixed one, or one from every computed sample. #820 uses every computed sample, eased as it
  widens.

## The R1 grid slice as built (#820)

The user's choices for the first usable slice (2026-12-14): **a grid slice off main**, with zonal
statistics, the anchor screen and the samples table after #809; **a budget of estimated time with
a sticky go-ahead**; **a colour scale over every computed sample**; and **a table of the samples
computed so far**.

**Spec and runtime**

- `partition: { kind: "samples", datasource, only? }` on `ComputedNodeSpec`, graph
  `schemaVersion` 2, with the v1 transform (Q1, as built).
- The graph check: `node` edges join nodes with the same partition, and the writers of one table
  have the same partition. Gathering nodes (R4) are refused for now.
- `observe(id, sample)` is counted per (node, sample), and a sample's run observes its upstream for
  the same sample. A partitioned run needs a sample, inside `only`, and an op with `perSample`.
- A sample's key is the node's key with the sample in it, so each sample is cached apart.
- Inputs in a sample's run: a `frame` with no region is the sample's frame; `column` / `columns`
  on the partition's datasource are the sample's rows (membership cached per region column, at its
  version). A `rows` input on the partition's datasource is refused per sample for now.
- `estimateMs(id)` is the mean time of a node's samples so far.

**Ops.** The patch grid is version 2: no `region` param or `regionColumn`, the frame and
coordinates without a region. Zonal statistics and the anchor screen are `perSample`. In this
slice, patch statistics covered **only the sample whose images they read** (`only: [S]`); R1b
(below) lifts that.

**The partitioned table** (interim, until R3's fixed rows)

- It holds the samples computed so far, stacked in sample order. Views pull samples (below), and
  the table follows their results.
- Each sample's offset and size in the store are kept with the store they index. A new sample
  changes the size, so the store is replaced and its charts rebuilt before the offsets update;
  layers read the store the offsets were made for, so no cell draws another sample's rows.
- After an edit, a sample nobody pulls keeps its old rows, marked out of date, as does one still
  recomputing. A sample is current only when every writer covering it is.

**What pulls**

| Who | Pulls |
|---|---|
| A single view with a computed layer | its region's sample |
| A grid by region with a computed layer | each cell's sample, once the grid knows which cells are in view (not before its IntersectionObserver reports, so a background tab pulls nothing) |
| A view that uses the table (a table, scatter or other chart on it) | every sample in scope: the base node's `only`, else every region of its partition's datasource (#840), after what the charts above show |
| The patch grid dialog | the sample it shows, while open, outside the view's budget |
| A hidden layer, or one in a hidden group | nothing |

Every row but the dialog is a puller of the view's one `ViewPulls` (`ProjectComputed.viewPulls`):
the budget and the limit on what computes at once are the view's, not each puller's (decision 4).
One plan over what every puller shows decides:

- **Free:** a sample whose writers, and the partitioned nodes upstream of them, are current for it.
  Two pullers of one sample share one pull.
- **Measured:** until a table has an estimate, its first sample is computed alone, to time it,
  whichever puller shows it.
- **Fits:** each puller's new samples of a table go ahead together, in the pullers' order, when
  they and what the view was granted unasked and hasn't computed yet fit about 10 s at four at a
  time. So two charts that each fit alone ask when together they don't, whichever came first.
- **Asked:** the rest. The view asks once: the workspace shows one banner at the top; the old
  panes show the ask on each spatial chart that shows a table it names, and on those tables'
  datasource bars. Each offers **Compute** or **Not now**, and answering one answers them all. A
  go-ahead covers the tables the ask names, for every puller, at their params and samples in
  scope; widening the scope, or another view, asks again. An ask waits for its answer, though what
  it names would fit once what is running is done, while anything still shows its samples.

At most four samples compute at once across the view: each CPU run has a worker of its own, and
more contend for cores and inflate the estimate. A sample granted for some params isn't withdrawn
as the estimate rises, and a failed sample stays pulled, so its error shows, without blocking the
rest.

**Drawing.** One colour scale spans every computed sample, never what is in view. When a sample
widens it, the scale moves to the new range over 300 ms rather than jumping (in JavaScript: deck's
attribute transitions need WebGL). Out-of-date samples draw dimmed, outlined in amber. Grid cells
take computed layers through the render stack, so visibility and group opacity apply as in the
single view.

**Seen on cg (96 IMC samples):** scrolling a grid computed each sample as it came into view, about
300 ms per sample, with no ask at rest; scrolling back cost nothing.

**Left for later**

- **R1b:** the samples table with a status column. (Zonal statistics and the anchor screen per
  sample are built: see below.)
- **R2 / R3:** pulls narrowed to what a chart on the table shows (its columns, a filter on the
  region column), and fixed rows, so arriving samples no longer rebuild the charts on a table.
- The editor for `only` (V4), and a cache budgeted by bytes.

## R1b: zonal statistics and the anchor screen per sample (as built, stacked on #809)

**An image ref names its region only if it is fixed.** `{ kind: "image", element, region? }`.
With no `region`, a node partitioned by sample reads `element` from each sample's own store, from
the partition's datasource, as a frame with no region is the sample's frame. With a `region`,
every sample reads that region's element. A node that runs once and names no region is refused.
Image refs are new in #809, so no saved graph needs moving.

- **New statistics over a partitioned grid** name no region and take the grid's partition as it
  is (no `only`). Channels picked from any sample's store join the node reading that element.
  A mask follows the sample in the same way.
- **The anchor screen** takes its partition from the statistics it reads, so it too runs for
  each sample pulled.
- **Statistics fixed to one sample** (made while #809 was in review) keep `only: [S]` and their
  region. Adding another sample's images to them is refused: remove them and add them again.
- **A sample whose store lacks the element** fails on its own, with the store's error, and the
  other samples still compute.
- **Pickers** read the element list from the store of the sample on screen. A picker describing
  an image resolves the ref for a sample first: `imageSource(ref, sample)` in
  `src/computed/inputs.ts`, which gives `ref.region ?? sample`.
- The element is matched by its exact name in every sample (Q1). Projects whose element names
  differ by sample (kings_*) still need `byRegion`.

## Open questions

- **Expensive row-makers** (Q3): grow at chunk boundaries, or a cheap first pass?
- **Per-region element names** (Q1): is the exact name enough for the projects we have now? The
  kings_* projects would need `byRegion`.
- **A sample with several regions of one datasource** (two IMC ROIs in one coordinate system):
  are they one sample, or does the sample split by region key? Decision 1 says one sample. Check it
  against a real case before R1 is specced.
- **What a table shows for regions not yet computed** (Q3 A): empty cells with a status per
  region, or rows dimmed. This is best settled with a prototype.
- **Where the samples table's rows come from** when a project has no per-sample table: only
  `all_regions` keys and their store and coordinate system, or sample metadata read from each
  SpatialData store's tables (#555).
- **Charts rebuilt as samples arrive.** Each sample that arrives changes the patch table's size, so
  its store is replaced and the charts on it are rebuilt. R3's fixed rows remove this; until then,
  is it worth holding arrivals while a view is still pulling?
- **Region-level summaries of a within-region output** (median collagen over a region's patches):
  an op that turns A's chunks into B's columns, or a param of the writer. It's needed for the
  sample-level tables in the paper.
- **One physical scale per region:** a region-level scale (from the store, else `regions.scale`,
  else a chart setting) that every input reading the region applies, or the scale carried on each
  ref as today. A per-region node needs one answer for every sample.
- **`ndarray` outputs:** when, and whether the axes an op declares belong in the upstream
  descriptor (`deriveOutputs`) or in an MDV output kind first.
- **Glossary.** If A is chosen, **Partition** (or "per region") and **Gather** join
  `GLOSSARY.md`'s computed-graph terms.
