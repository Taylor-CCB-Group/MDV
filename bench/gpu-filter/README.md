# GPU range filter benchmark

The kernels live in MDV (`src/datastore/gpuRangeFilter.ts`): they encode MDV's filter specs and
mask layout. intraspatial supplies only the general GPU primitive, stream compaction
(`intraspatial/gpu/scan/streamCompact`), run on MDV's device. The app uses it when the
"Filtering" browser setting (Debug and diagnostics › Technical settings) is "GPU", the default, and
WebGPU is available; the benchmark pages force it with `gpuFiltering.override`.

Compares `RangeDimension`'s filter specs (`range`, `square`, `poly`, `screenPoly`) evaluated:

- **CPU sync**: `evaluateFilterSpec` on the main thread (below `asyncFilterMinRows`)
- **worker**: `RangeFilterClient`, today's path for large datasets
- **GPU**: `GpuRangeFilterClient` (`src/datastore/gpuRangeFilter.ts`), a WebGPU compute kernel
  per spec kind with resident f32 columns, reading the byte mask back for `commitFilter`

```sh
node bench/gpu-filter/run.mjs                 # 100k, 1M, 10M rows; prints JSON
node bench/gpu-filter/run.mjs --n=1000000 --reps=5 --headed
node bench/gpu-filter/run.mjs --page=store.html --n=10000000   # end-to-end DataStore check
```

It launches the installed Chrome through Playwright, so `--headed` is only needed to watch. The
page can also be served directly: `pnpm exec vite --config bench/gpu-filter/vite.config.mts`.

## Columns

| column | meaning |
| --- | --- |
| kept | fraction of rows the filter keeps |
| CPU sync / worker | median ms for one request |
| GPU cold | first request: column upload + pipeline compile + kernel + readback |
| GPU warm | median ms with columns resident, including readback (phase 1) |
| GPU resident | kernel only, mask left on the GPU (what phase 2 would pay) |
| commit jump / step | `Dimension._applyInclude` on the main thread, which every path still pays: for a mask unlike the last (jump), and for one brush step on (step, what a drag pays) |
| mismatch | rows where the GPU mask differs from the CPU one |
| brush | one request per frame for 60 frames: results landed / 60, and their median latency |

## Results (2026-12-10, Apple M2, Chrome, Metal)

| n | kind | kept | CPU sync | worker | GPU cold | GPU warm | GPU resident | commit | mismatch | brush worker | brush GPU |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 100,000 | range | 40% | 0.6 | 0.7 | 16.7 | 0.7 | 0.6 | 0.3 | 0 | 60/60 @ 1.3 | 60/60 @ 2.1 |
| 100,000 | square | 60% | 0.6 | 0.6 | 2.8 | 0.4 | 0.6 | 0.2 | 0 | 60/60 @ 1.3 | 60/60 @ 1.4 |
| 100,000 | poly | 31% | 6.2 | 6.3 | 2.9 | 0.5 | 0.7 | 0.6 | 0 | 60/60 @ 5.8 | 60/60 @ 1.9 |
| 100,000 | screenPoly | 40% | 6.9 | 7.1 | 2.3 | 0.8 | 0.7 | 0.6 | 0 | 60/60 @ 6.3 | 60/60 @ 1.4 |
| 1,000,000 | range | 40% | 6.2 | 6.4 | 4.0 | 0.9 | 0.6 | 1.8 | 0 | 60/60 @ 6.8 | 60/60 @ 1.7 |
| 1,000,000 | square | 60% | 5.8 | 5.7 | 3.1 | 0.9 | 0.6 | 1.4 | 0 | 60/60 @ 6.0 | 60/60 @ 1.7 |
| 1,000,000 | poly | 30% | 61.3 | 61.7 | 1.7 | 1.4 | 1.1 | 6.2 | 0 | 18/60 @ 66.1 | 60/60 @ 3.3 |
| 1,000,000 | screenPoly | 40% | 68.8 | 69.7 | 3.6 | 1.5 | 0.9 | 6.6 | 0 | 16/60 @ 73.0 | 60/60 @ 2.6 |
| 10,000,000 | range | 40% | 60.5 | 62.1 | 44.1 | 2.9 | 0.6 | 18.7 | 0 | 16/60 @ 79.4 | 60/60 @ 4.7 |
| 10,000,000 | square | 60% | 56.9 | 57.1 | 21.3 | 3.1 | 1.1 | 14.9 | 0 | 18/60 @ 69.4 | 60/60 @ 4.6 |
| 10,000,000 | poly | 30% | 605.9 | 620.7 | 12.3 | 4.3 | 1.9 | 61.3 | 1 | 3/60 @ 595.6 | 60/60 @ 7.7 |
| 10,000,000 | screenPoly | 40% | 686.5 | 729.4 | 71.2 | 5.5 | 3.0 | 64.4 | 2 | 3/60 @ 696.6 | 60/60 @ 7.3 |

## Reading it

- Evaluation is 7–14× faster for range/square at 1M–10M, and 40–140× for polygons. A brush keeps
  up at every frame on the GPU, while the worker lands 3 of 60 results for a 10M-row polygon.
- Below ~100k rows there is nothing to gain for range/square; the GPU only helps polygons.
- After evaluation, the main-thread commit remains. While dragging (one brush step per commit,
  skipping unchanged words) it is ~1 ms at 1M and 7–13 ms at 10M, comparable to GPU evaluation;
  for a filter that jumps it is 15–65 ms at 10M. (The table's commit column is the jump case.)
- Range/square results are exact: bounds are rounded inwards to f32. Polygon tests run in f32
  and a handful of rows within rounding error of an edge flip (1–2 in 10M here).
- "GPU cold" includes the one-off column upload (~40 MB per column at 10M rows).

## Filtered indices (after a commit)

`DataStore.getFilteredIndices` from a store filterArray with two filters, ~18% passing. CPU is
the loop `filteredIndexWorker` runs; GPU is intraspatial's `streamCompactGpu` / `encodeCompact`
with `{ pass: "eq", value: 0, mask: "u8" }`. Indices matched the CPU's exactly.

| n | CPU | GPU, upload + readback | GPU, resident mask + readback | GPU, resident, no readback |
| --- | --- | --- | --- | --- |
| 1,000,000 | 2.6 | 1.7 | 1.1 | 0.5 |
| 10,000,000 | 23.4 | 4.9 | 3.9 | 1.6 |

## End to end through DataStore (`store.html`)

A range then a polygon filter on two dimensions, then `getFilteredIndices`, with the flag off
(workers) and on (GPU). Passing rows and indices match; the GPU indices are in a
SharedArrayBuffer like the worker's. Warm round (second brush position), ms:

| n | filter: worker | filter: GPU | indices: worker | indices: GPU |
| --- | --- | --- | --- | --- |
| 1,000,000 | 33.5 | 4.3 | 3.1 | 2.6 |
| 10,000,000 | 317.5 | 36.7 | 29.4 | 11.9 |

The first round is slower on the GPU path for indices (9 vs 3.6 ms at 1M) because the compaction
pipelines compile then.

## Not done yet

- Sharing a device with deck. Each deck chart creates its own luma device (luma 9.4.2), so
  columns already on the GPU for a scatter are uploaded again here, and GPU-resident indices
  can't be handed to deck without a readback. luma 10's device attach is the likely route.
- Keeping the store filter state on the GPU, so the commit and the filterArray copy for
  compaction go away. Only worth it at 10M+ rows, judging by the step-commit numbers.
