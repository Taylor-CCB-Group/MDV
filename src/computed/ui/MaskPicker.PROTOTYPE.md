# PROTOTYPE: a zonal mask from another image, placed by its transformation

Throwaway, on branch `prototype/zonal-mask-acquired-area` (from V2, PR #809). Not for main.

**Question.** V2 (#803) dropped the old panel's "where any channel of another image ≠ 0". Its
mask became a labels element only, refused unless it lies on the image's exact pixels at the
level read. What would it mean to bring images back as masks, with any element in the node's
coordinate system lining up **by following its transformation**? And how should a mask be
sampled onto the image's pixels: nearest, or by the area it covers?

## Run it

Make a copy of a project with a Leap034 store (an `imc_processed`, a `laicpmsi_processed` and
labels elements, all on one grid), and add the off-grid element to the copy's store:

```
uv run python add_native_element.PROTOTYPE.py <copy>/spatial/Leap034.zarr
```

That adds `laicpmsi_native`: `laicpmsi_processed` block-averaged 5×5 and placed with a 5× scale,
as LA-ICP-MS at a native 5 µm spot would be stored. Our Leap and TNBC stores have every element on
one registered 1 µm grid, so no real local data has a mask on other pixels. Register the copy
(rescan projects), run `pnpm dev`, and open the copy's view with a patch grid that has statistics
of `laicpmsi_processed`, adding `?variant=A` or `?variant=B` to the URL. Open the layers dialog,
then the patch grid layer, and pick the image's chip. ← → (or the bottom bar) switch between:

| Variant | Mask picker offers |
|---|---|
| A | V2 as merged: labels elements only |
| B | labels and the store's other images ("where any channel of X ≠ 0: its acquired area"), each marked "same pixels as the image" or "placed by its transformation (pixels 5× the image's)". With a mask picked, a **Mask sampling** picker: default, nearest, area ≥ ½, area any |

The dashed box shows the node as stored and what placing the mask cost on the last run. On this
branch the op places any mask by its transformation, so A differs from V2 in its picker only.

## How it works

`placedMask` (`raster/resampledSupport.PROTOTYPE.ts`) makes a 0/1 raster on the image's pixels at
the level read. Each sample point goes image array → the coordinate system (the image's
transformation) → the mask's array (the inverse of the mask's). The mask holds there where any of
its channels is non-zero. A mask on the image's exact pixels, with no sampling asked for, is used
as it is (V2's path, free). The rules:

- **nearest:** one point at the pixel centre, in the mask's coarsest level no coarser than the
  image's pixels, so the store's pyramid does any downsampling.
- **area ≥ ½ / area any:** `s × s` points over the pixel's footprint in the mask's level 0 (`s` 2
  to 8, about one point per mask pixel). The pixel counts where at least half, or any part, of it
  is masked.

intraspatial's zonal support is all-or-nothing per pixel, so the area rules have to threshold the
covered fraction.

## What it showed

1. **On the same pixels, V2's op already supports an image mask.** It counts a mask as "any
   channel ≠ 0", which for another image is its acquired area. In Leap034, masking the LA-ICP-MS
   metals by `imc_processed`'s acquired area (IMC exists only in ROIs) cut patches with a Cu median
   from 815 to 363 of 1021. No labels element expresses that.

2. **Following transformations works.** The 5 µm `laicpmsi_native` mask placed onto the 1 µm
   image gives the image's own acquired area back within 2.5 points of supported fraction per
   patch. "Acquired area AND native" equals the acquired area exactly at full resolution.

3. **Aliasing, measured.** Mask `imc_cell_segmentation` (cell outlines, fine structure), acquired
   area off, image read at a coarse level. Every rule is scored against the full-resolution read
   (mean supported fraction 0.2513). Errors are in points of supported fraction per patch, over
   1021 patches:

   | level read | rule | mean abs error | bias | max | patches off by > 2 points | time |
   |---|---|---|---|---|---|---|
   | 1 | store's pyramid (nearest) | 0.09 | 0.00 | 0.5 | 0 | 2.3 s |
   | 1 | area ≥ ½ | 0.76 | +0.76 | 2.7 | 131 | 2.1 s |
   | 1 | area any | 1.72 | +1.72 | 6.1 | 396 | 1.3 s |
   | 2 | store's pyramid (nearest) | 0.28 | 0.01 | 1.9 | 0 | 0.8 s |
   | 2 | area ≥ ½ | 0.52 | +0.51 | 2.0 | 0 | 1.4 s |
   | 2 | area any | 4.62 | +4.62 | 16.8 | 514 | 1.1 s |
   | 3 | store's pyramid (nearest) | 0.87 | 0.08 | 4.9 | 193 | 0.3 s |
   | 3 | area ≥ ½ | 0.80 | +0.77 | 4.6 | 158 | 2.2 s |
   | 3 | area any | 8.47 | +8.47 | 33.3 | 549 | 1.1 s |

   (Full resolution took 7.4 s.) The store's labels pyramid is plain decimation: level 1 is level
   0 at every other pixel from the corner, identical on 100% of a 2000² sample.

   **Area filtering is not truer here, because it has to be thresholded.** Point sampling is
   unbiased: its aliasing is noise, and a patch of thousands of pixels averages most of it out.
   Area ≥ ½ swaps that noise for a bias (+0.5 to 0.8 points), and only matches nearest by level 3.
   "Any part" overcounts badly. The covered fraction is the true quantity, but all-or-nothing
   support throws it away.

   This measures the supported fraction only. The medians and IQRs over the supported pixels are
   affected too: an edge pixel counts fully or not at all. That wasn't separated here, since a
   coarse read also changes the image's own values.

4. **What filtering costs.** Area rules read the mask at level 0 whatever the level read
   (about 1100 mask tile reads at levels 1–3 here). So a coarse preview with an area rule costs
   about as much as a level-1 read: 2.2 s at level 3, against 0.3 s for nearest.

5. **An image mask costs a read of every channel of that image.** A same-pixels `imc_processed`
   mask (37 channels) took 2.7 s at level 2 and 29.6 s at level 0, against 0.3 s and 3.9 s with no
   mask. IMC's zarr chunks hold all 37 channels (`[37,256,256]`), so each channel read probably
   decodes the whole chunk again. V2's own acquired area on IMC pays this too. It's a
   raster-source fix, whatever is decided here.

## Implications for #803

- **Masks follow transformations, with no flag.** Placement is a fact of the store, not a choice
  the node makes. `mask: "<port>"` stays as V2 has it: any channel of that input ≠ 0, labels or
  image, placed by its transformation, and used as it is when its pixels are the image's. Nothing
  in the coordinate system is refused for being on other pixels. Different coordinate systems
  stay out (the image ref already resolves in the node's).
- **The picker** lists labels and other images (by acquired area), and says when a mask is
  placed rather than matched pixel for pixel. That needs grid facts in `StoreImages`
  (`ElementGrid` and `gridRelation` here).
- **Sampling, now:** nearest at the pixel centre. With all-or-nothing support it is the most
  accurate rule we have for the supported fraction at preview levels, and the cheapest. The rule
  is part of the op's behaviour, under its version.
- **Sampling, done properly** (filed as xinaesthete/intraspatial#102): carry the covered fraction as a **weight**, not a threshold. That
  means weighted support in intraspatial's zonal pass: `supportFraction` as Σ coverage / pixels,
  and weighted histograms and quantiles. Then an area rule is truer than nearest by
  construction: it is exact for the supported fraction when the points match the mask's pixels.
  The param is then `mask: { input, sampling: "area" }` (or area as the default, with a version
  bump), added beside the string. Thresholded variants shouldn't ship.
- **Coarse levels and the store's pyramid:** nearest's accuracy at coarse levels rests on the
  store's pyramid being decimation. If a store averages its labels pyramid, a non-zero test on it
  becomes "any part", the worst rule above. A transform-following mask sampled from level 0 at
  pixel centres would not depend on that, at the cost of more tile reads.
- **Param shape:** `{ input, rule: "nonzero" | "acquired" }` is redundant (both are "any
  channel ≠ 0"). `{ input, channels? }` (say, one tissue channel of another image) is the one
  extension worth keeping in mind. It and `sampling` can both be added to the string form later,
  as a union.

**Recommendation.** Bring images back as masks, and place every mask by its transformation by
default, with no param, sampled at the pixel centre for now. File the weighted-support change
upstream (intraspatial), so that "area" can become the truer default, taking the covered
fraction as a weight. Don't ship thresholded filtering. Fix the shared-chunk decode separately.
