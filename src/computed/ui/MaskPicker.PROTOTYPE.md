# PROTOTYPE: a zonal mask from another image (#803's dropped choice)

Throwaway, on branch `prototype/zonal-mask-acquired-area` (from V2, PR #809). Not for main.

**Question.** V2 (#803) dropped the old panel's "where any channel of another image ≠ 0". Its
mask became a labels element only, refused if it is not on the image's grid at the level read.
What would bringing the option back mean for the picker, for images on other grids, and for the
param shape?

## Run it

```
PORT=5186 pnpm dev
```

Open `http://localhost:5186/project/83?view=patchV3&variant=A` (or `B`, `C`). Open the layers
dialog, then the patch grid layer, and pick the `laicpmsi_processed` chip. Use ← → (or the bottom
bar) to switch variants. The dashed box under the pickers shows the node as stored. In variant
C it also shows what the last resample cost.

Project 83 (`~/mdv/PROTOTYPE_mask_grids_Leap034`, "wipe me") is an APFS clone of
`Leap034_v2_aoi` (46) with one added element, `laicpmsi_native`. That is `laicpmsi_processed`
block-averaged 5×5 and placed with a 5× scale, as LA-ICP-MS at a native 5 µm spot would be
stored. It is needed because **every image and labels element in our Leap and TNBC stores sits
on one grid** (16333×3788 for Leap034, identity transforms; SIMBA's registered 1 µm H&E grid).
So no real local data puts IMC and LA-ICP-MS on different grids. To remove it: delete the folder,
then rescan projects.

| Variant | Mask picker offers | A mask on another grid |
|---|---|---|
| A | V2 as merged: labels elements only | refused at run time |
| B | labels, and the store's other images ("where any channel of X ≠ 0: its acquired area"), each marked "same grid" or "another grid (pixels 5× the image's)" | refused at run time: *The mask laicpmsi_native is not on the same grid as laicpmsi_processed at level 2 (its pixels are 5× laicpmsi_processed's)* |
| C | as B | resampled onto the image's grid, nearest; stored as `mask: { input, resample: "nearest" }` |

## What it showed

1. **On the same grid, the op already supports it.** V2's run treats a mask input as "any of its
   channels ≠ 0" (`mask = m.channels.map(...)`). For a labels element that is "label ≠ 0", and for
   an image it is that image's acquired area. Only the picker and #803's text hold it back.
   Variant B needs no op or param change: the node stores V2's `mask: "imc_processed"`.

2. **It changes real results.** In Leap034, IMC was acquired only in ROIs. Masking the LA-ICP-MS
   metals by `imc_processed`'s acquired area (level 2, SIMBA's 50% gate) cut patches with a Cu
   median from 815 to 363 of 1021, and the mean supported fraction from 0.79 to 0.36. That is the
   "compare modalities only where both were acquired" case. No labels element in the store
   expresses it.

3. **An image mask costs a read of every channel of that image.** Wall time per run on the 1021
   patches, warm (second run):

   | read | no mask | + `imc_processed` mask, same grid (37 ch) | + `laicpmsi_native`, resampled (5 ch) |
   |---|---|---|---|
   | level 2 | 0.3 s | 2.7 s | 0.6 s (1.9 s cold) |
   | level 0 | 3.9 s | 29.6 s | 6.6 s (7.3 s cold) |

   The 37-channel IMC mask is the expensive case, not resampling. IMC's zarr chunks hold all 37
   channels (`[37,256,256]`), so each channel's tile read probably decodes the whole chunk again,
   37 times per tile. That holds for V2's own acquired area on an IMC image as well. It's a
   raster-source fix (decode a chunk once for every channel), worth doing whatever is decided here.

4. **Resampling works, and costs little here.** Nearest, with the mask read at its level whose
   pixels are closest to the image's and no coarser (level 0 here, since its pixels are already
   coarser). Level 0 read 3295 mask tiles for 479 image tiles (about 7 per tile, 5 channels × 1–2
   chunks). Level 2 read 705 for 48 (about 15 per tile, since each tile spans 2×2 mask chunks).
   Accuracy check: the acquired area AND the resampled native mask equals the acquired area alone
   exactly at level 0. The native mask alone gives at most +2.5 points of supported fraction per
   patch (128 of 1021 patches move by more than 1 point; none by more than 5), from its blocky
   5 µm edges.

## The param shape

| Shape | What it says | Verdict |
|---|---|---|
| `mask: "<port>"` (V2) | any channel of that input ≠ 0: "label ≠ 0" for labels, the acquired area for an image | enough for the same grid. Keep it |
| `mask: { input, rule: "nonzero" \| "acquired" }` | — | redundant: for a one-channel element the two rules are the same, and for a multi-channel image "nonzero" means nothing other than "any channel". Don't add it |
| `mask: { input, channels? }` | any of *these* channels ≠ 0 (say, a tissue channel of another image) | the one real extension. It can be added later as a union with the string, with no version bump, when someone needs it |
| `mask: { input, resample: "nearest" }` (variant C) | a mask on another grid, resampled | works, but see below |

## Options for #803's decision

- **A. Keep V2 as merged.** Loses finding 2: no way to ask "only where IMC was acquired" short of
  making a labels element by hand.
- **B. Images as masks, same grid only, refused otherwise (recommended).** The picker lists the
  store's other images by their acquired area and marks the ones on another grid, so the
  refusal shows before the run, not only after it. No schema, op or version change: the string
  `mask` stays. #803's line "Today's 'where any channel of another image ≠ 0' support choice is
  dropped" becomes "comes back as a mask". The cost is a picker change, grid facts in
  `StoreImages` (the prototype's `ElementGrid` and `gridRelation`), and a seam-3 test for an
  image mask.
- **C. B, plus resampling as a read option.** Cheap at run time here, and it works. But it hides
  a derived image inside a read option. #788 already says an image becomes a node "if an image
  is itself computed (registered, resampled)", and that a µm resolution target waits "until an op
  reads images on different grids". This would be that op, done as MDV-only support-raster code
  that the shared graph would later have to undo (AGENTS.md). Nearest-neighbour is also a
  modelling choice (blocky 5 µm edges; what about partly covered pixels?) that belongs in a
  visible node, not in a mask flag. None of our data needs it today.

**Recommendation: B.** Bring images back as masks on the same grid, keep `mask: "<port>"`, and
refuse other grids with the pixel ratio in the message, as the prototype does. Leave resampling
to an image-source/resample node, together with the µm target, when a store actually keeps a
modality at its native grid. Fix the shared-chunk decode (finding 3) separately: an image mask,
like the acquired area, is only as cheap as reading every channel.
