import { Matrix4 } from "@math.gl/core";
import { chunkVoxelExtent, levelToLevel0, levelVoxelDims } from "intraspatial/datasource/multiscale";
import { chunkKey, TileCache } from "intraspatial/datasource/tileCache";
import type { ChunkId, Tile } from "intraspatial/datasource/types";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { RASTER_CACHE_BYTES } from "./pixelSourceRaster";
import type { ImageInput } from "./spatialDataRaster";

/** Per pixel of an output tile: its mask chunk's slot, its offset in the chunk, and pixels by slot. */
type Scratch = { slot: Int32Array; local: Int32Array; order: Int32Array };
const newScratch = (n: number): Scratch => ({
    slot: new Int32Array(n),
    local: new Int32Array(n),
    order: new Int32Array(n),
});

/** The most mask chunks one output tile reads at once. */
const MASK_READS = 8;

/** The side of a level-0 pixel in the analysis frame (the root of the 2D determinant). */
export function pixelSize(i: Pick<ImageInput, "toAnalysis">) {
    const m = i.toAnalysis;
    return Math.sqrt(Math.abs(m[0] * m[5] - m[1] * m[4]));
}

/** Level-`level` array → level-0 array, as a matrix. */
function levelMatrix(ms: TiledRaster["ms"], level: number) {
    const t = levelToLevel0(ms, level);
    return new Matrix4().translate([t.translation[0], t.translation[1], 0]).scale([t.scale[0], t.scale[1], 1]);
}

/**
 * A mask placed onto `image`'s pixels at `level` by the two elements' transformations: a raster
 * on the image's grid, 1 where any of the mask's `channels` is non-zero (NaN counts, as in
 * intraspatial's support) at the pixel's centre, else 0.
 *
 * Each centre goes image level-`level` array → level 0 → the analysis frame (the coordinate
 * system) → the mask's level 0 → the mask's level read: its coarsest whose pixels are no coarser
 * than the image's at `level`, so the store's pyramid does any downsampling. Mask tiles are read
 * from their caches when there, else from their loaders without filling the caches, so only the
 * 0/1 tiles are kept, in a cache of this raster's own.
 *
 * Sampling at the centre is the op's rule: weighting by the area covered waits for weighted
 * support upstream (xinaesthete/intraspatial#102).
 */
export function placedMask(
    image: ImageInput,
    mask: ImageInput,
    channels: readonly number[],
    level: number,
): TiledRaster {
    const target = image.channel(0).ms;
    const source = mask.channel(0).ms;
    // no coarser than the image's pixels along either axis
    const [tx0, ty0] = levelToLevel0(target, level).scale;
    const want = pixelSize(image) * Math.min(tx0, ty0);
    let maskLevel = 0;
    for (let l = 1; l < mask.levelCount; l++) {
        const [sx, sy] = levelToLevel0(source, l).scale;
        if (pixelSize(mask) * Math.max(sx, sy) <= want * (1 + 1e-6)) maskLevel = l;
    }
    // image level-`level` array → mask level-`maskLevel` array
    const m = levelMatrix(source, maskLevel)
        .invert()
        .multiplyRight(new Matrix4(Array.from(mask.toAnalysis)).invert())
        .multiplyRight(new Matrix4(Array.from(image.toAnalysis)))
        .multiplyRight(levelMatrix(target, level));
    const [a, b, c, d, tx, ty] = [m[0], m[1], m[4], m[5], m[12], m[13]];
    const [mw, mh] = levelVoxelDims(source, maskLevel);
    const [cw, ch] = source.chunkShape;
    const rasters = channels.map((i) => mask.channel(i));
    // per-pixel index arrays, one set per tile being made, kept for the next tile
    const scratch: Scratch[] = [];
    const read = (r: TiledRaster, id: ChunkId, signal?: AbortSignal) =>
        r.cache?.get(chunkKey(id)) ?? r.loader.getChunk(id, { signal });

    return {
        ms: target,
        cache: new TileCache<Tile>({ maxBytes: RASTER_CACHE_BYTES }),
        loader: {
            async getChunk(id, opts) {
                const [w, h] = chunkVoxelExtent(target, id);
                const x0 = id.x * target.chunkShape[0];
                const y0 = id.y * target.chunkShape[1];
                // the mask chunks this tile's pixel centres can fall in, from its corners (the map is affine)
                const corners = [
                    [x0 + 0.5, y0 + 0.5],
                    [x0 + w - 0.5, y0 + 0.5],
                    [x0 + 0.5, y0 + h - 0.5],
                    [x0 + w - 0.5, y0 + h - 0.5],
                ];
                const us = corners.map(([x, y]) => a * x + c * y + tx);
                const vs = corners.map(([x, y]) => b * x + d * y + ty);
                const span = (lo: number, hi: number, size: number, chunk: number) => [
                    Math.floor(Math.min(Math.max(lo, 0), size - 1) / chunk),
                    Math.floor(Math.min(Math.max(hi, 0), size - 1) / chunk),
                ];
                const [cx0, cx1] = span(Math.min(...us), Math.max(...us), mw, cw);
                const [cy0, cy1] = span(Math.min(...vs), Math.max(...vs), mh, ch);
                const nx = cx1 - cx0 + 1;
                const slots = nx * (cy1 - cy0 + 1);

                // each pixel's mask chunk (a slot in that span) and offset in it, then the pixels
                // ordered by slot (a counting sort): typed arrays, reused across tiles, so a tile
                // makes no garbage per pixel
                const s = scratch.pop() ?? newScratch(target.chunkShape[0] * target.chunkShape[1]);
                try {
                    const start = new Int32Array(slots + 1);
                    for (let j = 0; j < h; j++) {
                        const py = y0 + j + 0.5;
                        for (let i = 0; i < w; i++) {
                            const p = j * w + i;
                            const px = x0 + i + 0.5;
                            const u = Math.floor(a * px + c * py + tx);
                            const v = Math.floor(b * px + d * py + ty);
                            s.slot[p] = -1;
                            if (u < 0 || v < 0 || u >= mw || v >= mh) continue;
                            const kx = Math.floor(u / cw);
                            const ky = Math.floor(v / ch);
                            const k = (ky - cy0) * nx + (kx - cx0);
                            s.slot[p] = k;
                            s.local[p] = (v - ky * ch) * cw + (u - kx * cw);
                            start[k + 1]++;
                        }
                    }
                    for (let k = 0; k < slots; k++) start[k + 1] += start[k];
                    const fill = start.slice(0, slots);
                    for (let p = 0; p < w * h; p++) if (s.slot[p] >= 0) s.order[fill[s.slot[p]]++] = p;

                    const out = new Float32Array(w * h);
                    let next = 0;
                    const sample = async () => {
                        while (next < slots) {
                            const k = next++;
                            if (start[k] === start[k + 1]) continue;
                            const cid: ChunkId = {
                                level: maskLevel,
                                x: cx0 + (k % nx),
                                y: cy0 + Math.floor(k / nx),
                                z: 0,
                            };
                            const tiles = await Promise.all(rasters.map((r) => read(r, cid, opts?.signal)));
                            const [tw, th] = tiles[0].dims;
                            for (const t of tiles) {
                                if (t.dims[0] !== tw || t.dims[1] !== th || !t.data) {
                                    throw new Error(`Mask tiles ${cid.level}/${cid.x}/${cid.y} are not on one grid`);
                                }
                            }
                            for (let q = start[k]; q < start[k + 1]; q++) {
                                const p = s.order[q];
                                // `local` is in full-chunk strides; an edge chunk is narrower
                                const lu = s.local[p] % cw;
                                const lv = (s.local[p] - lu) / cw;
                                if (lu >= tw || lv >= th) continue;
                                const at = lv * tw + lu;
                                for (const t of tiles) {
                                    // NaN counts, as in intraspatial's support
                                    if (t.data?.[at] !== 0) {
                                        out[p] = 1;
                                        break;
                                    }
                                }
                            }
                        }
                    };
                    await Promise.all(Array.from({ length: Math.min(MASK_READS, slots) }, sample));
                    return { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data: out };
                } finally {
                    scratch.push(s);
                }
            },
        },
    };
}
