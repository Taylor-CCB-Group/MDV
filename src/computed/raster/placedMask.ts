import { Matrix4 } from "@math.gl/core";
import { chunkVoxelExtent, levelToLevel0, levelVoxelDims } from "intraspatial/datasource/multiscale";
import { chunkKey, TileCache } from "intraspatial/datasource/tileCache";
import type { ChunkId, Tile } from "intraspatial/datasource/types";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { RASTER_CACHE_BYTES } from "./pixelSourceRaster";
import type { ImageInput } from "./spatialDataRaster";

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
    const want = pixelSize(image) * levelToLevel0(target, level).scale[0];
    let maskLevel = 0;
    for (let l = 1; l < mask.levelCount; l++) {
        if (pixelSize(mask) * levelToLevel0(source, l).scale[0] <= want * (1 + 1e-6)) maskLevel = l;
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
                // the mask chunks under this tile's pixel centres, from its corners
                const corners = [
                    [x0 + 0.5, y0 + 0.5],
                    [x0 + w - 0.5, y0 + 0.5],
                    [x0 + 0.5, y0 + h - 0.5],
                    [x0 + w - 0.5, y0 + h - 0.5],
                ].map(([x, y]) => [a * x + c * y + tx, b * x + d * y + ty]);
                const chunkRange = (vs: number[], size: number, chunk: number) => [
                    Math.floor(Math.min(Math.max(Math.min(...vs), 0), size - 1) / chunk),
                    Math.floor(Math.min(Math.max(Math.max(...vs), 0), size - 1) / chunk),
                ];
                const [cx0, cx1] = chunkRange(
                    corners.map((p) => p[0]),
                    mw,
                    cw,
                );
                const [cy0, cy1] = chunkRange(
                    corners.map((p) => p[1]),
                    mh,
                    ch,
                );
                const nx = cx1 - cx0 + 1;
                // per mask chunk: its width, height and 1 where any channel counted is non-zero
                const held: { w: number; h: number; any: Uint8Array }[] = [];
                await Promise.all(
                    Array.from({ length: nx * (cy1 - cy0 + 1) }, async (_, k) => {
                        const cid: ChunkId = { level: maskLevel, x: cx0 + (k % nx), y: cy0 + Math.floor(k / nx), z: 0 };
                        const tiles = await Promise.all(rasters.map((r) => read(r, cid, opts?.signal)));
                        const [tw, th] = tiles[0].dims;
                        const any = new Uint8Array(tw * th);
                        for (const t of tiles) {
                            if (t.dims[0] !== tw || t.dims[1] !== th || !t.data) {
                                throw new Error(`Mask tiles ${cid.level}/${cid.x}/${cid.y} are not on one grid`);
                            }
                            const data = t.data;
                            for (let i = 0; i < any.length; i++) if (data[i] !== 0) any[i] = 1;
                        }
                        held[k] = { w: tw, h: th, any };
                    }),
                );
                const out = new Float32Array(w * h);
                for (let j = 0; j < h; j++) {
                    const py = y0 + j + 0.5;
                    for (let i = 0; i < w; i++) {
                        const px = x0 + i + 0.5;
                        const u = Math.floor(a * px + c * py + tx);
                        const v = Math.floor(b * px + d * py + ty);
                        if (u < 0 || v < 0 || u >= mw || v >= mh) continue;
                        const kx = Math.floor(u / cw) - cx0;
                        const ky = Math.floor(v / ch) - cy0;
                        if (kx < 0 || ky < 0 || kx >= nx) continue;
                        const t = held[ky * nx + kx];
                        const lu = u - (kx + cx0) * cw;
                        const lv = v - (ky + cy0) * ch;
                        if (t && lu < t.w && lv < t.h && t.any[lv * t.w + lu]) out[j * w + i] = 1;
                    }
                }
                return { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data: out };
            },
        },
    };
}
