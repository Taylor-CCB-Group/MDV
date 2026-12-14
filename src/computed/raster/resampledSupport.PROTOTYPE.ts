import { Matrix4 } from "@math.gl/core";
import { chunkVoxelExtent, levelToLevel0, levelVoxelDims } from "intraspatial/datasource/multiscale";
import { chunkKey, TileCache } from "intraspatial/datasource/tileCache";
import type { ChunkId, Tile } from "intraspatial/datasource/types";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { RASTER_CACHE_BYTES } from "./pixelSourceRaster";
import type { ImageInput } from "./spatialDataRaster";

/**
 * PROTOTYPE, throwaway (branch prototype/zonal-mask-acquired-area). Not for main.
 *
 * A mask placed by its transformation: a `TiledRaster` on `image`'s pixels at `level`, 1 where the
 * mask holds over that pixel by the sampling rule, else 0. The mask holds at a point where any of
 * `channels` of `other` is non-zero (NaN counts). Points go image level-`level` array → level 0 →
 * the analysis frame (the coordinate system) → `other`'s level 0 → its level read.
 *
 * - `nearest`: one point, the pixel's centre, in the mask's level whose pixels are the coarsest
 *   still no coarser than the image's (the store's pyramid does any downsampling).
 * - `area-half` / `area-any`: the fraction of the pixel's footprint the mask covers, from `s × s`
 *   points spread over it in the mask's level 0 (`s` so that the points are about a mask pixel
 *   apart, 2 to 8); the pixel counts where that fraction is at least ½, or above 0.
 *
 * intraspatial's support is all-or-nothing per pixel, so the fraction is thresholded here. Using
 * it as a weight would need weighted zonal statistics upstream.
 *
 * What it costs is counted in `window.__maskResample`, for the write-up.
 */
export const MASK_SAMPLINGS = ["nearest", "area-half", "area-any"] as const;
export type MaskSampling = (typeof MASK_SAMPLINGS)[number];

export type ResampleCost = {
    mask: string;
    image: string;
    level: number;
    sampling: MaskSampling;
    maskLevel: number;
    /** Points sampled per image pixel. */
    samples: number;
    /** Tiles of the image's grid made. */
    tiles: number;
    /** Mask tiles read (one per channel counted per mask tile touched). */
    maskTileReads: number;
    /** Time spent making tiles, ms, summed over tiles made concurrently. */
    ms: number;
};

declare global {
    interface Window {
        __maskResample?: ResampleCost[];
    }
}

/** Side of a level-0 pixel in the analysis frame. */
function pixelSize(m: readonly number[]) {
    return Math.sqrt(Math.abs(m[0] * m[5] - m[1] * m[4]));
}

function levelMatrix(ms: TiledRaster["ms"], level: number) {
    const t = levelToLevel0(ms, level);
    return new Matrix4().translate([t.translation[0], t.translation[1], 0]).scale([t.scale[0], t.scale[1], 1]);
}

export function placedMask(
    image: ImageInput,
    other: ImageInput,
    channels: readonly number[],
    level: number,
    sampling: MaskSampling,
): TiledRaster {
    const target = image.channel(0).ms;
    const source = other.channel(0).ms;
    const imagePx = pixelSize(image.toAnalysis) * levelToLevel0(target, level).scale[0];
    const maskPx = (l: number) => pixelSize(other.toAnalysis) * levelToLevel0(source, l).scale[0];
    let maskLevel = 0;
    let s = 1;
    if (sampling === "nearest") {
        for (let l = 0; l < other.levelCount; l++) if (maskPx(l) <= imagePx * (1 + 1e-6)) maskLevel = l;
    } else {
        s = Math.min(8, Math.max(2, Math.ceil(imagePx / maskPx(0) - 1e-6)));
    }
    // image level-`level` array → mask level-`maskLevel` array
    const m = levelMatrix(source, maskLevel)
        .invert()
        .multiplyRight(new Matrix4(other.toAnalysis as number[]).invert())
        .multiplyRight(new Matrix4(image.toAnalysis as number[]))
        .multiplyRight(levelMatrix(target, level));
    const [a, b, c, d, tx, ty] = [m[0], m[1], m[4], m[5], m[12], m[13]];
    const [mw, mh] = levelVoxelDims(source, maskLevel);
    const [cw, ch] = source.chunkShape;
    const rasters = channels.map((i) => other.channel(i));
    const need = sampling === "area-half" ? 0.5 * s * s : sampling === "area-any" ? 1 : 1;
    const offsets = Array.from({ length: s }, (_, k) => (k + 0.5) / s);

    const cost: ResampleCost = {
        mask: other.element,
        image: image.element,
        level,
        sampling,
        maskLevel,
        samples: s * s,
        tiles: 0,
        maskTileReads: 0,
        ms: 0,
    };
    if (typeof window !== "undefined") {
        window.__maskResample ??= [];
        window.__maskResample.push(cost);
    }

    const read = async (r: TiledRaster, id: ChunkId, signal?: AbortSignal): Promise<Tile> => {
        cost.maskTileReads++;
        return r.cache?.get(chunkKey(id)) ?? r.loader.getChunk(id, { signal });
    };

    return {
        ms: target,
        cache: new TileCache<Tile>({ maxBytes: RASTER_CACHE_BYTES }),
        loader: {
            async getChunk(id, opts) {
                const t0 = performance.now();
                const [w, h] = chunkVoxelExtent(target, id);
                const x0 = id.x * target.chunkShape[0];
                const y0 = id.y * target.chunkShape[1];
                // the mask chunks under this tile, from its corners
                const corners = [
                    [x0, y0],
                    [x0 + w, y0],
                    [x0, y0 + h],
                    [x0 + w, y0 + h],
                ].map(([x, y]) => [a * x + c * y + tx, b * x + d * y + ty]);
                const clampX = (v: number) => Math.min(Math.max(v, 0), mw - 1);
                const clampY = (v: number) => Math.min(Math.max(v, 0), mh - 1);
                const cx0 = Math.floor(clampX(Math.min(...corners.map((p) => p[0]))) / cw);
                const cx1 = Math.floor(clampX(Math.max(...corners.map((p) => p[0]))) / cw);
                const cy0 = Math.floor(clampY(Math.min(...corners.map((p) => p[1]))) / ch);
                const cy1 = Math.floor(clampY(Math.max(...corners.map((p) => p[1]))) / ch);
                const nx = cx1 - cx0 + 1;
                // per mask chunk under the tile: 1 where any channel counted is non-zero
                const held: (Uint8Array | undefined)[] = new Array(nx * (cy1 - cy0 + 1));
                const widths: number[] = new Array(held.length).fill(cw);
                const loads: Promise<void>[] = [];
                for (let cy = cy0; cy <= cy1; cy++) {
                    for (let cx = cx0; cx <= cx1; cx++) {
                        const k = (cy - cy0) * nx + (cx - cx0);
                        const mid: ChunkId = { level: maskLevel, x: cx, y: cy, z: 0 };
                        loads.push(
                            Promise.all(rasters.map((r) => read(r, mid, opts?.signal))).then((tiles) => {
                                const [tw, th] = tiles[0].dims;
                                const any = new Uint8Array(tw * th);
                                for (const t of tiles) {
                                    const data = t.data;
                                    if (!data) continue;
                                    for (let i = 0; i < any.length; i++) if (data[i] !== 0) any[i] = 1;
                                }
                                held[k] = any;
                                widths[k] = tw;
                            }),
                        );
                    }
                }
                await Promise.all(loads);
                const at = (u: number, v: number) => {
                    if (u < 0 || v < 0 || u >= mw || v >= mh) return 0;
                    const ux = Math.floor(u / cw) - cx0;
                    const vy = Math.floor(v / ch) - cy0;
                    if (ux < 0 || vy < 0 || ux >= nx) return 0;
                    const k = vy * nx + ux;
                    const any = held[k];
                    return any ? any[(Math.floor(v) % ch) * widths[k] + (Math.floor(u) % cw)] : 0;
                };
                const out = new Float32Array(w * h);
                for (let j = 0; j < h; j++) {
                    for (let i = 0; i < w; i++) {
                        let n = 0;
                        for (const oy of offsets) {
                            const py = y0 + j + oy;
                            for (const ox of offsets) {
                                const px = x0 + i + ox;
                                n += at(a * px + c * py + tx, b * px + d * py + ty);
                            }
                        }
                        if (n >= need) out[j * w + i] = 1;
                    }
                }
                cost.tiles++;
                cost.ms += performance.now() - t0;
                return { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data: out };
            },
        },
    };
}
