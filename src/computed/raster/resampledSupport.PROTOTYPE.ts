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
 * A mask on another grid, resampled: a `TiledRaster` on `image`'s grid at `level` whose tiles are
 * 1 where any of `channels` of `other` is non-zero at the nearest `other` pixel, else 0. `other`
 * is read at its own level whose pixels are closest to (and no coarser than) `image`'s at `level`,
 * through the two elements' placements in the analysis frame.
 *
 * What it costs is counted in `window.__maskResample`, for the write-up.
 */
export type ResampleCost = {
    mask: string;
    image: string;
    level: number;
    maskLevel: number;
    /** Tiles of the image's grid made. */
    tiles: number;
    /** Mask tiles read (one per channel counted per mask tile touched). */
    maskTileReads: number;
    /** Time spent making tiles, ms, including waiting for mask tiles. */
    ms: number;
};

declare global {
    interface Window {
        __maskResample?: ResampleCost[];
    }
}

const isNonZero = (v: number) => v !== 0; // NaN counts, as in intraspatial's support

/** Side of a level-0 pixel in the analysis frame. */
function pixelSize(m: readonly number[]) {
    return Math.sqrt(Math.abs(m[0] * m[5] - m[1] * m[4]));
}

function levelMatrix(ms: TiledRaster["ms"], level: number) {
    const t = levelToLevel0(ms, level);
    return new Matrix4().translate([t.translation[0], t.translation[1], 0]).scale([t.scale[0], t.scale[1], 1]);
}

export function resampledAnyOf(
    image: ImageInput,
    other: ImageInput,
    channels: readonly number[],
    level: number,
): TiledRaster {
    const target = image.channel(0).ms;
    const source = other.channel(0).ms;
    // the mask level whose pixels are the coarsest still no coarser than the image's at `level`
    const want = pixelSize(image.toAnalysis) * levelToLevel0(target, level).scale[0];
    let maskLevel = 0;
    for (let l = 0; l < other.levelCount; l++) {
        const size = pixelSize(other.toAnalysis) * levelToLevel0(source, l).scale[0];
        if (size <= want * (1 + 1e-6)) maskLevel = l;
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

    const cost: ResampleCost = {
        mask: other.element,
        image: image.element,
        level,
        maskLevel,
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
                const chunks = new Map<string, Tile[]>();
                const loads: Promise<void>[] = [];
                for (let cy = cy0; cy <= cy1; cy++) {
                    for (let cx = cx0; cx <= cx1; cx++) {
                        const mid: ChunkId = { level: maskLevel, x: cx, y: cy, z: 0 };
                        loads.push(
                            Promise.all(rasters.map((r) => read(r, mid, opts?.signal))).then((tiles) => {
                                chunks.set(`${cx},${cy}`, tiles);
                            }),
                        );
                    }
                }
                await Promise.all(loads);
                const out = new Float32Array(w * h);
                for (let j = 0; j < h; j++) {
                    const py = y0 + j + 0.5;
                    for (let i = 0; i < w; i++) {
                        const px = x0 + i + 0.5;
                        const u = Math.floor(a * px + c * py + tx);
                        const v = Math.floor(b * px + d * py + ty);
                        if (u < 0 || v < 0 || u >= mw || v >= mh) continue;
                        const tiles = chunks.get(`${Math.floor(u / cw)},${Math.floor(v / ch)}`);
                        if (!tiles) continue;
                        const lu = u % cw;
                        const lv = v % ch;
                        for (const t of tiles) {
                            const data = t.data;
                            if (data && isNonZero(data[lv * t.dims[0] + lu] as number)) {
                                out[j * w + i] = 1;
                                break;
                            }
                        }
                    }
                }
                cost.tiles++;
                cost.ms += performance.now() - t0;
                return { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data: out };
            },
        },
    };
}
