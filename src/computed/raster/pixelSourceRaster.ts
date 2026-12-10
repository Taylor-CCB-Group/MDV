import { TileCache } from "intraspatial/datasource/tileCache";
import type { ChunkId, Multiscale, Tile } from "intraspatial/datasource/types";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { beginSpatialPerf } from "@/react/spatialdata/perf";

/**
 * One level of an OME-Zarr image as zarrextra serves it (`loadOmeZarrMultiscalesFromStore`): the
 * viv-compatible pixel source the spatial viewer's image layers read too. Structural, so tests
 * need no viewer.
 */
export type PixelSourceLike = {
    readonly labels: readonly string[];
    readonly tileSize: number;
    readonly shape: readonly number[];
    getTile(props: {
        x: number;
        y: number;
        selection: Record<string, number> | number[];
        signal?: AbortSignal;
    }): Promise<{ data: unknown; width: number; height: number }>;
};

/** Default byte ceiling of one source's tile cache: a 32 Mpx level at f32. */
export const RASTER_CACHE_BYTES = 2 ** 27;

function axis(labels: readonly string[], name: string) {
    const i = labels.findIndex((l) => l.toLowerCase() === name);
    if (i < 0) throw new Error(`Raster axes ${JSON.stringify(labels)} have no "${name}" axis`);
    return i;
}

function samples(data: unknown): ArrayLike<number> {
    if (
        data instanceof Float32Array ||
        data instanceof Float64Array ||
        data instanceof Uint8Array ||
        data instanceof Uint8ClampedArray ||
        data instanceof Int8Array ||
        data instanceof Uint16Array ||
        data instanceof Int16Array ||
        data instanceof Uint32Array ||
        data instanceof Int32Array
    ) {
        return data;
    }
    throw new Error("Raster tile has no numeric samples");
}

/**
 * One channel of a multiscale image as intraspatial's `TiledRaster`: the pyramid's levels, a
 * loader whose chunks are the source's tiles at their real extent (edge tiles are smaller), and
 * the raw sample values as f32. Nothing is normalised: zonal statistics are of the stored values.
 *
 * Every non-spatial axis is fixed at 0, except `c`, which is `channel`. Each source must have a
 * cache of its own, since cache keys are chunk ids; the caller keeps one per source so repeated
 * runs (and a zonal pass's several passes) decode each tile once.
 */
export function pixelSourceRaster(
    levels: readonly PixelSourceLike[],
    opts: {
        channel?: number;
        cache?: TileCache<Tile>;
        /** Each level's declared placement in level 0 (`levelTransformsFromNgff`); else the dims' ratio. */
        levelTransforms?: Multiscale["levelTransforms"];
    } = {},
): TiledRaster {
    const base = levels[0];
    if (!base) throw new Error("Raster has no levels");
    const xi = axis(base.labels, "x");
    const yi = axis(base.labels, "y");
    const ci = base.labels.findIndex((l) => l.toLowerCase() === "c");
    const channel = opts.channel ?? 0;
    const channels = ci < 0 ? 1 : base.shape[ci];
    if (!Number.isInteger(channel) || channel < 0 || channel >= channels) {
        throw new Error(`Raster has ${channels} channel(s); there is no channel ${channel}`);
    }
    const levelDims = levels.map((l): [number, number, number] => [l.shape[xi], l.shape[yi], 1]);
    const tile = base.tileSize;
    const ms: Multiscale = {
        voxelDims0: levelDims[0],
        chunkShape: [tile, tile, 1],
        levelCount: levels.length,
        levelDims,
        levelTransforms: opts.levelTransforms,
        // the analysis frame is applied by the op (to the regions), not through a placement
        placements: [
            {
                system: "global",
                worldFromArray: {
                    origin: [0, 0, 0],
                    axes: [
                        [1, 0, 0],
                        [0, 1, 0],
                        [0, 0, 1],
                    ],
                },
            },
        ],
        element: { kind: "scalar" },
        dtype: "f32",
    };
    const selection: number[] = new Array(base.labels.length).fill(0);
    if (ci >= 0) selection[ci] = channel;
    return {
        ms,
        cache: opts.cache ?? new TileCache<Tile>({ maxBytes: RASTER_CACHE_BYTES }),
        loader: {
            async getChunk(id: ChunkId, read?: { readonly signal?: AbortSignal }): Promise<Tile> {
                const level = levels[id.level];
                if (!level) throw new Error(`Raster has no level ${id.level}`);
                const done = beginSpatialPerf("zonal.fetch");
                const t = await level
                    .getTile({ x: id.x, y: id.y, selection: [...selection], signal: read?.signal })
                    .finally(done);
                const values = samples(t.data);
                if (values.length !== t.width * t.height) {
                    throw new Error(
                        `Raster tile ${id.level}/${id.x}/${id.y} has ${values.length} samples, not ${t.width}×${t.height}`,
                    );
                }
                return {
                    id,
                    dims: [t.width, t.height, 1],
                    element: { kind: "scalar" },
                    dtype: "f32",
                    data: Float32Array.from(values),
                };
            },
        },
    };
}
