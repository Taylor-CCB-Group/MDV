import { chunkKey, TileCache } from "intraspatial/datasource/tileCache";
import type { ChunkId, Tile } from "intraspatial/datasource/types";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { RASTER_CACHE_BYTES } from "./pixelSourceRaster";

/**
 * Where every group holds: a group holds where ANY of its rasters is non-zero (NaN counts, as in
 * intraspatial's support), and the result is 1 where ALL groups hold, else 0. intraspatial's zonal
 * pass takes one any-of list of support rasters per channel; this is how a channel counts only in
 * the acquired area, and where a mask is non-zero, and where its support channels are.
 *
 * The rasters must share a grid: the same levels and tiles, which the caller checks. Their tiles
 * are read from their caches when there, else from their loaders without filling the caches, so
 * only the 0/1 tiles are kept, in a cache of this raster's own.
 */
export function allOfAnySupport(groups: readonly (readonly TiledRaster[])[]): TiledRaster {
    const first = groups[0]?.[0];
    if (!first || groups.some((g) => g.length === 0)) throw new Error("Support needs a raster in every group");
    const read = (r: TiledRaster, id: ChunkId, signal?: AbortSignal) =>
        r.cache?.get(chunkKey(id)) ?? r.loader.getChunk(id, { signal });
    return {
        ms: first.ms,
        cache: new TileCache<Tile>({ maxBytes: RASTER_CACHE_BYTES }),
        loader: {
            async getChunk(id, opts) {
                const tiles = await Promise.all(
                    groups.map((g) => Promise.all(g.map((r) => read(r, id, opts?.signal)))),
                );
                const [w, h] = tiles[0][0].dims;
                const n = w * h;
                const out = new Float32Array(n).fill(1);
                for (const group of tiles) {
                    const any = new Uint8Array(n);
                    for (const t of group) {
                        if (t.dims[0] !== w || t.dims[1] !== h || !t.data) {
                            throw new Error(`Support tiles ${id.level}/${id.x}/${id.y} are not on one grid`);
                        }
                        const d = t.data;
                        for (let i = 0; i < n; i++) if (d[i] !== 0) any[i] = 1;
                    }
                    for (let i = 0; i < n; i++) if (!any[i]) out[i] = 0;
                }
                return { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data: out };
            },
        },
    };
}
