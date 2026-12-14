import { Matrix4 } from "@math.gl/core";
import { chunkArrayBox, chunkCounts, levelVoxelDims } from "intraspatial/datasource/multiscale";
import type { LevelTransform, Tile } from "intraspatial/datasource/types";
import type { TiledRaster, ZonalTiledOptions } from "intraspatial/gpu/spatial/zonalTiled";
import {
    rasterisePolygonsCpu,
    zonalCollectCpu,
    zonalExactPlan,
    zonalExactQuantiles,
    zonalHistogramCpu,
    zonalTable,
} from "intraspatial/spatial/zonal";
import { describe, expect, test } from "vitest";
import type { ResolvedInputs } from "@/computed/inputs";
import {
    regionPolygons,
    type ZonalFn,
    ZonalStatsParamsSchema,
    zonalStatsNodeSpec,
    zonalStatsRun,
} from "@/computed/ops/zonalStats";
import type { RasterInput } from "@/computed/raster/spatialDataRaster";
import { frameFromMatrix } from "@/spatial_stats/analysisFrame";

/**
 * The zonal-stats op: patches in the analysis frame → polygons in the rasters' array space, the
 * channels and their support, the table joined on the patches' key, and abort between tiles. The
 * GPU reduction is replaced by intraspatial's CPU golden over the whole level, for regions that
 * do not overlap.
 */

const W = 8;
const H = 6;

/** A one-level raster of `f(x, y)`, in 4 × 4 chunks. */
function raster(f: (x: number, y: number) => number): TiledRaster {
    return {
        ms: {
            voxelDims0: [W, H, 1],
            chunkShape: [4, 4, 1],
            levelCount: 1,
            placements: [],
            element: { kind: "scalar" },
            dtype: "f32",
        },
        loader: {
            async getChunk(id) {
                const w = Math.min(4, W - id.x * 4);
                const h = Math.min(4, H - id.y * 4);
                const data = new Float32Array(w * h);
                for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) data[y * w + x] = f(id.x * 4 + x, id.y * 4 + y);
                const tile: Tile = { id, dims: [w, h, 1], element: { kind: "scalar" }, dtype: "f32", data };
                return tile;
            },
        },
    };
}

/** The whole level as one array, row-major. */
async function whole(r: TiledRaster): Promise<Float32Array> {
    const [w, h] = levelVoxelDims(r.ms, 0);
    const out = new Float32Array(w * h);
    const [nx, ny] = chunkCounts(r.ms, 0);
    for (let cy = 0; cy < ny; cy++) {
        for (let cx = 0; cx < nx; cx++) {
            const id = { level: 0, x: cx, y: cy, z: 0 };
            const t = await r.loader.getChunk(id);
            const [[x0, y0]] = chunkArrayBox(r.ms, id);
            for (let y = 0; y < t.dims[1]; y++) {
                for (let x = 0; x < t.dims[0]; x++) out[(y0 + y) * w + x0 + x] = t.data?.[y * t.dims[0] + x] ?? 0;
            }
        }
    }
    return out;
}

/** `zonalStatsTiled`'s contract on the CPU, for regions that do not overlap (one label image). */
const cpuZonal: ZonalFn = async (opts: ZonalTiledOptions) => {
    if (opts.regions.kind !== "polygons") throw new Error("polygons only");
    const base = opts.channels[0].source.ms;
    const [w, h] = levelVoxelDims(base, 0);
    const labels = rasterisePolygonsCpu(opts.regions.polygons, { width: w, height: h });
    const data = await Promise.all(
        opts.channels.map(async (c) => {
            const supports = c.support === undefined ? [] : Array.isArray(c.support) ? c.support : [c.support];
            const values = await whole(c.source);
            if (!supports.length) return { values };
            const support = new Float32Array(values.length);
            for (const s of supports) {
                const d = await whole(s);
                for (let i = 0; i < d.length; i++) if (d[i] !== 0) support[i] = 1;
            }
            return { values, support };
        }),
    );
    const zopts = { regions: opts.regions.polygons.length, bins: opts.bins, channels: opts.channels };
    const histogram = zonalHistogramCpu(labels, data, zopts);
    const quantiles = opts.quantiles ?? [0.5];
    const plan = zonalExactPlan(histogram, quantiles);
    const exact = zonalExactQuantiles(histogram, plan, zonalCollectCpu(labels, data, zopts, histogram, plan));
    for (let i = 1; i <= 3; i++) opts.onTile?.("bin", i, 3);
    const names = opts.channels.map((c, i) => c.name ?? `c${i}`);
    return { histogram, table: zonalTable(histogram, { names, quantiles, exact }), tiles: 3 };
};

/** Array → analysis: ×2, then +10 in x (so a patch at analysis x = 10 starts at column 0). */
const toAnalysis = Array.from(new Matrix4().translate([10, 0, 0]).scale([2, 2, 1]));

function rasterIn(r: TiledRaster, unit = "global units (unit unstated)"): ResolvedInputs[string] {
    const input: RasterInput = {
        raster: r,
        element: "img",
        elementKind: "images",
        channel: { index: 0, name: "c" },
        level: 0,
        toAnalysis,
        unit,
    };
    return { kind: "raster", key: `raster:${Math.random()}`, ...input };
}

const quad = (x0: number, y0: number, x1: number, y1: number) => [x0, y0, x1, y0, x1, y1, x0, y1];
/** The two patches' quads, in the analysis frame. */
const patchGeometry = () => Float32Array.from([...quad(10, 0, 18, 8), ...quad(18, 0, 26, 8)]);

/** Two 4 × 4 px patches side by side, as a patch grid's result, in the analysis frame. */
function patches(): ResolvedInputs[string] {
    return {
        kind: "node",
        key: "patches",
        node: "patches",
        value: {
            size: 2,
            geometry: patchGeometry(),
            columns: { patch_id: ["p0", "p1"] },
        },
    };
}

const ctx = () => ({ signal: new AbortController().signal });

/** A numeric column of a result, as numbers. */
const num = (t: { columns: Record<string, ArrayLike<number> | readonly string[]> }, field: string) =>
    Array.from(t.columns[field] ?? [], Number);

describe("zonal statistics op", () => {
    test("per-patch medians over each patch's pixels, joined on the patch key", async () => {
        // value = column: patch 0 covers columns 0–3, patch 1 columns 4–7
        const inputs: ResolvedInputs = { regions: patches(), col: rasterIn(raster((x) => x)) };
        const params = ZonalStatsParamsSchema.parse({ channels: ["col"], stats: ["median", "count", "min", "max"] });
        const t = await zonalStatsRun(ctx(), inputs, params, cpuZonal);
        expect(t.size).toBe(2);
        expect(t.columns.patch_id).toEqual(["p0", "p1"]);
        expect(num(t, "col_median")).toEqual([1.5, 5.5]);
        expect(num(t, "col_count")).toEqual([16, 16]);
        expect(num(t, "col_min")).toEqual([0, 4]);
        expect(num(t, "col_max")).toEqual([3, 7]);
        expect(Object.keys(t.columns).sort()).toEqual(["col_count", "col_max", "col_median", "col_min", "patch_id"]);
    });

    test("a channel counts only where its support rasters are non-zero", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            col: rasterIn(raster((x) => x)),
            // supported in the top two rows only
            acquired: rasterIn(raster((_, y) => (y < 2 ? 1 : 0))),
        };
        const params = ZonalStatsParamsSchema.parse({
            channels: ["col"],
            stats: ["supported", "supportFraction"],
            support: { col: ["acquired"] },
        });
        const t = await zonalStatsRun(ctx(), inputs, params, cpuZonal);
        expect(num(t, "col_supported")).toEqual([8, 8]);
        expect(num(t, "col_supportFraction")).toEqual([0.5, 0.5]);
    });

    test("a patch under the minimum supported fraction has no statistics, but keeps its counts", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            col: rasterIn(raster((x) => x)),
            // patch 0 (columns 0–3) is supported in its top row only; patch 1 everywhere
            acquired: rasterIn(raster((x, y) => (x >= 4 || y < 1 ? 1 : 0))),
        };
        const params = ZonalStatsParamsSchema.parse({
            channels: ["col"],
            stats: ["median", "supportFraction", "supported"],
            support: { col: ["acquired"] },
            minSupportFraction: 0.5,
        });
        const t = await zonalStatsRun(ctx(), inputs, params, cpuZonal);
        expect(num(t, "col_median")).toEqual([Number.NaN, 5.5]);
        expect(num(t, "col_supportFraction")).toEqual([0.25, 1]);
        expect(num(t, "col_supported")).toEqual([4, 16]);
    });

    test("rasters in another unit than the patches are refused", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            col: rasterIn(
                raster((x) => x),
                "µm",
            ),
            frame: {
                kind: "frame",
                key: "f",
                frame: frameFromMatrix(new Matrix4(), "global units (unit unstated)", ""),
            },
        };
        const params = ZonalStatsParamsSchema.parse({ channels: ["col"] });
        await expect(zonalStatsRun(ctx(), inputs, params, cpuZonal)).rejects.toThrow(/µm/);
    });

    test("an abort stops the run between tiles", async () => {
        const controller = new AbortController();
        const progress: number[] = [];
        const run = zonalStatsRun(
            {
                signal: controller.signal,
                progress: (done) => {
                    progress.push(done);
                    controller.abort(new Error("superseded"));
                },
            },
            { regions: patches(), col: rasterIn(raster((x) => x)) },
            ZonalStatsParamsSchema.parse({ channels: ["col"] }),
            cpuZonal,
        );
        await expect(run).rejects.toThrow(/superseded/);
        expect(progress).toEqual([1]);
    });

    test("the run hands intraspatial its signal, so an abort also cancels the driver's loads", async () => {
        const controller = new AbortController();
        let signal: AbortSignal | undefined;
        await zonalStatsRun(
            { signal: controller.signal },
            { regions: patches(), col: rasterIn(raster((x) => x)) },
            ZonalStatsParamsSchema.parse({ channels: ["col"] }),
            (opts) => {
                signal = opts.signal;
                return cpuZonal(opts);
            },
        );
        expect(signal).toBe(controller.signal);
    });

    test("the regions' key is copied as they have it: numbers stay numbers, to join", async () => {
        const regions = patches();
        if (regions.kind !== "node") throw new Error("not a node");
        const numbered = { ...regions, value: { size: 2, geometry: patchGeometry(), columns: { patch_id: [1, 2] } } };
        const t = await zonalStatsRun(
            ctx(),
            { regions: numbered, col: rasterIn(raster((x) => x)) },
            ZonalStatsParamsSchema.parse({ channels: ["col"] }),
            cpuZonal,
        );
        expect(t.columns.patch_id).toEqual([1, 2]);
    });

    test("no patches is an empty table, not an error", async () => {
        const empty: ResolvedInputs[string] = {
            kind: "node",
            key: "patches",
            node: "patches",
            value: { size: 0, geometry: new Float32Array(0), columns: { patch_id: [] } },
        };
        const t = await zonalStatsRun(
            ctx(),
            { regions: empty, col: rasterIn(raster((x) => x)) },
            ZonalStatsParamsSchema.parse({ channels: ["col"] }),
            cpuZonal,
        );
        expect(t.size).toBe(0);
        expect(t.columns.col_median).toHaveLength(0);
    });

    test("the node writes its columns to the patches' table, keyed like it", () => {
        const spec = zonalStatsNodeSpec({
            id: "stats",
            regionsNode: "patches",
            table: "cells_patches",
            key: "patch_id",
            channels: [
                { port: "collagen", raster: { kind: "raster", region: "r", element: "imc", channel: "Collagen I" } },
            ],
            supportRasters: [
                { port: "acquired", raster: { kind: "raster", region: "r", element: "roi_labels", channel: 0 } },
            ],
            support: { collagen: ["acquired"] },
            stats: ["median", "count"],
        });
        expect(spec.output).toEqual({
            kind: "datasource",
            name: "cells_patches",
            key: "patch_id",
            columns: [
                { field: "collagen_median", datatype: "double" },
                { field: "collagen_count", datatype: "integer" },
            ],
        });
        expect(Object.keys(spec.inputs).sort()).toEqual(["acquired", "collagen", "regions"]);
    });

    /** A raster input read at level 1 of a 9 × 9 → 4 × 4 pyramid, its level 1 declared or not. */
    function coarse(level1?: LevelTransform): ResolvedInputs[string] {
        const r = raster(() => 0);
        const pyramid: TiledRaster = {
            ...r,
            ms: {
                ...r.ms,
                voxelDims0: [9, 9, 1],
                levelCount: 2,
                levelDims: [
                    [9, 9, 1],
                    [4, 4, 1],
                ],
                levelTransforms: [undefined, level1],
            },
        };
        const input = rasterIn(pyramid);
        return input.kind === "raster" ? { ...input, level: 1 } : input;
    }

    const twice: LevelTransform = { scale: [2, 2, 1], translation: [0, 0, 0] };

    test("a run at a coarse level hands intraspatial the regions in level-0 array coordinates", async () => {
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const inputs: ResolvedInputs = { regions: patches(), col: coarse(twice) };
        const params = ZonalStatsParamsSchema.parse({ channels: ["col"] });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        expect(seen?.level).toBe(1);
        // intraspatial places level 1 by its declared transform: the polygons are not adjusted for it
        expect(seen?.regions).toEqual({ kind: "polygons", polygons: regionPolygons(patchGeometry(), toAnalysis) });
    });

    test("rasters placed differently at the level read are refused, though level 0 agrees", async () => {
        // the support declares nothing, so intraspatial would place it by the sizes' ratio, 9 / 4
        const inputs: ResolvedInputs = { regions: patches(), col: coarse(twice), acquired: coarse() };
        const params = ZonalStatsParamsSchema.parse({ channels: ["col"], support: { col: ["acquired"] } });
        await expect(zonalStatsRun(ctx(), inputs, params, cpuZonal)).rejects.toThrow(/not on the same grid/);
    });
});
