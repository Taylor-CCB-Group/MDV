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
import { outputTable } from "@/computed/computedSpec";
import type { ResolvedInputs } from "@/computed/inputs";
import {
    regionPolygons,
    type ZonalFn,
    ZonalStatsParamsSchema,
    zonalStatsNodeSpec,
    zonalStatsRun,
} from "@/computed/ops/zonalStats";
import type { ImageInput } from "@/computed/raster/spatialDataRaster";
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

/** An image of named channels, each `f(x, y)`, on one grid, as a resolved image input. */
function imageIn(
    channels: Record<string, (x: number, y: number) => number>,
    o: {
        unit?: string;
        element?: string;
        elementKind?: "images" | "labels";
        pyramid?: (r: TiledRaster) => TiledRaster;
        planes?: Record<string, number>;
        /** Where its pixels sit; default the shared `toAnalysis`. */
        toAnalysis?: number[];
        /** The coordinate system `toAnalysis` maps into; default the shared one. */
        space?: string;
    } = {},
): ResolvedInputs[string] {
    const rasters = Object.values(channels).map((f) => (o.pyramid ?? ((r) => r))(raster(f)));
    const input: ImageInput = {
        element: o.element ?? "img",
        elementKind: o.elementKind ?? "images",
        channels: Object.keys(channels),
        levelCount: rasters[0].ms.levelCount,
        planes: o.planes ?? {},
        toAnalysis: o.toAnalysis ?? toAnalysis,
        space: o.space ?? "store/global",
        unit: o.unit ?? "global units (unit unstated)",
        channel: (i) => {
            const r = rasters[i];
            if (!r) throw new Error(`no channel ${i}`);
            return r;
        },
    };
    return { kind: "image", key: `image:${Math.random()}`, ...input };
}

/** Params for one image on port `img`. */
const read = (image: Record<string, unknown>, rest: Record<string, unknown> = {}) =>
    ZonalStatsParamsSchema.parse({ images: { img: image }, ...rest });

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
    test("channels picked by OME label, as <image port>_<channel>_<stat> columns joined on the patch key", async () => {
        // value = column: patch 0 covers columns 0–3, patch 1 columns 4–7
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ DNA: () => 1, "Collagen I": (x) => x, Cu: (x) => 10 * x }),
        };
        const params = read(
            { channels: ["Cu", "Collagen I"], acquiredArea: false },
            { stats: ["median", "count", "min", "max"] },
        );
        const t = await zonalStatsRun(ctx(), inputs, params, cpuZonal);
        expect(t.size).toBe(2);
        expect(t.columns.patch_id).toEqual(["p0", "p1"]);
        expect(num(t, "img_collagen_i_median")).toEqual([1.5, 5.5]);
        expect(num(t, "img_cu_median")).toEqual([15, 55]);
        expect(num(t, "img_collagen_i_count")).toEqual([16, 16]);
        expect(num(t, "img_collagen_i_min")).toEqual([0, 4]);
        expect(num(t, "img_collagen_i_max")).toEqual([3, 7]);
        expect(Object.keys(t.columns)).toHaveLength(9);
    });

    test("acquired area is on by default: a pixel counts only where some channel is non-zero", async () => {
        // nothing was acquired below row 1 except in Zn, which is not reported
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ Cu: (x, y) => (y < 2 ? x + 1 : 0), Zn: (_, y) => (y < 2 ? 0 : 0) }),
        };
        const on = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"] }, { stats: ["supported", "supportFraction"] }),
            cpuZonal,
        );
        expect(num(on, "img_cu_supported")).toEqual([8, 8]);
        expect(num(on, "img_cu_supportFraction")).toEqual([0.5, 0.5]);
        const off = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], acquiredArea: false }, { stats: ["supported", "supportFraction"] }),
            cpuZonal,
        );
        expect(num(off, "img_cu_supported")).toEqual([16, 16]);
    });

    test("a channel not reported still makes the acquired area where it is non-zero", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ Cu: (x, y) => (y < 2 ? x + 1 : 0), Zn: (_, y) => (y < 3 ? 5 : 0) }),
        };
        const t = await zonalStatsRun(ctx(), inputs, read({ channels: ["Cu"] }, { stats: ["supported"] }), cpuZonal);
        expect(num(t, "img_cu_supported")).toEqual([12, 12]);
    });

    test("the acquired area of many channels reaches intraspatial as one support raster", async () => {
        let seen: ZonalTiledOptions | undefined;
        const channels = Object.fromEntries(["a", "b", "c", "d"].map((n) => [n, (x: number) => x]));
        await zonalStatsRun(
            ctx(),
            { regions: patches(), img: imageIn(channels) },
            read({ channels: ["a", "b"] }),
            async (opts) => {
                seen = opts;
                return cpuZonal(opts);
            },
        );
        const supports = seen?.channels.map((c) => c.support);
        expect(supports?.map((s) => (Array.isArray(s) ? s.length : s ? 1 : 0))).toEqual([1, 1]);
        // one raster, shared by every channel that counts in the same place
        const first = (s: unknown) => (Array.isArray(s) ? s[0] : s);
        expect(first(supports?.[0])).toBe(first(supports?.[1]));
    });

    test("a mask, the acquired area and a channel's support channels must all hold", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            // acquired (any channel ≠ 0) in rows 0–2
            img: imageIn({ Cu: (x, y) => (y < 3 ? x + 1 : 0), Fe: (_, y) => (y < 1 ? 1 : 0) }),
            // tissue in columns 0–1 and 4–5 of each patch
            tissue: imageIn({ labels: (x) => (x % 4 < 2 ? 7 : 0) }, { element: "tissue", elementKind: "labels" }),
        };
        const stats = { stats: ["supported"] };
        const masked = await zonalStatsRun(ctx(), inputs, read({ channels: ["Cu"], mask: "tissue" }, stats), cpuZonal);
        expect(num(masked, "img_cu_supported")).toEqual([6, 6]);
        const maskOnly = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], mask: "tissue", acquiredArea: false }, stats),
            cpuZonal,
        );
        expect(num(maskOnly, "img_cu_supported")).toEqual([8, 8]);
        // Fe as Cu's support: row 0 only
        const all = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], mask: "tissue", support: { Cu: ["Fe"] } }, stats),
            cpuZonal,
        );
        expect(num(all, "img_cu_supported")).toEqual([2, 2]);
    });

    test("another image as a mask counts where any of its channels is non-zero: its acquired area", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ Cu: (x) => x + 1 }),
            // acquired in columns 0 and 1 of each patch, by different channels
            imc: imageIn({ A: (x) => (x % 4 === 0 ? 3 : 0), B: (x) => (x % 4 === 1 ? 0.5 : 0) }, { element: "imc" }),
        };
        const t = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], mask: "imc", acquiredArea: false }, { stats: ["supported"] }),
            cpuZonal,
        );
        expect(num(t, "img_cu_supported")).toEqual([8, 8]);
    });

    test("a mask at another scale is placed by its transformation, sampled at pixel centres", async () => {
        // the mask's pixels are twice the image's, from the same origin: mask column u covers
        // image columns 2u and 2u + 1, so u = 0 and 2 cover image columns 0–1 and 4–5
        const coarse = Array.from(new Matrix4().translate([10, 0, 0]).scale([4, 4, 1]));
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ Cu: (x) => x + 1 }),
            tissue: imageIn(
                { labels: (u) => (u === 0 || u === 2 ? 1 : 0) },
                { element: "tissue", elementKind: "labels", toAnalysis: coarse },
            ),
        };
        const t = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], mask: "tissue", acquiredArea: false }, { stats: ["supported", "median"] }),
            cpuZonal,
        );
        expect(num(t, "img_cu_supported")).toEqual([8, 8]);
        // Cu = column + 1 over columns 0–1, then 4–5
        expect(num(t, "img_cu_median")).toEqual([1.5, 5.5]);
    });

    test("a mask in another coordinate system or unit is refused, not placed", async () => {
        const run = (tissue: ResolvedInputs[string]) =>
            zonalStatsRun(
                ctx(),
                { regions: patches(), img: imageIn({ Cu: (x) => x }), tissue },
                read({ channels: ["Cu"], mask: "tissue" }),
                cpuZonal,
            );
        await expect(run(imageIn({ t: () => 1 }, { element: "tissue", space: "other/global" }))).rejects.toThrow(
            /tissue is not in img's coordinate system/,
        );
        await expect(run(imageIn({ t: () => 1 }, { element: "tissue", unit: "µm" }))).rejects.toThrow(
            /tissue is in µm, but img is in/,
        );
    });

    test("a placed mask reads only the mask chunks under pixel centres, a few at a time", async () => {
        // mask pixels an eighth of the image's: one 4 × 4 image tile spans 8 × 8 mask chunks, but
        // its 16 pixel centres fall in 16 of them
        let inFlight = 0;
        let most = 0;
        let reads = 0;
        const big: TiledRaster = {
            ms: { ...raster(() => 1).ms, voxelDims0: [64, 64, 1] },
            loader: {
                async getChunk(id) {
                    reads++;
                    most = Math.max(most, ++inFlight);
                    await new Promise((r) => setTimeout(r, 1));
                    inFlight--;
                    const data = new Float32Array(16).fill(1);
                    return { id, dims: [4, 4, 1], element: { kind: "scalar" }, dtype: "f32", data };
                },
            },
        };
        const fine = Array.from(new Matrix4().translate([10, 0, 0]).scale([0.25, 0.25, 1]));
        const tissueIn = imageIn({ t: () => 1 }, { element: "tissue", toAnalysis: fine });
        if (tissueIn.kind !== "image") throw new Error("not an image");
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ c: () => 1 }),
            tissue: { ...tissueIn, channel: () => big },
        };
        const params = read({ channels: ["c"], mask: "tissue", acquiredArea: false });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        const support = seen?.channels[0].support;
        const [placed]: readonly TiledRaster[] = support === undefined ? [] : [support].flat();
        const tile = await placed.loader.getChunk({ level: 0, x: 0, y: 0, z: 0 });
        expect(Array.from(tile.data ?? [])).toEqual(new Array(16).fill(1));
        expect(reads).toBe(16);
        expect(most).toBeLessThanOrEqual(8);
    });

    test("a mask shifted by half its pixel is sampled at the image pixels' centres", async () => {
        // same pixel size, shifted right by one analysis unit (half a pixel): image column x's
        // centre lands in mask column x, so the mask is read as if unshifted
        const shifted = Array.from(new Matrix4().translate([11, 0, 0]).scale([2, 2, 1]));
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ Cu: (x) => x + 1 }),
            tissue: imageIn({ t: (x) => (x === 1 ? 1 : 0) }, { element: "tissue", toAnalysis: shifted }),
        };
        const t = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["Cu"], mask: "tissue", acquiredArea: false }, { stats: ["supported", "min"] }),
            cpuZonal,
        );
        expect(num(t, "img_cu_supported")).toEqual([4, 0]);
        expect(num(t, "img_cu_min")[0]).toBe(2);
    });

    test("a patch under the minimum supported fraction has no statistics, but keeps its counts", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            // patch 0 (columns 0–3) was acquired in its top row only; patch 1 everywhere
            img: imageIn({ c: (x, y) => (x >= 4 || y < 1 ? x + 1 : 0) }),
        };
        const params = read(
            { channels: ["c"] },
            { stats: ["median", "supportFraction", "supported"], minSupportFraction: 0.5 },
        );
        const t = await zonalStatsRun(ctx(), inputs, params, cpuZonal);
        expect(num(t, "img_c_median")).toEqual([Number.NaN, 6.5]);
        expect(num(t, "img_c_supportFraction")).toEqual([0.25, 1]);
        expect(num(t, "img_c_supported")).toEqual([4, 16]);
        // with nothing restricting where it counts, nothing is gated
        const everywhere = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: ["c"], acquiredArea: false }, { stats: ["median"], minSupportFraction: 0.5 }),
            cpuZonal,
        );
        expect(num(everywhere, "img_c_median")[0]).not.toBeNaN();
    });

    test("a channel the image does not have fails by name", async () => {
        const inputs: ResolvedInputs = { regions: patches(), img: imageIn({ Cu: (x) => x, Fe: (x) => x }) };
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: ["Zn"] }), cpuZonal)).rejects.toThrow(
            /No channel "Zn" in img; the channels are Cu, Fe/,
        );
        await expect(
            zonalStatsRun(ctx(), inputs, read({ channels: ["Cu"], support: { Cu: ["Mg"] } }), cpuZonal),
        ).rejects.toThrow(/No channel "Mg"/);
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: [2] }), cpuZonal)).rejects.toThrow(/no channel 2/);
        // an index only where the label cannot name the channel: Cu is named Cu, not 0
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: [0] }), cpuZonal)).rejects.toThrow(
            /channel 0 of img is "Cu": pick it by its label/,
        );
    });

    test("with no patches, the channels and their support are still checked", async () => {
        const empty: ResolvedInputs[string] = {
            kind: "node",
            key: "patches",
            node: "patches",
            value: { size: 0, geometry: new Float32Array(0), columns: { patch_id: [] } },
        };
        const inputs: ResolvedInputs = { regions: empty, img: imageIn({ Cu: (x) => x, Fe: (x) => x }) };
        await expect(
            zonalStatsRun(ctx(), inputs, read({ channels: ["Cu"], support: { Cu: ["Zn"] } }), cpuZonal),
        ).rejects.toThrow(/No channel "Zn"/);
    });

    test("a repeated label is picked by index, and named by it", async () => {
        const img = imageIn({ DNA: (x) => x, Cu: (x) => x });
        if (img.kind !== "image") throw new Error("not an image");
        const inputs: ResolvedInputs = { regions: patches(), img: { ...img, channels: ["DNA", "DNA"] } };
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: ["DNA"] }), cpuZonal)).rejects.toThrow(
            /names several channels/,
        );
        const t = await zonalStatsRun(
            ctx(),
            inputs,
            read({ channels: [1], acquiredArea: false }, { stats: ["median"] }),
            cpuZonal,
        );
        expect(num(t, "img_1_median")).toEqual([1.5, 5.5]);
    });

    test("two channels that would name one column are refused: a numeric label and an index", async () => {
        const img = imageIn({ a: (x) => x, b: (x) => x, c: (x) => x });
        if (img.kind !== "image") throw new Error("not an image");
        // channel 0 is labelled "2"; channel 2 shares its label with channel 1, so it goes by index
        const inputs: ResolvedInputs = { regions: patches(), img: { ...img, channels: ["2", "DNA", "DNA"] } };
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: ["2", 2] }), cpuZonal)).rejects.toThrow(
            /"2" and 2 would both make img_2/,
        );
    });

    test("one image a node: a params entry with no image input, or a second image, is refused", async () => {
        const inputs: ResolvedInputs = { regions: patches(), img: imageIn({ c: (x) => x }) };
        await expect(
            zonalStatsRun(
                ctx(),
                inputs,
                ZonalStatsParamsSchema.parse({ images: { other: { channels: ["c"] } } }),
                cpuZonal,
            ),
        ).rejects.toThrow(/"other", which is not an image input/);
        await expect(
            zonalStatsRun(ctx(), { ...inputs, more: imageIn({ c: (x) => x }) }, read({ channels: ["c"] }), cpuZonal),
        ).rejects.toThrow(/"more" is a second/);
        expect(() =>
            ZonalStatsParamsSchema.parse({ images: { a: { channels: ["c"] }, b: { channels: ["c"] } } }),
        ).toThrow(/exactly one image/);
        // a port with no name could hide a second image beside a mask of no name
        expect(ZonalStatsParamsSchema.safeParse({ images: { "": { channels: ["c"] } } }).success).toBe(false);
        expect(ZonalStatsParamsSchema.safeParse({ images: { img: { channels: ["c"], mask: "" } } }).success).toBe(
            false,
        );
    });

    test("an image or mask with several z or t planes is refused, not read at its first", async () => {
        const flat = imageIn({ c: (x) => x }, { planes: { t: 1, z: 1 } });
        const stack = imageIn({ c: (x) => x }, { planes: { t: 1, z: 4 } });
        const tissue = imageIn({ t: () => 1 }, { element: "tissue", planes: { t: 3 } });
        const ok = await zonalStatsRun(ctx(), { regions: patches(), img: flat }, read({ channels: ["c"] }), cpuZonal);
        expect(ok.size).toBe(2);
        await expect(
            zonalStatsRun(ctx(), { regions: patches(), img: stack }, read({ channels: ["c"] }), cpuZonal),
        ).rejects.toThrow(/img has 4 z planes/);
        await expect(
            zonalStatsRun(
                ctx(),
                { regions: patches(), img: flat, tissue },
                read({ channels: ["c"], mask: "tissue" }),
                cpuZonal,
            ),
        ).rejects.toThrow(/tissue has 3 t planes/);
    });

    test("an image in another unit than the patches is refused", async () => {
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ c: (x) => x }, { unit: "µm" }),
            frame: {
                kind: "frame",
                key: "f",
                frame: frameFromMatrix(new Matrix4(), "global units (unit unstated)", ""),
            },
        };
        await expect(zonalStatsRun(ctx(), inputs, read({ channels: ["c"] }), cpuZonal)).rejects.toThrow(/µm/);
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
            { regions: patches(), img: imageIn({ c: (x) => x }) },
            read({ channels: ["c"] }),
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
            { regions: patches(), img: imageIn({ c: (x) => x }) },
            read({ channels: ["c"] }),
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
            { regions: numbered, img: imageIn({ c: (x) => x }) },
            read({ channels: ["c"] }),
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
            { regions: empty, img: imageIn({ c: (x) => x }) },
            read({ channels: ["c"] }, { stats: ["median"] }),
            cpuZonal,
        );
        expect(t.size).toBe(0);
        expect(Object.keys(t.columns).sort()).toEqual(["img_c_median", "patch_id"]);
        expect(t.columns.img_c_median).toHaveLength(0);
    });

    test("the node reads one image on a port named after it, and writes its columns to the patches' table", () => {
        const spec = zonalStatsNodeSpec({
            id: "stats",
            regionsNode: "patches",
            table: "cells_patches",
            key: "patch_id",
            image: { region: "r", element: "imc_processed" },
            channels: ["Collagen I"],
            mask: { region: "r", element: "roi_labels" },
            stats: ["median", "count"],
        });
        expect(spec.opVersion).toBe(2);
        expect(spec.inputs).toEqual({
            regions: { kind: "node", node: "patches" },
            imc_processed: { kind: "image", region: "r", element: "imc_processed" },
            roi_labels: { kind: "image", region: "r", element: "roi_labels" },
        });
        expect(ZonalStatsParamsSchema.parse(spec.params).images).toEqual({
            imc_processed: { channels: ["Collagen I"], acquiredArea: true, mask: "roi_labels", support: {}, valid: {} },
        });
        expect(spec.output).toEqual({
            kind: "datasource",
            name: "cells_patches",
            key: "patch_id",
            columns: [
                { field: "imc_processed_collagen_i_median", datatype: "double" },
                { field: "imc_processed_collagen_i_count", datatype: "integer" },
            ],
        });
    });

    test("above level 0 the node and its columns are named as a coarse preview, with the same fields", () => {
        const spec = zonalStatsNodeSpec({
            id: "stats",
            regionsNode: "patches",
            table: "cells_patches",
            key: "patch_id",
            image: { region: "r", element: "laicpmsi" },
            channels: ["Cu"],
            level: 2,
            stats: ["median"],
        });
        expect(spec.label).toMatch(/coarse preview/);
        expect(spec.output).toMatchObject({
            columns: [
                { field: "laicpmsi_cu_median", name: "laicpmsi_cu_median (coarse preview, pyramid level 2)" },
                // samples with fewer levels are read finer: each says which level it was read at
                { field: "laicpmsi_level", datatype: "integer" },
            ],
        });
        const full = zonalStatsNodeSpec({
            id: "stats",
            regionsNode: "patches",
            table: "cells_patches",
            key: "patch_id",
            image: { region: "r", element: "laicpmsi" },
            channels: ["Cu"],
            stats: ["median"],
        });
        expect(outputTable(full)?.columns.map((c) => c.field)).toEqual(["laicpmsi_cu_median"]);
    });

    /** A 9 × 9 → 4 × 4 pyramid, its level 1 declared or not. */
    const pyramid =
        (level1?: LevelTransform) =>
        (r: TiledRaster): TiledRaster => ({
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
        });

    const twice: LevelTransform = { scale: [2, 2, 1], translation: [0, 0, 0] };

    test("a mask level is chosen by both axes: none coarser than the image's pixels in either", async () => {
        // mask pixels half the image's; its level 1 is 2× in x but 8× in y, too coarse in y
        const levels: number[] = [];
        const tall: LevelTransform = { scale: [2, 8, 1], translation: [0, 0, 0] };
        const recorded = (r: TiledRaster): TiledRaster => {
            const p = pyramid(tall)(r);
            return {
                ...p,
                loader: {
                    getChunk: (id, o) => {
                        levels.push(id.level);
                        return p.loader.getChunk(id, o);
                    },
                },
            };
        };
        const half = Array.from(new Matrix4().translate([10, 0, 0]).scale([1, 1, 1]));
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ c: () => 1 }),
            tissue: imageIn({ t: () => 1 }, { element: "tissue", toAnalysis: half, pyramid: recorded }),
        };
        const params = read({ channels: ["c"], mask: "tissue", acquiredArea: false });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        const support = seen?.channels[0].support;
        const [placed]: readonly TiledRaster[] = support === undefined ? [] : [support].flat();
        await placed.loader.getChunk({ level: 0, x: 0, y: 0, z: 0 });
        expect(levels.length).toBeGreaterThan(0);
        expect(new Set(levels)).toEqual(new Set([0]));
    });

    test("a run at a coarse level hands intraspatial the regions in level-0 array coordinates", async () => {
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ c: () => 1 }, { pyramid: pyramid(twice) }),
        };
        const params = read({ channels: ["c"] }, { level: 1 });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        expect(seen?.level).toBe(1);
        // intraspatial places level 1 by its declared transform: the polygons are not adjusted for it
        expect(seen?.regions).toEqual({ kind: "polygons", polygons: regionPolygons(patchGeometry(), toAnalysis) });
    });

    test("a mask placed differently at the level read is placed onto the image's pixels, not refused", async () => {
        // the mask declares nothing, so its level 1 sits by the sizes' ratio, 9 / 4, not the image's 2
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const image = imageIn({ c: () => 1 }, { pyramid: pyramid(twice) });
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: image,
            tissue: imageIn({ t: () => 1 }, { element: "tissue", pyramid: pyramid() }),
        };
        const params = read({ channels: ["c"], mask: "tissue", acquiredArea: false }, { level: 1 });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        // one support raster, on the image's grid at the level read
        const support = seen?.channels[0].support;
        const supports: readonly TiledRaster[] = support === undefined ? [] : [support].flat();
        expect(supports).toHaveLength(1);
        const placed = supports[0];
        expect(image.kind === "image" && placed.ms).toBe(image.kind === "image" && image.channel(0).ms);
        const tile = await placed.loader.getChunk({ level: 1, x: 0, y: 0, z: 0 });
        expect(tile.dims).toEqual([4, 4, 1]);
    });

    test("an image whose pyramid stops sooner than the level asked for is read at its coarsest level", async () => {
        // samples' pyramids end when small enough, so they have different level counts
        let seen: ZonalTiledOptions | undefined;
        const capture: ZonalFn = async (opts) => {
            seen = opts;
            throw new Error("captured");
        };
        const inputs: ResolvedInputs = {
            regions: patches(),
            img: imageIn({ c: () => 1 }, { pyramid: pyramid(twice) }),
            tissue: imageIn({ t: () => 1 }, { element: "tissue", pyramid: pyramid(twice) }),
        };
        const params = read({ channels: ["c"], mask: "tissue", acquiredArea: false }, { level: 3 });
        await expect(zonalStatsRun(ctx(), inputs, params, capture)).rejects.toThrow("captured");
        expect(seen?.level).toBe(1);
        // the mask lies on the image's pixels at that level, so it is read as it is
        const support = seen?.channels[0].support;
        const supports: readonly TiledRaster[] = support === undefined ? [] : [support].flat();
        expect(supports[0]).toBe(inputs.tissue.kind === "image" && inputs.tissue.channel(0));
    });

    test("above level 0, each region records the level its image was read at", async () => {
        // two levels over the fixture's own pixels, which the golden reads at level 0
        const twoLevels = (r: TiledRaster): TiledRaster => ({
            ...r,
            ms: {
                ...r.ms,
                levelCount: 2,
                levelDims: [
                    [W, H, 1],
                    [W / 2, H / 2, 1],
                ],
                levelTransforms: [undefined, twice],
            },
        });
        const inputs: ResolvedInputs = { regions: patches(), img: imageIn({ c: () => 1 }, { pyramid: twoLevels }) };
        const atLevel0: ZonalFn = (opts) => cpuZonal({ ...opts, level: 0 });
        const asked = await zonalStatsRun(ctx(), inputs, read({ channels: ["c"] }, { level: 3 }), atLevel0);
        expect(num(asked, "img_level")).toEqual([1, 1]);
        const full = await zonalStatsRun(ctx(), inputs, read({ channels: ["c"] }), atLevel0);
        expect(full.columns).not.toHaveProperty("img_level");
    });
});
