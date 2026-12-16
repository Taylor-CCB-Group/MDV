import { Matrix4 } from "@math.gl/core";
import { chunkCounts, levelToLevel0 } from "intraspatial/datasource/multiscale";
import { describe, expect, test } from "vitest";
import { loadOmeZarrMultiscalesFromStore } from "zarrextra";
import { pixelSourceRaster } from "@/computed/raster/pixelSourceRaster";
import { type RasterElementLike, RasterSources, type ZarrStore } from "@/computed/raster/spatialDataRaster";

/**
 * The SpatialData image → intraspatial `TiledRaster` adapter, against a small synthetic OME-Zarr
 * (zarr v3, uncompressed) read through zarrextra, as the app reads real stores.
 */

const encoder = new TextEncoder();

/** A `c, y, x` uint16 image, value `100·c + 10·y + x`, as a two-level OME-Zarr in memory. */
function syntheticStore(channels: number, height: number, width: number, chunk: number): ZarrStore {
    const files = new Map<string, Uint8Array>();
    const json = (path: string, v: unknown) => files.set(path, encoder.encode(JSON.stringify(v)));
    const levels = [
        [height, width],
        [Math.floor(height / 2), Math.floor(width / 2)],
    ];
    json("/zarr.json", {
        zarr_format: 3,
        node_type: "group",
        attributes: {
            ome: {
                version: "0.5",
                multiscales: [
                    {
                        axes: [
                            { name: "c", type: "channel" },
                            { name: "y", type: "space" },
                            { name: "x", type: "space" },
                        ],
                        datasets: levels.map((_, l) => ({
                            path: `s${l}`,
                            coordinateTransformations: [{ type: "scale", scale: [1, 2 ** l, 2 ** l] }],
                        })),
                    },
                ],
            },
        },
    });
    for (const [l, [h, w]] of levels.entries()) {
        json(`/s${l}/zarr.json`, {
            zarr_format: 3,
            node_type: "array",
            shape: [channels, h, w],
            data_type: "uint16",
            chunk_grid: { name: "regular", configuration: { chunk_shape: [channels, chunk, chunk] } },
            chunk_key_encoding: { name: "default", configuration: { separator: "/" } },
            fill_value: 0,
            codecs: [{ name: "bytes", configuration: { endian: "little" } }],
            dimension_names: ["c", "y", "x"],
        });
        // every chunk is stored whole; zarr pads edge chunks
        for (let cy = 0; cy * chunk < h; cy++) {
            for (let cx = 0; cx * chunk < w; cx++) {
                const data = new Uint16Array(channels * chunk * chunk);
                for (let c = 0; c < channels; c++) {
                    for (let y = 0; y < chunk; y++) {
                        for (let x = 0; x < chunk; x++) {
                            const gy = cy * chunk + y;
                            const gx = cx * chunk + x;
                            if (gy < h && gx < w) data[(c * chunk + y) * chunk + x] = 100 * c + 10 * gy + gx + l * 1000;
                        }
                    }
                }
                files.set(`/s${l}/c/0/${cy}/${cx}`, new Uint8Array(data.buffer));
            }
        }
    }
    return { get: async (key: string) => files.get(key) };
}

describe("SpatialData image → TiledRaster", () => {
    test("one channel's tiles at their real extent, with raw values", async () => {
        const levels = await loadOmeZarrMultiscalesFromStore(syntheticStore(3, 7, 9, 4));
        const raster = pixelSourceRaster(levels, { channel: 2 });
        expect(raster.ms.voxelDims0).toEqual([9, 7, 1]);
        expect(raster.ms.chunkShape).toEqual([4, 4, 1]);
        expect(raster.ms.levelCount).toBe(2);
        expect(raster.ms.levelDims).toEqual([
            [9, 7, 1],
            [4, 3, 1],
        ]);
        expect(chunkCounts(raster.ms, 0)).toEqual([3, 2, 1]);

        const corner = await raster.loader.getChunk({ level: 0, x: 0, y: 0, z: 0 });
        expect(corner.dims).toEqual([4, 4, 1]);
        expect(corner.data?.[0]).toBe(200);
        expect(corner.data?.[4 + 3]).toBe(200 + 10 + 3);

        // the bottom-right chunk holds 1 × 3 pixels of the 9 × 7 image, not a padded 4 × 4
        const edge = await raster.loader.getChunk({ level: 0, x: 2, y: 1, z: 0 });
        expect(edge.dims).toEqual([1, 3, 1]);
        expect(Array.from(edge.data ?? [])).toEqual([248, 258, 268]);

        const coarse = await raster.loader.getChunk({ level: 1, x: 0, y: 0, z: 0 });
        expect(coarse.dims).toEqual([4, 3, 1]);
        expect(coarse.data?.[0]).toBe(1200);
    });

    test("a chunk read passes the driver's signal to the pixel source", async () => {
        const signals: (AbortSignal | undefined)[] = [];
        const level = {
            labels: ["y", "x"],
            tileSize: 2,
            shape: [2, 2],
            getTile: async (props: { signal?: AbortSignal }) => {
                signals.push(props.signal);
                return { data: new Float32Array(4), width: 2, height: 2 };
            },
        };
        const controller = new AbortController();
        await pixelSourceRaster([level]).loader.getChunk({ level: 0, x: 0, y: 0, z: 0 }, { signal: controller.signal });
        expect(signals).toEqual([controller.signal]);
    });

    test("a channel the image does not have is an error", async () => {
        const levels = await loadOmeZarrMultiscalesFromStore(syntheticStore(2, 4, 4, 4));
        expect(() => pixelSourceRaster(levels, { channel: 2 })).toThrow(/2 channel/);
    });

    test("an image resolves with its channel labels, levels and frame, and its channels are kept together", async () => {
        const store = syntheticStore(2, 4, 4, 4);
        let loads = 0;
        const sources = new RasterSources(async (s) => {
            loads++;
            return loadOmeZarrMultiscalesFromStore(s);
        }, 1);
        const image: RasterElementLike = {
            getStore: () => store,
            getTransformation: () => ({
                ok: true,
                value: {
                    toMatrix: () => new Matrix4().translate([10, 0, 0]),
                    output: { name: "global", axes: [{ name: "x", unit: "millimeter" }] },
                },
            }),
            channels: [{ label: "Collagen I" }, {}],
        };
        const labels: RasterElementLike = {
            getStore: () => syntheticStore(1, 4, 4, 4),
            getTransformation: () => ({ ok: true, value: { toMatrix: () => new Matrix4() } }),
        };
        const sdata = { images: { img: image }, labels: { roi: labels } };
        const a = await sources.image(sdata, "store.zarr", "global", "img");
        expect(a.element).toBe("img");
        expect(a.elementKind).toBe("images");
        expect(a.channels).toEqual(["Collagen I", undefined]);
        expect(a.levelCount).toBe(2);
        expect(a.unit).toBe("µm");
        // array → global (translate 10 mm) → µm
        expect(new Matrix4(a.toAnalysis).transformAsPoint([0, 0, 0])).toEqual([10000, 0, 0]);
        expect((await a.channel(1).loader.getChunk({ level: 0, x: 0, y: 0, z: 0 })).data?.[0]).toBe(100);
        expect(a.channel(1)).toBe(a.channel(1));
        expect(() => a.channel(2)).toThrow(/2 channel/);

        // both channels in use do not push each other out, though one image fits
        const b = await sources.image(sdata, "store.zarr", "global", "img");
        expect(b.channel(0)).toBe(a.channel(0));
        expect(b.channel(1)).toBe(a.channel(1));
        expect(loads).toBe(1);

        const roi = await sources.image(sdata, "store.zarr", "global", "roi");
        expect(roi.elementKind).toBe("labels");
        expect(roi.channels).toEqual([undefined]);
        await expect(sources.image(sdata, "store.zarr", "global", "nope")).rejects.toThrow(
            /No image or labels element "nope"/,
        );
        // a name that is both cannot say which it means: refused, not read as the image
        const both = { images: { roi: image }, labels: { roi: labels } };
        await expect(sources.image(both, "other.zarr", "global", "roi")).rejects.toThrow(
            /"roi" is both an image and a labels element/,
        );
    });

    test("an image whose coordinate system states no unit is in the unit of its region's frame", async () => {
        // as cg's stores: the image scaled to µm, but its system's unit left as SpatialData's "unit"
        const element = (unit: string | undefined): RasterElementLike => ({
            getStore: () => syntheticStore(1, 4, 4, 4),
            getTransformation: () => ({
                ok: true,
                value: {
                    toMatrix: () => new Matrix4().scale([0.325, 0.325, 1]),
                    output: { name: "global", axes: [{ name: "x", unit }] },
                },
            }),
        });
        const sources = new RasterSources(loadOmeZarrMultiscalesFromStore);
        const at = (a: { toAnalysis: readonly number[] }) => new Matrix4(a.toAnalysis).transformAsPoint([100, 0, 0])[0];
        const sdata = { images: { unstated: element("unit"), missing: element(undefined), pixel: element("pixel") } };

        // the viewer draws the region's cells and the store's images in one system, so it is in the
        // unit the region's frame is in: taken as it is, not scaled again
        const um = await sources.image(sdata, "store.zarr", "global", "unstated", "µm");
        expect(um.unit).toBe("µm");
        expect(at(um)).toBeCloseTo(32.5);
        const absent = await sources.image(sdata, "store.zarr", "global", "missing", "µm");
        expect(absent.unit).toBe("µm");
        const mm = await sources.image(sdata, "store.zarr", "global", "unstated", "millimeter");
        expect(mm.unit).toBe("µm");
        expect(at(mm)).toBeCloseTo(32500);

        // a region frame that is no length, or none, leaves it unstated; a stated unit stands
        for (const regionUnit of [undefined, "data units", "global units (unit unstated)"]) {
            const a = await sources.image(sdata, "store.zarr", "global", "unstated", regionUnit);
            expect(a.unit).toBe("global units (unit unstated)");
            expect(at(a)).toBeCloseTo(32.5);
        }
        expect((await sources.image(sdata, "store.zarr", "global", "pixel", "µm")).unit).toBe("global units (pixel)");
    });

    test("an image declares the planes of its axes other than x, y and c", async () => {
        const level = (shape: number[]) => ({
            labels: ["t", "c", "z", "y", "x"],
            tileSize: 4,
            shape,
            getTile: async () => ({ data: new Float32Array(16), width: 4, height: 4 }),
        });
        const sources = new RasterSources(async () => [level([2, 3, 5, 4, 4])]);
        const element: RasterElementLike = {
            getStore: () => ({ get: async () => undefined }),
            getTransformation: () => ({ ok: true, value: { toMatrix: () => new Matrix4() } }),
            channels: [{ label: "a" }, { label: "b" }, { label: "c" }],
        };
        const stack = await sources.image({ images: { stack: element } }, "s.zarr", "global", "stack");
        expect(stack.planes).toEqual({ t: 2, z: 5 });
        expect(stack.channels).toEqual(["a", "b", "c"]);
        // a c, y, x image has no other planes
        const flat = await new RasterSources(loadOmeZarrMultiscalesFromStore).image(
            { images: { flat: { ...element, getStore: () => syntheticStore(3, 4, 4, 4) } } },
            "f.zarr",
            "global",
            "flat",
        );
        expect(flat.planes).toEqual({});
    });

    test("a pyramid that failed to load is loaded again by the next run", async () => {
        const store = syntheticStore(1, 4, 4, 4);
        let loads = 0;
        const sources = new RasterSources(async (s) => {
            loads++;
            if (loads === 1) throw new Error("network");
            return loadOmeZarrMultiscalesFromStore(s);
        });
        const image: RasterElementLike = {
            getStore: () => store,
            getTransformation: () => ({ ok: true, value: { toMatrix: () => new Matrix4() } }),
            channels: [{ label: "c" }],
        };
        const sdata = { images: { img: image } };
        await expect(sources.image(sdata, "store.zarr", "global", "img")).rejects.toThrow("network");
        const r = await sources.image(sdata, "store.zarr", "global", "img");
        expect(r.levelCount).toBe(2);
        expect(loads).toBe(2);
    });

    test("a pyramid's levels are placed where its multiscales declare them, if they do", async () => {
        const sources = new RasterSources(loadOmeZarrMultiscalesFromStore);
        const multiscales = (level1: object[] | undefined) => [
            {
                axes: [
                    { name: "c", type: "channel" },
                    { name: "y", type: "space" },
                    { name: "x", type: "space" },
                ],
                datasets: [
                    { path: "0", coordinateTransformations: [{ type: "scale", scale: [1, 1, 1] }] },
                    { path: "1", ...(level1 && { coordinateTransformations: level1 }) },
                ],
            },
        ];
        const image = (name: string, level1: object[] | undefined): RasterElementLike => ({
            getStore: () => syntheticStore(1, 4, 4, 4),
            getTransformation: () => ({ ok: true, value: { toMatrix: () => new Matrix4() } }),
            channels: [{ label: "c" }],
            attrs: { multiscales: multiscales(level1), name },
        });
        const declared = [
            { type: "scale", scale: [1, 2, 2] },
            { type: "translation", translation: [0, 0.5, 0.5] },
        ];
        const sdata = { images: { placed: image("placed", declared), silent: image("silent", undefined) } };
        const placed = await sources.image(sdata, "a.zarr", "global", "placed");
        expect(levelToLevel0(placed.channel(0).ms, 1)).toEqual({ scale: [2, 2, 1], translation: [0.5, 0.5, 0] });
        // a level that declares nothing keeps the ratio of the levels' sizes
        const silent = await sources.image(sdata, "b.zarr", "global", "silent");
        expect(silent.channel(0).ms.levelTransforms?.[1]).toBeUndefined();
    });
});
