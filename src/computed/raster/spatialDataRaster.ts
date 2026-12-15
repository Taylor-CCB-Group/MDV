import { Matrix4 } from "@math.gl/core";
import { levelTransformsFromNgff } from "intraspatial/datasource";
import type { TiledRaster } from "intraspatial/gpu/spatial/zonalTiled";
import { micrometresPer } from "intraspatial/spatial/ngffTransform";
import type { loadOmeZarrMultiscalesFromStore } from "zarrextra";
import { type PixelSourceLike, pixelSourceRaster } from "./pixelSourceRaster";

/** The bits of an sd.js transformation this needs. */
type Transformation = {
    toMatrix(): Matrix4;
    readonly output?: { name: string; axes?: readonly { name: string; unit?: string }[] };
};
type TransformResult = { ok: true; value: Transformation } | { ok: false; error: unknown };

/** A zarrita store, as sd.js elements hand them out and zarrextra reads them. */
export type ZarrStore = Parameters<typeof loadOmeZarrMultiscalesFromStore>[0];

/** The bits of an sd.js raster element (image or labels) this needs; structural, for tests. */
export type RasterElementLike = {
    getStore(): ZarrStore;
    getTransformation(cs?: string): TransformResult;
    getTransformationForLevel?(
        level: number,
        cs?: string,
    ): { element: TransformResult; dataset: { toMatrix(): Matrix4 } } | undefined;
    /** omero channels, for an image. */
    readonly channels?: readonly { label?: string }[];
    /** The element's zarr attributes: its OME-NGFF multiscales declare where each level sits. */
    readonly attrs?: unknown;
};

export type SpatialDataRasters = {
    images?: Record<string, RasterElementLike>;
    labels?: Record<string, RasterElementLike>;
};

/**
 * An image input, resolved: an image or labels element, the facts it declares (its channels,
 * levels and placement), and its channels as `TiledRaster`s. What to read of it is the reading
 * node's choice, not part of the input.
 */
export type ImageInput = {
    element: string;
    elementKind: "images" | "labels";
    /** Each channel's OME label, or undefined where it has none. A labels element has one channel. */
    channels: readonly (string | undefined)[];
    /** Pyramid levels: 0 is full resolution. */
    levelCount: number;
    /**
     * The size of each axis other than x, y and c (`z`, `t`), by name. Channels are read at plane
     * 0 of each, so a reader that needs the whole image refuses one with several planes.
     */
    planes: Readonly<Record<string, number>>;
    /** Level-0 array coordinates (x = column, y = row) → the analysis frame, column-major 4×4. */
    toAnalysis: readonly number[];
    /** Unit of the analysis frame, as `AnalysisFrame.unit` gives it. */
    unit: string;
    /**
     * The coordinate system `toAnalysis` maps into, as an identity (its store and name): two
     * elements line up by their transformations only within one.
     */
    space: string;
    /** Channel `index` as a pyramid; every channel has the same levels and tiles. */
    channel(index: number): TiledRaster;
};

/** The element `name`, among the store's images and its labels. */
export function rasterElement(
    sdata: SpatialDataRasters,
    name: string,
): { element: RasterElementLike; kind: "images" | "labels" } {
    const image = sdata.images?.[name];
    const labels = sdata.labels?.[name];
    // a ref names an element only: refused rather than read as whichever is looked up first
    if (image && labels)
        throw new Error(`"${name}" is both an image and a labels element of the store: rename one to read it`);
    if (image) return { element: image, kind: "images" };
    if (labels) return { element: labels, kind: "labels" };
    throw new Error(`No image or labels element "${name}" in the SpatialData store`);
}

/**
 * Level-0 array → the analysis frame of coordinate system `cs`: the element's transformation to
 * `cs` after its level-0 dataset transformation, then the system's unit as µm when it states one.
 * The same rule as a region's frame (`spatialDataRegionFrame`), so rasters and the regions drawn
 * over a datasource's cells land in one frame.
 *
 * A system that states no unit (SpatialData's "unit" placeholder, or none) is in `unstatedUnit`
 * when that is a length: the unit of the frame of the region the image is read for. The viewer
 * draws the region's cells and the store's images in this one system, so it is in that unit
 * already, and is not scaled again. cg's stores are the case: images scaled to µm by their
 * transformation, the unit left unstated, and the cells in µm by `regions.scale`.
 */
export function rasterFrame(
    element: RasterElementLike,
    cs: string,
    unstatedUnit?: string,
): { toAnalysis: number[]; unit: string } {
    const t = element.getTransformation(cs);
    if (!t.ok) throw new Error(`The raster has no transformation to "${cs}"`);
    const m = t.value.toMatrix().clone();
    const dataset = element.getTransformationForLevel?.(0, cs)?.dataset;
    if (dataset) m.multiplyRight(dataset.toMatrix());
    const unit = t.value.output?.axes?.find((a) => a.name === "x")?.unit;
    const stated = unit && unit !== "unit" ? unit : undefined;
    const um = stated ? micrometresPer(stated) : micrometresPer(unstatedUnit);
    if (um === undefined) return { toAnalysis: Array.from(m), unit: `${cs} units (${stated ?? "unit unstated"})` };
    return { toAnalysis: Array.from(new Matrix4().scale([um, um, um]).multiplyRight(m)), unit: "µm" };
}

/** Loads an element's pyramid: zarrextra's `loadOmeZarrMultiscalesFromStore` in the app. */
export type LoadLevels = (store: ZarrStore) => Promise<readonly PixelSourceLike[]>;

/** An image's channel count: its `c` axis, or 1 without one. */
function channelCount(levels: readonly PixelSourceLike[]) {
    const base = levels[0];
    if (!base) throw new Error("Raster has no levels");
    const c = base.labels.findIndex((l) => l.toLowerCase() === "c");
    return c < 0 ? 1 : base.shape[c];
}

/** The size of each axis other than x, y and c. */
function planesOf(levels: readonly PixelSourceLike[]): Record<string, number> {
    const base = levels[0];
    if (!base) throw new Error("Raster has no levels");
    return Object.fromEntries(
        base.labels.flatMap((l, i) => (["x", "y", "c"].includes(l.toLowerCase()) ? [] : [[l, base.shape[i]]])),
    );
}

type Loaded = { levels: readonly PixelSourceLike[]; channels: Map<number, TiledRaster> };

/**
 * Images by source (store and element). Each channel is a `TiledRaster` with a tile cache of its
 * own, and an image's channels live as long as the image does here, so recomputes (and a zonal
 * pass's several passes) decode a tile once, and reading every channel for the acquired area
 * cannot push the image's own channels out. Least recently used images are dropped beyond
 * `maxSources`.
 */
export class RasterSources {
    private readonly images = new Map<string, Promise<Loaded>>();

    constructor(
        private readonly loadLevels: LoadLevels,
        readonly maxSources = 8,
    ) {}

    /** The image or labels element `name` (in the store at `url`), with its frame in `cs`. */
    async image(
        sdata: SpatialDataRasters,
        url: string,
        cs: string,
        name: string,
        /** The unit of the frame of the region it is read for (see `rasterFrame`). */
        unstatedUnit?: string,
    ): Promise<ImageInput> {
        const { element, kind } = rasterElement(sdata, name);
        const id = JSON.stringify([url, name]);
        let loading = this.images.get(id);
        if (loading) {
            this.images.delete(id);
        } else {
            // the element's store is memoised by sd.js, so the viewer's chunk cache is shared
            loading = this.loadLevels(element.getStore()).then((levels) => ({ levels, channels: new Map() }));
            // a failed load is not kept: the next run tries again
            const failed = loading;
            failed.catch(() => {
                if (this.images.get(id) === failed) this.images.delete(id);
            });
        }
        this.images.set(id, loading);
        for (const [k] of this.images) {
            if (this.images.size <= this.maxSources) break;
            this.images.delete(k);
        }
        const loaded = await loading;
        const count = channelCount(loaded.levels);
        const omero = kind === "images" ? (element.channels ?? []) : [];
        return {
            element: name,
            elementKind: kind,
            channels: Array.from({ length: count }, (_, i) => omero[i]?.label),
            levelCount: loaded.levels.length,
            planes: planesOf(loaded.levels),
            space: JSON.stringify([url, cs]),
            ...rasterFrame(element, cs, unstatedUnit),
            channel: (index) => {
                let r = loaded.channels.get(index);
                if (!r) {
                    // intraspatial places a coarse level by what its multiscales declare, when they do
                    r = pixelSourceRaster(loaded.levels, {
                        channel: index,
                        levelTransforms: levelTransformsFromNgff(element.attrs),
                    });
                    loaded.channels.set(index, r);
                }
                return r;
            },
        };
    }
}
