import { Matrix4 } from "@math.gl/core";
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
};

export type SpatialDataRasters = {
    images?: Record<string, RasterElementLike>;
    labels?: Record<string, RasterElementLike>;
};

/** A raster input, resolved: one channel of one element, and where its pixels sit. */
export type RasterInput = {
    raster: TiledRaster;
    element: string;
    elementKind: "images" | "labels";
    channel: { index: number; name: string };
    level: number;
    /** Level-0 array coordinates (x = column, y = row) → the analysis frame, column-major 4×4. */
    toAnalysis: readonly number[];
    /** Unit of the analysis frame, as `AnalysisFrame.unit` gives it. */
    unit: string;
    /**
     * Level-0 pixels per pixel of `level`, in x and y, as the multiscales declare it (the level's
     * dataset scale over level 0's), or undefined where they do not say. A pyramid of odd sizes
     * declares 2 where the levels' dimensions give, say, 9 / 4.
     */
    levelScale?: readonly [number, number];
};

/** The element `name`, among the store's images, then its labels. */
export function rasterElement(
    sdata: SpatialDataRasters,
    name: string,
): { element: RasterElementLike; kind: "images" | "labels" } {
    const image = sdata.images?.[name];
    if (image) return { element: image, kind: "images" };
    const labels = sdata.labels?.[name];
    if (labels) return { element: labels, kind: "labels" };
    throw new Error(`No image or labels element "${name}" in the SpatialData store`);
}

/** A channel by its omero label or index. Labels have one channel, 0. */
export function rasterChannel(
    element: RasterElementLike,
    kind: "images" | "labels",
    channel: string | number,
): { index: number; name: string } {
    const labels = kind === "images" ? (element.channels ?? []).map((c, i) => c.label ?? String(i)) : [];
    if (typeof channel === "number") return { index: channel, name: labels[channel] ?? String(channel) };
    const index = labels.indexOf(channel);
    if (index < 0) throw new Error(`No channel "${channel}"; the channels are ${labels.join(", ") || "unnamed"}`);
    return { index, name: channel };
}

/**
 * Level-0 array → the analysis frame of coordinate system `cs`: the element's transformation to
 * `cs` after its level-0 dataset transformation, then the system's unit as µm when it states one.
 * The same rule as a region's frame (`spatialDataRegionFrame`), so rasters and the regions drawn
 * over a datasource's cells land in one frame.
 */
export function rasterFrame(element: RasterElementLike, cs: string): { toAnalysis: number[]; unit: string } {
    const t = element.getTransformation(cs);
    if (!t.ok) throw new Error(`The raster has no transformation to "${cs}"`);
    const m = t.value.toMatrix().clone();
    const dataset = element.getTransformationForLevel?.(0, cs)?.dataset;
    if (dataset) m.multiplyRight(dataset.toMatrix());
    const unit = t.value.output?.axes?.find((a) => a.name === "x")?.unit;
    const um = micrometresPer(unit);
    if (um === undefined) {
        const stated = unit && unit !== "unit" ? unit : "unit unstated";
        return { toAnalysis: Array.from(m), unit: `${cs} units (${stated})` };
    }
    return { toAnalysis: Array.from(new Matrix4().scale([um, um, um]).multiplyRight(m)), unit: "µm" };
}

/** Level-0 pixels per pixel of `level`, from the multiscales' dataset transformations. */
export function declaredLevelScale(
    element: RasterElementLike,
    level: number,
    cs: string,
): [number, number] | undefined {
    if (level === 0) return [1, 1];
    const at = (l: number) => element.getTransformationForLevel?.(l, cs)?.dataset.toMatrix();
    const m0 = at(0);
    const m = at(level);
    if (!m0 || !m) return undefined;
    // sd.js gives a level without transformations the identity: that declares nothing
    if (m.every((v, i) => v === (i % 5 === 0 ? 1 : 0))) return undefined;
    // column-major: the x and y scales are elements 0 and 5
    const sx = m[0] / m0[0];
    const sy = m[5] / m0[5];
    return Number.isFinite(sx) && Number.isFinite(sy) && sx > 0 && sy > 0 ? [sx, sy] : undefined;
}

/** Loads an element's pyramid: zarrextra's `loadOmeZarrMultiscalesFromStore` in the app. */
export type LoadLevels = (store: ZarrStore) => Promise<readonly PixelSourceLike[]>;

/**
 * Rasters by source, each with a tile cache of its own that lives as long as the source does
 * here, so recomputes (and a zonal pass's several passes) decode a tile once. Least recently used
 * sources are dropped beyond `maxSources`.
 */
export class RasterSources {
    private readonly levels = new WeakMap<object, Promise<readonly PixelSourceLike[]>>();
    private readonly rasters = new Map<string, Promise<TiledRaster>>();

    constructor(
        private readonly loadLevels: LoadLevels,
        readonly maxSources = 8,
    ) {}

    /** One channel of `element` (in the store at `url`) as a `TiledRaster`, with its frame in `cs`. */
    async resolve(
        sdata: SpatialDataRasters,
        url: string,
        cs: string,
        ref: { element: string; channel: string | number; level?: number },
    ): Promise<RasterInput> {
        const { element, kind } = rasterElement(sdata, ref.element);
        const channel = rasterChannel(element, kind, ref.channel);
        const level = ref.level ?? 0;
        const id = JSON.stringify([url, ref.element, channel.index]);
        let raster = this.rasters.get(id);
        if (raster) {
            this.rasters.delete(id);
        } else {
            raster = this.levelsOf(element).then((levels) => pixelSourceRaster(levels, { channel: channel.index }));
            raster.catch(() => this.rasters.delete(id));
        }
        this.rasters.set(id, raster);
        for (const [k] of this.rasters) {
            if (this.rasters.size <= this.maxSources) break;
            this.rasters.delete(k);
        }
        const tiled = await raster;
        if (level >= tiled.ms.levelCount) {
            throw new Error(`"${ref.element}" has ${tiled.ms.levelCount} levels; there is no level ${level}`);
        }
        return {
            raster: tiled,
            element: ref.element,
            elementKind: kind,
            channel,
            level,
            levelScale: declaredLevelScale(element, level, cs),
            ...rasterFrame(element, cs),
        };
    }

    private levelsOf(element: RasterElementLike) {
        let p = this.levels.get(element);
        if (!p) {
            // the element's store is memoised by sd.js, so the viewer's chunk cache is shared
            const loading = this.loadLevels(element.getStore());
            // a failed load is not kept: the next run tries again
            loading.catch(() => {
                if (this.levels.get(element) === loading) this.levels.delete(element);
            });
            this.levels.set(element, loading);
            p = loading;
        }
        return p;
    }
}
