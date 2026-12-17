import { Matrix4 } from "@math.gl/core";
import { levelToLevel0 } from "intraspatial/datasource";
import { levelVoxelDims } from "intraspatial/datasource/multiscale";
import type { TiledRaster, ZonalTiledOptions, ZonalTiledResult } from "intraspatial/gpu/spatial/zonalTiled";
import { type PolygonDomain, polygonDomain } from "intraspatial/spatial/domain";
import { z } from "zod";
import type { ColumnSpec, ComputedNodeSpec, InputRef, Partition } from "@/computed/computedSpec";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { frameInput, imageInput, nodeInput, type ResolvedInputs } from "@/computed/inputs";
import { defineOp, type RunContext } from "@/computed/ops";
import { placedMask } from "@/computed/raster/placedMask";
import type { ImageInput } from "@/computed/raster/spatialDataRaster";
import { allOfAnySupport } from "@/computed/raster/supportRaster";
import { typedArrayBytes } from "@/computed/resultCache";
import { beginSpatialPerf, recordSpatialPerf } from "@/react/spatialdata/perf";

/** The per-channel statistics a zonal node can output, as `zonalTable` names them. */
export const ZONAL_STATS = [
    "median",
    "iqr",
    "mean",
    "min",
    "max",
    "count",
    "pixels",
    "supported",
    "supportFraction",
    "validFraction",
] as const;
export type ZonalStat = (typeof ZONAL_STATS)[number];

const COUNT_STATS: ReadonlySet<ZonalStat> = new Set(["count", "pixels", "supported"]);
/** Stats a patch keeps under `minSupportFraction`: they say how much support it has. */
const UNGATED_STATS: ReadonlySet<ZonalStat> = new Set([...COUNT_STATS, "supportFraction", "validFraction"]);

/** A channel of an image: its OME label, or its index where it has no unique label. */
export const ChannelRefSchema = z.union([z.string(), z.number().int().nonnegative()]);
export type ChannelRef = z.infer<typeof ChannelRefSchema>;

/**
 * What a zonal node reads of its image, by image port. `channels`, `acquiredArea` and `mask` are
 * read options; `support` and `valid` are the op's own settings, by channel (`String(ref)`).
 */
export const ImageReadSchema = z.object({
    /** Channels to report, each as `<image port>_<channel>_<stat>` columns. */
    channels: z.array(ChannelRefSchema).min(1).meta({ label: "Channels", help: "Picked by OME label" }),
    /** Count a pixel only where any of the image's channels is non-zero: where it was acquired. */
    acquiredArea: z.boolean().default(true).meta({ label: "Only where acquired" }),
    /**
     * The input port of a mask, a labels element or another image: count a pixel only where any
     * of the mask's channels is non-zero ("label ≠ 0", or that image's acquired area). A mask not
     * on the image's pixels is placed by its transformation, sampled at each pixel's centre.
     */
    mask: z.string().min(1).optional(),
    /**
     * By channel: other channels of the same image, and a pixel counts only where any of them is
     * non-zero (SIMBA's tissue support written per channel).
     */
    support: z.record(z.string(), z.array(ChannelRefSchema)).default({}),
    /** By channel: `"positive"` counts only values > 0. Default `"finite"`. */
    valid: z.record(z.string(), z.enum(["finite", "positive"])).default({}),
});
export type ImageRead = z.infer<typeof ImageReadSchema>;

export const ZonalStatsParamsSchema = z.object({
    /** By image port. One image a node, until port groups (xinaesthete/intraspatial#98). */
    images: z
        .record(z.string().min(1), ImageReadSchema)
        .refine((r) => Object.keys(r).length === 1, "Zonal statistics read exactly one image")
        .meta({ label: "Image", widget: "imageRead" }),
    /**
     * The pyramid level every image of the node is read at: 0 is full resolution, above it a coarse
     * preview. An image with fewer levels is read at its coarsest, finer than asked.
     */
    level: z.number().int().nonnegative().default(0).meta({ label: "Resolution", widget: "pyramidLevel" }),
    stats: z
        .array(z.enum(ZONAL_STATS))
        .min(1)
        .default(["median", "iqr", "supportFraction"])
        .meta({ label: "Statistics", help: "Each becomes a column per channel" }),
    /**
     * A channel counted only somewhere (acquired area, mask or support) leaves a patch's
     * statistics empty (NaN) when less than this fraction of the patch is supported: SIMBA drops
     * metal statistics of patches under half tissue. Counts and the fraction itself are kept.
     */
    minSupportFraction: z.number().min(0).max(1).default(0).meta({
        label: "Minimum support",
        help: "Leave a patch's statistics empty when less of it is supported (SIMBA: 0.5)",
        step: 0.05,
    }),
    /** Exact quantiles (a second pass), as SIMBA's `np.median`; else binned. */
    exact: z.boolean().default(true).meta({ label: "Exact quantiles", help: "A second pass, as np.median" }),
    bins: z
        .number()
        .int()
        .positive()
        .default(1024)
        .meta({ label: "Bins", help: "Histogram bins for binned quantiles" }),
    /** The regions' key column, copied to each row so the table joins on it. */
    regionKey: z
        .string()
        .default("patch_id")
        .meta({ label: "Region key", tags: ["wiring"] }),
});
export type ZonalStatsParams = z.infer<typeof ZonalStatsParamsSchema>;

/** A name from parts: lower case, `_` for anything else, so it reads well as a column prefix. */
export function portName(...parts: (string | number)[]): string {
    return parts
        .map((p) =>
            String(p)
                .toLowerCase()
                .replace(/[^a-z0-9]+/g, "_")
                .replace(/^_+|_+$/g, ""),
        )
        .filter(Boolean)
        .join("_");
}

/** A channel's part of its column names: its label as a name, or its index. */
export const channelName = (ref: ChannelRef) => (typeof ref === "number" ? String(ref) : portName(ref));

/** A channel's key in `support` and `valid`. */
export const channelKey = (ref: ChannelRef) => String(ref);

/** The one image a node reads: its port and what it reads of it. */
export function imageRead(params: Pick<ZonalStatsParams, "images">): { port: string; read: ImageRead } {
    const [entry] = Object.entries(params.images);
    if (!entry) throw new Error("Zonal statistics read exactly one image");
    return { port: entry[0], read: entry[1] };
}

/**
 * The index of a channel in an image: by its label, or by its index where it has no unique label.
 * Anything else fails by name.
 */
export function channelIndex(image: Pick<ImageInput, "element" | "channels">, ref: ChannelRef): number {
    const labels = image.channels;
    if (typeof ref === "number") {
        if (ref >= labels.length)
            throw new Error(`${image.element} has ${labels.length} channel(s); there is no channel ${ref}`);
        // an index only where the label cannot name the channel, so one channel has one column name
        const label = labels[ref];
        if (label !== undefined && labels.indexOf(label) === labels.lastIndexOf(label)) {
            throw new Error(`channel ${ref} of ${image.element} is "${label}": pick it by its label`);
        }
        return ref;
    }
    const index = labels.indexOf(ref);
    if (index < 0) {
        const named = labels.filter((l) => l !== undefined);
        throw new Error(`No channel "${ref}" in ${image.element}; the channels are ${named.join(", ") || "unnamed"}`);
    }
    if (labels.lastIndexOf(ref) !== index)
        throw new Error(`"${ref}" names several channels of ${image.element}; pick one by index`);
    return index;
}

/** Quantiles the table is computed at: the exact pass needs the quartiles. */
const QUANTILES = [0.25, 0.5, 0.75];

export type ZonalFn = (opts: ZonalTiledOptions) => Promise<ZonalTiledResult>;

/** intraspatial's tiled zonal statistics on its own device (not deck's, for now). */
const gpuZonal: ZonalFn = async (opts) => {
    if (typeof navigator === "undefined" || !("gpu" in navigator)) {
        throw new Error("Zonal statistics need WebGPU, which this browser does not offer");
    }
    const { zonalStatsTiled } = await import("intraspatial/gpu/spatial/zonalTiled");
    return zonalStatsTiled(opts);
};

/** Each region's quad (`[x, y] × 4` per region, as `PatchGridResponse.geometry`) and its key. */
function regionsOf(value: unknown, key: string): { quads: Float32Array; keys: DerivedTable["columns"][string] } {
    if (!isDerivedTable(value) || !("geometry" in value) || !(value.geometry instanceof Float32Array)) {
        throw new Error("Zonal statistics: the regions input has no quads");
    }
    const keys = value.columns[key];
    if (!keys || keys.length * 8 !== value.geometry.length) {
        throw new Error(`Zonal statistics: the regions have no "${key}" column for each region`);
    }
    return { quads: value.geometry, keys };
}

/**
 * Quads in the analysis frame → polygons in the rasters' level-0 array coordinates, through the
 * inverse of the rasters' array → frame transform. intraspatial places the level read under them.
 */
export function regionPolygons(quads: Float32Array, toAnalysis: readonly number[]): PolygonDomain[] {
    const toArray = new Matrix4(toAnalysis).invert();
    const out: PolygonDomain[] = [];
    for (let o = 0; o < quads.length; o += 8) {
        const ring: [number, number][] = [];
        for (let k = 0; k < 4; k++) {
            const [x, y] = toArray.transformAsPoint([quads[o + 2 * k], quads[o + 2 * k + 1], 0]);
            ring.push([x, y]);
        }
        out.push(polygonDomain(ring));
    }
    return out;
}

const sameMatrix = (a: readonly number[], b: readonly number[]) =>
    a.length === b.length && a.every((v, i) => Math.abs(v - b[i]) <= 1e-9 * Math.max(1, Math.abs(v)));

/**
 * Throws if `image` has several planes of an axis other than x, y and c: its channels would be
 * read at the first plane only. Reading planes is a read option to come.
 */
function checkOnePlane(image: ImageInput) {
    for (const [axis, n] of Object.entries(image.planes)) {
        if (n > 1) {
            throw new Error(`${image.element} has ${n} ${axis} planes: zonal statistics read 2D images only, for now`);
        }
    }
}

/** Whether `other` lies on `image`'s pixels at `level`: the same pixels and tiles, placed alike. */
function onImagePixels(image: ImageInput, other: ImageInput, level: number): boolean {
    if (level >= other.levelCount) return false;
    const a = image.channel(0).ms;
    const b = other.channel(0).ms;
    const pa = levelToLevel0(a, level);
    const pb = levelToLevel0(b, level);
    const same =
        other.unit === image.unit &&
        sameMatrix(other.toAnalysis, image.toAnalysis) &&
        sameMatrix(pa.scale, pb.scale) &&
        sameMatrix(pa.translation, pb.translation) &&
        sameMatrix(levelVoxelDims(a, level), levelVoxelDims(b, level)) &&
        sameMatrix(a.chunkShape, b.chunkShape);
    return same;
}

/**
 * Zonal statistics of one image's channels over a regions node: the run behind `zonalStatsOp`,
 * with the reduction passed in so tests need no GPU.
 */
export async function zonalStatsRun(
    ctx: RunContext,
    inputs: ResolvedInputs,
    params: ZonalStatsParams,
    zonal: ZonalFn = gpuZonal,
): Promise<DerivedTable> {
    const { quads, keys } = regionsOf(nodeInput(inputs, "regions").value, params.regionKey);
    const { port, read } = imageRead(params);
    if (inputs[port]?.kind !== "image")
        throw new Error(`Zonal statistics read image "${port}", which is not an image input`);
    const image = imageInput(inputs, port);
    const second = Object.keys(inputs).find((p) => p !== port && p !== read.mask && inputs[p].kind === "image");
    if (second !== undefined) throw new Error(`Zonal statistics read one image; "${second}" is a second`);
    checkOnePlane(image);
    // samples' pyramids stop once small enough, so one node's images can have different level
    // counts: one with fewer levels than asked for is read at its coarsest, finer than asked.
    // Above level 0 the level read is recorded per region (`zonalStatsColumns`)
    const level = Math.min(params.level, image.levelCount - 1);
    const channels = read.channels.map((ref) => ({
        ref,
        index: channelIndex(image, ref),
        name: `${port}_${channelName(ref)}`,
    }));
    // a numeric label and an index can name one column ("2" and 2): refuse rather than overwrite
    for (const [i, c] of channels.entries()) {
        const other = channels.slice(0, i).find((o) => o.name === c.name);
        if (other) {
            throw new Error(
                `${JSON.stringify(other.ref)} and ${JSON.stringify(c.ref)} would both make ${c.name}: read one of them`,
            );
        }
    }
    let mask: TiledRaster[] | undefined;
    if (read.mask) {
        const m = inputs[read.mask];
        if (m?.kind !== "image") throw new Error(`The mask "${read.mask}" is not an image input`);
        checkOnePlane(m);
        // matrices into two systems, or two units, do not compose: placing needs one frame
        if (m.space !== image.space) {
            throw new Error(
                `The mask ${m.element} is not in ${image.element}'s coordinate system: it cannot be placed`,
            );
        }
        if (m.unit !== image.unit) {
            throw new Error(`The mask ${m.element} is in ${m.unit}, but ${image.element} is in ${image.unit}`);
        }
        // elements of one coordinate system line up by their transformations: a mask on the
        // image's pixels is read as it is, any other is placed onto them
        const every = m.channels.map((_, i) => i);
        mask = onImagePixels(image, m, level) ? every.map((i) => m.channel(i)) : [placedMask(image, m, every, level)];
    }
    if (inputs.frame) {
        const frame = frameInput(inputs, "frame");
        if (frame.unit !== image.unit) {
            throw new Error(`The regions are in ${frame.unit}, but ${image.element} is in ${image.unit}`);
        }
    }

    // where each channel counts, as one raster for intraspatial: a lone raster as it is, else
    // combined into 0/1 tiles, so the acquired area of a 40-channel image is one texture and one
    // cache, not 40
    const everyChannel = image.channels.map((_, i) => image.channel(i));
    const combined = new Map<string, TiledRaster>();
    const supportOf = (ref: ChannelRef): TiledRaster[] => {
        const own = (read.support[channelKey(ref)] ?? []).map((s) => channelIndex(image, s));
        const groups: TiledRaster[][] = [];
        if (read.acquiredArea) groups.push(everyChannel);
        if (mask) groups.push(mask);
        if (own.length) groups.push(own.map((i) => image.channel(i)));
        if (groups.length === 0) return [];
        if (groups.length === 1 && groups[0].length === 1) return groups[0];
        const key = JSON.stringify([read.acquiredArea, !!mask, own]);
        let r = combined.get(key);
        if (!r) {
            r = allOfAnySupport(groups);
            combined.set(key, r);
        }
        return [r];
    };

    // the key as the regions have it: the join compares keys strictly, so 1 is not "1"
    const columns: DerivedTable["columns"] = { [params.regionKey]: keys };
    const n = keys.length;
    if (params.level > 0) columns[levelField(port)] = new Float64Array(n).fill(level);
    // resolved before any early return, so a support channel the image lacks fails with no patches too
    const support = channels.map((c) => supportOf(c.ref));
    if (n === 0) {
        for (const c of channels) for (const s of params.stats) columns[`${c.name}_${s}`] = new Float64Array(0);
        return { size: 0, columns };
    }
    ctx.signal.throwIfAborted();
    const endRun = beginSpatialPerf("zonal.run");
    let lap = performance.now();
    let result: ZonalTiledResult;
    try {
        result = await zonal({
            level,
            regions: {
                kind: "polygons",
                polygons: regionPolygons(quads, image.toAnalysis),
            },
            channels: channels.map((c, i) => ({
                source: image.channel(c.index),
                support: support[i],
                valid: read.valid[channelKey(c.ref)],
                name: c.name,
            })),
            bins: params.bins,
            quantiles: QUANTILES,
            exact: params.exact,
            signal: ctx.signal,
            onTile: (pass, done, total) => {
                ctx.signal.throwIfAborted();
                const t = performance.now();
                recordSpatialPerf(`zonal.block.${pass}`, t - lap);
                lap = t;
                ctx.progress?.(done, total, pass);
            },
        });
    } finally {
        endRun();
    }
    const { labels } = result.table;
    if (labels.length !== n || labels.some((l, i) => l !== i + 1)) {
        throw new Error("Zonal statistics: the table's rows are not the regions in order");
    }
    for (const [i, c] of channels.entries()) {
        const fraction = result.table.columns.get(`${c.name}_supportFraction`);
        const gate = support[i].length > 0 && params.minSupportFraction > 0 ? fraction : undefined;
        for (const s of params.stats) {
            const name = `${c.name}_${s}`;
            const col = result.table.columns.get(name);
            if (!col) throw new Error(`Zonal statistics gave no "${name}"`);
            if (gate && !UNGATED_STATS.has(s)) {
                for (let r = 0; r < n; r++) if (!(gate[r] >= params.minSupportFraction)) col[r] = Number.NaN;
            }
            columns[name] = col;
        }
    }
    return { size: n, columns };
}

/**
 * Zonal statistics (intraspatial R3) of one image's channels over the regions of another node,
 * one row per region joined to that node's table on its key: the worked example's `patch_stats`.
 * GPU (`zonalStatsTiled`, tile by tile, exact quantiles by default); abort stops it before its
 * next block and cancels its loads. Inputs: `regions` (a node with quads, e.g. a patch grid), the
 * image (an `image` input on the port `images` names), optionally a mask (another `image` input,
 * labels or image, placed by its transformation) and `frame`, the regions' analysis frame, whose unit must match the image's.
 */
export const zonalStatsOp = defineOp<typeof ZonalStatsParamsSchema, DerivedTable>(
    {
        name: "zonalStats",
        version: 3,
        label: "Zonal statistics",
        describe: "Statistics of an image's channels over each region of another node, such as each patch of a grid.",
        category: "Statistics",
        help: {
            detail: "For each region (a patch, say) and each chosen channel of the image, summarises the pixels inside it: median, IQR, mean, min, max, counts, and how much of the region was supported. A pixel counts only where the image was acquired (on by default), inside the mask when there is one, and where the channel's support channels are non-zero, as SIMBA counts metals only on tissue. A region less supported than `minSupportFraction` gets empty statistics, but keeps its counts. Reading above pyramid level 0 is a quick coarse preview: its columns say so, and one more column gives the level each region was read at, since a sample whose pyramid stops sooner is read at its coarsest level, finer than asked. The image and mask inputs are named by the `images` param until port groups replace it. Adds one column per channel and statistic to the regions' table, joined on its key.",
        },
        inputs: [
            {
                name: "regions",
                kind: "shapes",
                label: "Regions",
                describe: "The node whose regions are summarised (a patch grid), and whose table the columns join.",
            },
            {
                name: "frame",
                kind: "frame",
                label: "Analysis frame",
                describe: "The regions' frame, to check it is in the image's unit.",
                optional: true,
            },
        ],
        outputs: [
            { name: "stats", kind: "table", label: "Statistics", describe: "One column per channel and statistic." },
        ],
        params: ZonalStatsParamsSchema,
    },
    {
        // a sample's patches over that sample's images
        perSample: true,
        sizeOf: (r) => typedArrayBytes(r.columns) + r.size * 32,
        run: { gpu: (ctx, inputs, params) => zonalStatsRun(ctx, inputs, params) },
    },
);

type ImageRef = Extract<InputRef, { kind: "image" }>;

export type ZonalStatsNodeOptions = {
    id: string;
    /** The node whose regions (patches) are summarised, and the table it writes. */
    regionsNode: string;
    table: string;
    key: string;
    /** The regions' analysis frame, to check the image is in the same unit. */
    frame?: Extract<InputRef, { kind: "frame" }>;
    /**
     * The image, on a port named after its element unless `port` says. With no region, each
     * sample's run reads the element of that sample's store (the node is partitioned).
     */
    image: { region?: string; element: string; port?: string };
    channels: ChannelRef[];
    acquiredArea?: boolean;
    /** A mask (a labels element or another image), on a port named after it unless `port` says. */
    mask?: { region?: string; element: string; port?: string };
    support?: Record<string, ChannelRef[]>;
    valid?: ImageRead["valid"];
    level?: number;
    stats?: ZonalStat[];
    exact?: boolean;
    minSupportFraction?: number;
    bins?: number;
    /** The regions node's partition. */
    partition?: Partition;
};

/** An image ref, with its region only if it names one. */
function imageRef(i: { region?: string; element: string }): ImageRef {
    return { kind: "image", ...(i.region !== undefined ? { region: i.region } : {}), element: i.element };
}

/** The zonal node's own inputs: an image port of the same name would replace them. */
export const RESERVED_PORTS: ReadonlySet<string> = new Set(["regions", "frame"]);

/** The column saying which pyramid level each region's image was read at. */
const levelField = (port: string) => `${port}_level`;

/**
 * The columns a zonal node adds to the regions' table. Above level 0 each is named as a coarse
 * preview; its field stays the same, so readers of it are unaffected. Above level 0 there is also
 * the level each region was read at: a sample whose pyramid stops sooner is read finer than asked.
 */
export function zonalStatsColumns(
    port: string,
    channels: readonly ChannelRef[],
    stats: readonly ZonalStat[],
    level = 0,
): ColumnSpec[] {
    const stat = channels.flatMap((c) =>
        stats.map((s): ColumnSpec => {
            const field = `${port}_${channelName(c)}_${s}`;
            return {
                field,
                ...(level > 0 ? { name: `${field} (coarse preview, pyramid level ${level})` } : {}),
                datatype: COUNT_STATS.has(s) ? "integer" : "double",
            };
        }),
    );
    const read: ColumnSpec = { field: levelField(port), name: `${port} pyramid level read`, datatype: "integer" };
    return level > 0 ? [...stat, read] : stat;
}

/** A zonal node's label, unless someone writes another. */
export const zonalStatsLabel = (element: string, channels: readonly ChannelRef[], level: number) =>
    `Zonal statistics of ${element}: ${channels.join(", ")}${level ? " (coarse preview)" : ""}`;

/** The default label of a zonal node with these params, reading `inputs` for its image's element. */
function defaultLabel(params: ZonalStatsParams, inputs: ComputedNodeSpec["inputs"]): string | undefined {
    const { port, read } = imageRead(params);
    const image = inputs[port];
    return image?.kind === "image" ? zonalStatsLabel(image.element, read.channels, params.level) : undefined;
}

/**
 * A zonal node's output and label once its params change: its columns follow its channels, stats
 * and level; its table and key stay. A label someone wrote is kept. (MDV's until the op
 * descriptor's `deriveOutputs` takes over: D2.)
 */
export function zonalStatsOutput(
    spec: ComputedNodeSpec,
    params: ZonalStatsParams,
): Pick<ComputedNodeSpec, "output" | "label"> {
    if (spec.output.kind !== "datasource") return { output: spec.output, label: spec.label };
    const old = ZonalStatsParamsSchema.safeParse(spec.params);
    const wasDefault = !spec.label || (old.success && spec.label === defaultLabel(old.data, spec.inputs));
    const { port, read } = imageRead(params);
    return {
        output: { ...spec.output, columns: zonalStatsColumns(port, read.channels, params.stats, params.level) },
        label: wasDefault ? (defaultLabel(params, spec.inputs) ?? spec.label) : spec.label,
    };
}

/**
 * A node as version 2 saved it, read as version 3: version 2 refused a level an image's pyramid
 * lacks and wrote no column of the level read. Its params are unchanged; above level 0 it gains
 * that column. Anything else is returned as it is.
 */
export function upgradeZonalStatsNode(spec: ComputedNodeSpec): ComputedNodeSpec {
    if (spec.op !== zonalStatsOp.name || spec.opVersion !== 2) return spec;
    const params = ZonalStatsParamsSchema.safeParse(spec.params);
    if (!params.success) return spec; // left for the graph check to report
    const upgraded = { ...spec, opVersion: zonalStatsOp.version };
    const table = spec.output.kind === "datasource" ? spec.output : undefined;
    const { port } = imageRead(params.data);
    if (!table || params.data.level === 0 || table.columns.some((c) => c.field === levelField(port))) return upgraded;
    const read = zonalStatsColumns(port, [], [], params.data.level);
    return { ...upgraded, output: { ...table, columns: [...table.columns, ...read] } };
}

/** A zonal-stats node writing columns to the regions node's table, joined on its key. */
export function zonalStatsNodeSpec(o: ZonalStatsNodeOptions): ComputedNodeSpec {
    const stats = o.stats ?? ["median", "iqr", "supportFraction"];
    const level = o.level ?? 0;
    const port = o.image.port ?? portName(o.image.element);
    const maskPort = o.mask && (o.mask.port ?? portName(o.mask.element));
    for (const p of [port, maskPort]) {
        if (p !== undefined && (!p || RESERVED_PORTS.has(p))) {
            throw new Error(`"${p}" is not a name an image can take here; rename the element to read it`);
        }
    }
    if (maskPort === port) throw new Error(`The mask cannot be the image itself ("${port}")`);
    const image = imageRef(o.image);
    const support = Object.fromEntries(Object.entries(o.support ?? {}).filter(([, s]) => s.length));
    const valid = o.valid ?? {};
    return {
        id: o.id,
        label: zonalStatsLabel(o.image.element, o.channels, level),
        op: zonalStatsOp.name,
        opVersion: zonalStatsOp.version,
        inputs: {
            regions: { kind: "node", node: o.regionsNode },
            ...(o.frame ? { frame: o.frame } : {}),
            [port]: image,
            ...(o.mask && maskPort ? { [maskPort]: imageRef(o.mask) } : {}),
        },
        params: {
            images: {
                [port]: {
                    channels: o.channels,
                    acquiredArea: o.acquiredArea ?? true,
                    ...(maskPort ? { mask: maskPort } : {}),
                    ...(Object.keys(support).length ? { support } : {}),
                    ...(Object.keys(valid).length ? { valid } : {}),
                },
            },
            level,
            stats,
            exact: o.exact ?? true,
            ...(o.minSupportFraction ? { minSupportFraction: o.minSupportFraction } : {}),
            ...(o.bins !== undefined ? { bins: o.bins } : {}),
            regionKey: o.key,
        },
        output: {
            kind: "datasource",
            name: o.table,
            key: o.key,
            columns: zonalStatsColumns(port, o.channels, stats, level),
        },
        ...(o.partition ? { partition: o.partition } : {}),
    };
}
