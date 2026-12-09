import { Matrix4 } from "@math.gl/core";
import type { ZonalTiledOptions, ZonalTiledResult } from "intraspatial/gpu/spatial/zonalTiled";
import { type PolygonDomain, polygonDomain } from "intraspatial/spatial/domain";
import { z } from "zod/v4";
import type { ColumnSpec, ComputedNodeSpec, InputRef } from "@/computed/computedSpec";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { frameInput, nodeInput, type ResolvedInputs, rasterInput } from "@/computed/inputs";
import { defineOp, type RunContext } from "@/computed/ops";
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

export const ZonalStatsParamsSchema = z.object({
    /** Raster input ports to report, each as `<port>_<stat>` columns. */
    channels: z.array(z.string()).min(1),
    stats: z.array(z.enum(ZONAL_STATS)).min(1).default(["median", "iqr", "supportFraction"]),
    /**
     * By channel port: raster ports whose pixels count only where any of them is non-zero (SIMBA's
     * acquired-area and tissue rules). Support rasters are inputs, so they are in the key.
     */
    support: z.record(z.string(), z.array(z.string())).default({}),
    /**
     * A channel with support leaves a patch's statistics empty (NaN) when less than this fraction
     * of the patch is supported: SIMBA drops metal statistics of patches under half tissue.
     * Counts and the fraction itself are kept.
     */
    minSupportFraction: z.number().min(0).max(1).default(0),
    /** By channel port: `"positive"` counts only values > 0. Default `"finite"`. */
    valid: z.record(z.string(), z.enum(["finite", "positive"])).default({}),
    /** Exact quantiles (a second pass), as SIMBA's `np.median`; else binned. */
    exact: z.boolean().default(true),
    bins: z.number().int().positive().default(1024),
    /** The regions' key column, copied to each row so the table joins on it. */
    regionKey: z.string().default("patch_id"),
});
export type ZonalStatsParams = z.infer<typeof ZonalStatsParamsSchema>;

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
function regionsOf(value: unknown, key: string): { quads: Float32Array; keys: ArrayLike<string | number> } {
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
 * inverse of the rasters' array → frame transform. `stretch` multiplies the result per axis: see
 * `levelStretch`.
 */
export function regionPolygons(
    quads: Float32Array,
    toAnalysis: readonly number[],
    stretch: readonly [number, number] = [1, 1],
): PolygonDomain[] {
    const toArray = new Matrix4(toAnalysis).invert();
    const out: PolygonDomain[] = [];
    for (let o = 0; o < quads.length; o += 8) {
        const ring: [number, number][] = [];
        for (let k = 0; k < 4; k++) {
            const [x, y] = toArray.transformAsPoint([quads[o + 2 * k], quads[o + 2 * k + 1], 0]);
            ring.push([x * stretch[0], y * stretch[1]]);
        }
        out.push(polygonDomain(ring));
    }
    return out;
}

/**
 * intraspatial places a coarse level by the ratio of the levels' dimensions (9 / 4 = 2.25 for an
 * odd-sized level 0), where the multiscales declare the scale (2). Polygons given in level-0
 * coordinates are stretched by ratio / declared, so its division by the ratio lands them where
 * the declared scale puts them. Level 0, or a pyramid that declares nothing, needs none.
 */
export function levelStretch(
    raster: { ms: { voxelDims0: readonly number[]; levelDims?: readonly (readonly number[])[] } },
    level: number,
    declared: readonly [number, number] | undefined,
): [number, number] {
    const dims = raster.ms.levelDims?.[level];
    if (level === 0 || !declared || !dims) return [1, 1];
    const [d0x, d0y] = raster.ms.voxelDims0;
    return [d0x / dims[0] / declared[0], d0y / dims[1] / declared[1]];
}

const sameMatrix = (a: readonly number[], b: readonly number[]) =>
    a.length === b.length && a.every((v, i) => Math.abs(v - b[i]) <= 1e-9 * Math.max(1, Math.abs(v)));

/**
 * Zonal statistics over a regions node, channel by channel: the run behind `zonalStatsOp`, with
 * the reduction passed in so tests need no GPU.
 */
export async function zonalStatsRun(
    ctx: RunContext,
    inputs: ResolvedInputs,
    params: ZonalStatsParams,
    zonal: ZonalFn = gpuZonal,
): Promise<DerivedTable> {
    const { quads, keys } = regionsOf(nodeInput(inputs, "regions").value, params.regionKey);
    const ports = [...new Set([...params.channels, ...params.channels.flatMap((c) => params.support[c] ?? [])])];
    const rasters = new Map(ports.map((p) => [p, rasterInput(inputs, p)]));
    const first = rasterInput(inputs, params.channels[0]);
    const stretch = levelStretch(first.raster, first.level, first.levelScale);
    for (const [port, r] of rasters) {
        if (r.level !== first.level) throw new Error(`Raster "${port}" is at level ${r.level}, not ${first.level}`);
        // the same place at the level read, not only at full resolution: pixels pair by index
        const placed = levelStretch(r.raster, r.level, r.levelScale);
        if (r.unit !== first.unit || !sameMatrix(r.toAnalysis, first.toAnalysis) || !sameMatrix(placed, stretch)) {
            throw new Error(`Raster "${port}" is not on the same grid as "${params.channels[0]}"`);
        }
    }
    if (inputs.frame) {
        const frame = frameInput(inputs, "frame");
        if (frame.unit !== first.unit) {
            throw new Error(`The regions are in ${frame.unit}, but the rasters are in ${first.unit}`);
        }
    }

    const columns: DerivedTable["columns"] = { [params.regionKey]: Array.from(keys, String) };
    const n = keys.length;
    const wanted = params.channels.flatMap((c) => params.stats.map((s) => `${c}_${s}`));
    if (n === 0) {
        for (const name of wanted) columns[name] = new Float64Array(0);
        return { size: 0, columns };
    }
    ctx.signal.throwIfAborted();
    const endRun = beginSpatialPerf("zonal.run");
    let lap = performance.now();
    const result = await zonal({
        level: first.level,
        regions: {
            kind: "polygons",
            polygons: regionPolygons(quads, first.toAnalysis, stretch),
        },
        channels: params.channels.map((port) => ({
            source: rasterInput(inputs, port).raster,
            support: (params.support[port] ?? []).map((s) => rasterInput(inputs, s).raster),
            valid: params.valid[port],
            name: port,
        })),
        bins: params.bins,
        quantiles: QUANTILES,
        exact: params.exact,
        onTile: (pass, done, total) => {
            // intraspatial's driver has no signal: stopping between tiles is as soon as it can stop
            ctx.signal.throwIfAborted();
            const t = performance.now();
            recordSpatialPerf(`zonal.block.${pass}`, t - lap);
            lap = t;
            ctx.progress?.(done, total, pass);
        },
    }).finally(endRun);
    const { labels } = result.table;
    if (labels.length !== n || labels.some((l, i) => l !== i + 1)) {
        throw new Error("Zonal statistics: the table's rows are not the regions in order");
    }
    for (const c of params.channels) {
        const fraction = result.table.columns.get(`${c}_supportFraction`);
        const gate = (params.support[c]?.length ?? 0) > 0 && params.minSupportFraction > 0 ? fraction : undefined;
        for (const s of params.stats) {
            const name = `${c}_${s}`;
            const col = result.table.columns.get(name);
            if (!col) throw new Error(`Zonal statistics gave no "${name}"`);
            if (gate && !UNGATED_STATS.has(s)) {
                for (let i = 0; i < n; i++) if (!(gate[i] >= params.minSupportFraction)) col[i] = Number.NaN;
            }
            columns[name] = col;
        }
    }
    return { size: n, columns };
}

/**
 * Zonal statistics (intraspatial R3) of SpatialData raster channels over the regions of another
 * node, one row per region joined to that node's table on its key: the worked example's
 * `patch_stats`. GPU (`zonalStatsTiled`, tile by tile, exact quantiles by default); abort stops it
 * between tiles. Inputs: `regions` (a node with quads, e.g. a patch grid), a raster per channel
 * and support port, and optionally `frame`, the regions' analysis frame, whose unit must match
 * the rasters'.
 */
export const zonalStatsOp = defineOp<ZonalStatsParams, DerivedTable>({
    id: "zonalStats",
    version: 1,
    params: ZonalStatsParamsSchema,
    sizeOf: (r) => typedArrayBytes(r.columns) + r.size * 32,
    run: { gpu: (ctx, inputs, params) => zonalStatsRun(ctx, inputs, params) },
});

/** A channel of a zonal node: its port (and column prefix) and the raster it reads. */
export type ZonalChannelRef = { port: string; raster: Extract<InputRef, { kind: "raster" }> };

export type ZonalStatsNodeOptions = {
    id: string;
    /** The node whose regions (patches) are summarised, and the table it writes. */
    regionsNode: string;
    table: string;
    key: string;
    /** The regions' analysis frame, to check the rasters are in the same unit. */
    frame?: Extract<InputRef, { kind: "frame" }>;
    channels: ZonalChannelRef[];
    /** Support-only rasters (not reported), by port. */
    supportRasters?: ZonalChannelRef[];
    support?: Record<string, string[]>;
    stats?: ZonalStat[];
    exact?: boolean;
    minSupportFraction?: number;
    valid?: ZonalStatsParams["valid"];
    bins?: number;
};

/** The columns a zonal node adds to the regions' table. */
export function zonalStatsColumns(channels: readonly string[], stats: readonly ZonalStat[]): ColumnSpec[] {
    return channels.flatMap((c) =>
        stats.map((s): ColumnSpec => ({ field: `${c}_${s}`, datatype: COUNT_STATS.has(s) ? "integer" : "double" })),
    );
}

/** A zonal-stats node writing columns to the regions node's table, joined on its key. */
export function zonalStatsNodeSpec(o: ZonalStatsNodeOptions): ComputedNodeSpec {
    const stats = o.stats ?? ["median", "iqr", "supportFraction"];
    const channels = o.channels.map((c) => c.port);
    return {
        id: o.id,
        label: `Zonal statistics of ${channels.join(", ")}`,
        op: zonalStatsOp.id,
        opVersion: zonalStatsOp.version,
        inputs: {
            regions: { kind: "node", node: o.regionsNode },
            ...(o.frame ? { frame: o.frame } : {}),
            ...Object.fromEntries([...o.channels, ...(o.supportRasters ?? [])].map((c) => [c.port, c.raster])),
        },
        params: {
            channels,
            stats,
            support: o.support ?? {},
            exact: o.exact ?? true,
            ...(o.minSupportFraction ? { minSupportFraction: o.minSupportFraction } : {}),
            ...(o.valid && Object.keys(o.valid).length ? { valid: o.valid } : {}),
            ...(o.bins !== undefined ? { bins: o.bins } : {}),
            regionKey: o.key,
        },
        output: { kind: "datasource", name: o.table, key: o.key, columns: zonalStatsColumns(channels, stats) },
    };
}
