import { z } from "zod/v4";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { columnInput, frameInput } from "@/computed/inputs";
import { defineOp } from "@/computed/ops";
import { runInWorker } from "@/computed/runInWorker";
import { affine2 } from "@/spatial_stats/analysisFrame";
import { codeData, numericData } from "@/spatial_stats/crossPcf";
import type { PatchGridRequest, PatchGridResponse } from "./patchGridCompute";

export const PatchGridParamsSchema = z.object({
    /** Patch side, µm. */
    size: z.number().positive(),
    /** Distance between patch origins, µm. Default: half the size (SIMBA's overlap). */
    stride: z.number().positive().optional(),
    /** A patch is kept when it holds at least this many cells. */
    minCells: z.number().int().nonnegative().default(1),
    /** µm per canvas pixel. */
    resolution: z.number().positive().default(1),
    /** Only this region's cells (with a `regionColumn` input). */
    region: z.string().optional(),
});
export type PatchGridParams = z.infer<typeof PatchGridParamsSchema>;

/** The patch table's columns, in the order they are listed. */
export const PATCH_COLUMNS = [
    { field: "patch_id", datatype: "unique" },
    { field: "sample", datatype: "text" },
    { field: "x0", datatype: "double" },
    { field: "y0", datatype: "double" },
    { field: "x1", datatype: "double" },
    { field: "y1", datatype: "double" },
    { field: "cx", datatype: "double" },
    { field: "cy", datatype: "double" },
    { field: "edge", datatype: "integer" },
    { field: "n_cells", datatype: "integer" },
] as const satisfies readonly { field: string; datatype: string }[];

/**
 * SIMBA's patch grid over a region's cells: a node with an `element` output, its rectangles in
 * the analysis frame of the cells' region and a table with one row per kept patch. Inputs: `x`, `y`, `frame` (cells to µm), and `regionColumn` with the `region` param.
 */
export const patchGridOp = defineOp<PatchGridParams, PatchGridResponse>({
    id: "patchGrid",
    version: 1,
    params: PatchGridParamsSchema,
    sizeOf: (r) => r.size * 104,
    run: {
        worker: (ctx, inputs, params) => {
            const x = columnInput(inputs, "x");
            const regionColumn = inputs.regionColumn ? columnInput(inputs, "regionColumn") : undefined;
            const request: PatchGridRequest = {
                x: numericData(x),
                y: numericData(columnInput(inputs, "y")),
                affine: affine2(frameInput(inputs, "frame")),
                sample: params.region ?? x.name,
                size: params.size,
                stride: params.stride ?? params.size / 2,
                minCells: params.minCells,
                resolution: params.resolution,
            };
            if (regionColumn && params.region !== undefined) {
                const code = regionColumn.values?.indexOf(params.region) ?? -1;
                if (code < 0) throw new Error(`Region ${params.region} not found in ${regionColumn.name}`);
                request.region = { codes: codeData(regionColumn), code };
            }
            return runInWorker("patchGrid", request, ctx.signal);
        },
    },
});

export type PatchGridNodeOptions = {
    id: string;
    /** The derived datasource's name. */
    name: string;
    /** The cells' datasource, its position columns and, to restrict to one region, its region column. */
    cells: string;
    x: string;
    y: string;
    regionField?: string;
    region?: string;
    size: number;
    stride?: number;
    minCells?: number;
    /** Kept when a node is rebuilt from its spec; no editor sets these yet. */
    resolution?: number;
    live?: ComputedNodeSpec["live"];
    /**
     * A saved grid's element coordinates where they name another region than its frame: kept
     * while the grid stays over the same cells and `withRegion`, dropped once an edit moves it.
     */
    savedCoordinates?: { cells: string; region?: string; withRegion?: string };
};

/** A patch-grid node over one datasource's cells: the element `name`, annotated by the table `name`. */
export function patchGridNodeSpec(o: PatchGridNodeOptions): ComputedNodeSpec {
    const regionField = o.region !== undefined ? o.regionField : undefined;
    const saved = o.savedCoordinates;
    const coordinatesRegion =
        saved && saved.cells === o.cells && saved.withRegion === o.region ? saved.region : o.region;
    return {
        id: o.id,
        label: `Patch grid${o.region ? ` over ${o.region}` : ""}`,
        op: patchGridOp.id,
        opVersion: patchGridOp.version,
        inputs: {
            x: { kind: "column", datasource: o.cells, field: o.x },
            y: { kind: "column", datasource: o.cells, field: o.y },
            ...(regionField ? { regionColumn: { kind: "column", datasource: o.cells, field: regionField } } : {}),
            frame: { kind: "frame", datasource: o.cells, region: o.region },
        },
        params: {
            size: o.size,
            ...(o.stride ? { stride: o.stride } : {}),
            minCells: o.minCells ?? 1,
            ...(o.resolution !== undefined && o.resolution !== 1 ? { resolution: o.resolution } : {}),
            ...(regionField ? { region: o.region } : {}),
        },
        ...(o.live ? { live: o.live } : {}),
        output: {
            kind: "element",
            elementType: "shapes",
            name: o.name,
            coordinates: { datasource: o.cells, ...(coordinatesRegion ? { region: coordinatesRegion } : {}) },
            table: { name: o.name, key: "patch_id", columns: [...PATCH_COLUMNS] },
        },
    };
}
