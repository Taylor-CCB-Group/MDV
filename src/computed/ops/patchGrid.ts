import { z } from "zod";
import type { ComputedNodeSpec, Partition } from "@/computed/computedSpec";
import { columnInput, frameInput } from "@/computed/inputs";
import { defineOp } from "@/computed/ops";
import { runInWorker } from "@/computed/runInWorker";
import { affine2 } from "@/spatial_stats/analysisFrame";
import { numericData } from "@/spatial_stats/crossPcf";
import type { PatchGridRequest, PatchGridResponse } from "./patchGridCompute";

export const PatchGridParamsSchema = z.object({
    /** Patch side, µm. */
    size: z.number().positive().meta({ label: "Patch size", units: "µm", step: 10 }),
    /** Distance between patch origins, µm. Default: half the size (SIMBA's overlap). */
    stride: z.number().positive().optional().meta({ label: "Stride", units: "µm", help: "Half the size by default" }),
    /** A patch is kept when it holds at least this many cells. */
    minCells: z.number().int().nonnegative().default(1).meta({ label: "Fewest cells" }),
    /** µm per canvas pixel. */
    resolution: z.number().positive().default(1).meta({ label: "Resolution", units: "µm per pixel" }),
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
 * SIMBA's patch grid over a sample's cells: a node with an `element` output, its rectangles in
 * the analysis frame of the sample and a table with one row per kept patch. Inputs: `x`, `y` and
 * `frame` (cells to µm). Partitioned by sample, each run gets one sample's cells and frame, and
 * the sample prefixes its patch ids, so samples' tables stack without clashing.
 *
 * Version 2: the sample comes from the partition, not a `region` param over a `regionColumn`.
 */
export const patchGridOp = defineOp<typeof PatchGridParamsSchema, PatchGridResponse>(
    {
        name: "patchGrid",
        version: 2,
        label: "Patch grid",
        describe: "SIMBA's grid of square patches over a sample's cells, keeping the patches with enough cells.",
        category: "Image & grid",
        help: {
            detail: "Lays square patches of side `size` µm over the cells' bounding box, their origins `stride` µm apart (by default half the size, so neighbouring patches overlap by half, as SIMBA's do). A patch is kept when it holds at least `minCells` cells. Gives the patches as shapes in the cells' analysis frame, with a table of one row per kept patch: its id, sample, corners, centre, whether it touches the edge, and its cell count. Run per sample, each sample's patches are gridded on their own.",
        },
        inputs: [
            { name: "x", kind: "column", label: "x", describe: "The cells' x position." },
            { name: "y", kind: "column", label: "y", describe: "The cells' y position." },
            { name: "frame", kind: "frame", label: "Analysis frame", describe: "Maps the cells' positions to µm." },
        ],
        outputs: [{ name: "patches", kind: "shapes", label: "Patches", describe: "Patch rectangles and their table." }],
        params: PatchGridParamsSchema,
    },
    {
        perSample: true,
        sizeOf: (r) => r.size * 104,
        run: {
            worker: (ctx, inputs, params) => {
                const x = columnInput(inputs, "x");
                const request: PatchGridRequest = {
                    x: numericData(x),
                    y: numericData(columnInput(inputs, "y")),
                    affine: affine2(frameInput(inputs, "frame")),
                    sample: ctx.sample ?? x.name,
                    size: params.size,
                    stride: params.stride ?? params.size / 2,
                    minCells: params.minCells,
                    resolution: params.resolution,
                };
                return runInWorker("patchGrid", request, ctx.signal);
            },
        },
    },
);

export type PatchGridNodeOptions = {
    id: string;
    /** The derived datasource's name. */
    name: string;
    /** The cells' datasource and its position columns. */
    cells: string;
    x: string;
    y: string;
    /**
     * Run per sample of the cells' regions (a datasource with regions), each sample pulled when
     * something draws it; `only`, to keep some samples out of scope. Absent: one grid over every cell.
     */
    partition?: Partition;
    size: number;
    stride?: number;
    minCells?: number;
    /**
     * An unpartitioned grid's fixed frame and element coordinates, by region: kept from a grid
     * saved before partitions so an edit doesn't change its frame. Ignored for a partitioned grid.
     */
    frameRegion?: string;
    coordinatesRegion?: string;
    /** Kept when a node is rebuilt from its spec; no editor sets these yet. */
    resolution?: number;
    live?: ComputedNodeSpec["live"];
};

/** A patch-grid node over one datasource's cells: the element `name`, annotated by the table `name`. */
export function patchGridNodeSpec(o: PatchGridNodeOptions): ComputedNodeSpec {
    // over another datasource's samples, the cells could not be read sample by sample
    const partition = o.partition && { ...o.partition, datasource: o.cells };
    return {
        id: o.id,
        label: "Patch grid",
        op: patchGridOp.name,
        opVersion: patchGridOp.version,
        inputs: {
            x: { kind: "column", datasource: o.cells, field: o.x },
            y: { kind: "column", datasource: o.cells, field: o.y },
            frame: {
                kind: "frame",
                datasource: o.cells,
                ...(!partition && o.frameRegion !== undefined ? { region: o.frameRegion } : {}),
            },
        },
        params: {
            size: o.size,
            ...(o.stride ? { stride: o.stride } : {}),
            minCells: o.minCells ?? 1,
            ...(o.resolution !== undefined && o.resolution !== 1 ? { resolution: o.resolution } : {}),
        },
        ...(partition ? { partition } : {}),
        ...(o.live ? { live: o.live } : {}),
        output: {
            kind: "element",
            elementType: "shapes",
            name: o.name,
            coordinates: {
                datasource: o.cells,
                ...(!partition && o.coordinatesRegion !== undefined ? { region: o.coordinatesRegion } : {}),
            },
            table: { name: o.name, key: "patch_id", columns: [...PATCH_COLUMNS] },
        },
    };
}
