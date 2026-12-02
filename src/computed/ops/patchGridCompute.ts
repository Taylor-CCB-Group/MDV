import { type MaskRuns, patchGrid, pointPixels } from "intraspatial/spatial/patchGrid";
import { type Affine2, applyAffine2 } from "@/spatial_stats/analysisFrame";
import type { CodeArray, NumericArray } from "@/spatial_stats/crossPcfCompute";

/** What the compute worker is sent: plain data, so it runs off the main thread. */
export type PatchGridRequest = {
    x: NumericArray;
    y: NumericArray;
    /** Only rows whose code is `code` (one region's cells). */
    region?: { codes: CodeArray; code: number };
    /** Data coordinates to µm. */
    affine: Affine2;
    /** Written to every row's `sample`, and prefixed to its `patch_id`. */
    sample: string;
    /** Patch side and stride, µm. */
    size: number;
    stride: number;
    /** A patch is kept when it holds at least this many cells. */
    minCells: number;
    /** µm per canvas pixel: how finely patch edges and cell positions are snapped. */
    resolution: number;
};

/**
 * The patch table, column by column (a `DerivedTable`), and the patches' geometry: row i's
 * corners as `[x, y] × 4` at `geometry[8i … 8i + 8)`, in the analysis frame (where the bounds
 * columns are). `tiles` is the same for each patch's stride-sized centre square: patches at
 * half-size stride overlap, and their tiles cover the region once, so they are what a map draws.
 */
export type PatchGridResponse = {
    size: number;
    geometry: Float32Array;
    tiles: Float32Array;
    columns: {
        patch_id: string[];
        sample: string[];
        x0: Float32Array;
        y0: Float32Array;
        x1: Float32Array;
        y1: Float32Array;
        cx: Float32Array;
        cy: Float32Array;
        edge: Float32Array;
        n_cells: Float32Array;
    };
};

function patchTable(n: number, sample: string): PatchGridResponse {
    const f = () => new Float32Array(n);
    return {
        size: n,
        geometry: new Float32Array(n * 8),
        tiles: new Float32Array(n * 8),
        columns: {
            patch_id: new Array<string>(n).fill(""),
            sample: new Array<string>(n).fill(sample),
            x0: f(),
            y0: f(),
            x1: f(),
            y1: f(),
            cx: f(),
            cy: f(),
            edge: f(),
            n_cells: f(),
        },
    };
}

/** Row i's corners in `quads`, anticlockwise from (x0, y0). */
function setRect(quads: Float32Array, i: number, x0: number, y0: number, x1: number, y1: number) {
    quads.set([x0, y0, x1, y0, x1, y1, x0, y1], i * 8);
}

/** A mask that is support everywhere: the footprint when it is the cells' bounding box. */
function fullMask(width: number, height: number): MaskRuns {
    const rowStart = new Uint32Array(height + 1);
    for (let y = 0; y <= height; y++) rowStart[y] = y;
    return { width, height, rowStart, x0: new Uint32Array(height), x1: new Uint32Array(height).fill(width) };
}

/**
 * SIMBA-style square patches over a region's cells (intraspatial `patchGrid`): a lattice of
 * `size` µm squares at `stride`, laid over the footprint, each kept when it holds at least
 * `minCells` cells.
 *
 * The footprint is the cells' bounding box until SpatialData rasters can be inputs (then it is the
 * acquired-area mask, as in SIMBA). Patch bounds are in µm, in the frame the cells were mapped to.
 */
export function patchGridCompute(req: PatchGridRequest): PatchGridResponse {
    const { x, y, region, affine, resolution } = req;
    const ux: number[] = [];
    const uy: number[] = [];
    for (let i = 0; i < x.length; i++) {
        if (region && region.codes[i] !== region.code) continue;
        const [px, py] = applyAffine2(affine, x[i], y[i]);
        if (!Number.isFinite(px) || !Number.isFinite(py)) continue;
        ux.push(px);
        uy.push(py);
    }
    if (ux.length === 0) return patchTable(0, req.sample);
    let minX = Number.POSITIVE_INFINITY;
    let minY = Number.POSITIVE_INFINITY;
    let maxX = Number.NEGATIVE_INFINITY;
    let maxY = Number.NEGATIVE_INFINITY;
    for (let i = 0; i < ux.length; i++) {
        minX = Math.min(minX, ux[i]);
        maxX = Math.max(maxX, ux[i]);
        minY = Math.min(minY, uy[i]);
        maxY = Math.max(maxY, uy[i]);
    }
    // canvas pixels of `resolution` µm, origin at the cells' corner; pixel centres at integers
    const ox = Math.floor(minX / resolution) * resolution;
    const oy = Math.floor(minY / resolution) * resolution;
    const width = Math.floor((maxX - ox) / resolution) + 1;
    const height = Math.floor((maxY - oy) / resolution) + 1;
    // into canvas pixels in place: the frame coordinates are not needed again
    for (let i = 0; i < ux.length; i++) {
        ux[i] = (ux[i] - ox) / resolution;
        uy[i] = (uy[i] - oy) / resolution;
    }
    const px = ux;
    const py = uy;

    const grid = patchGrid({
        footprint: fullMask(width, height),
        size: req.size,
        stride: req.stride,
        units: "um",
        pixelSize: resolution,
        rules: [{ kind: "count", name: "n_cells", points: pointPixels(px, py, width, height), min: req.minCells }],
    });

    const out = patchTable(grid.patches.length, req.sample);
    const c = out.columns;
    // a patch's tile: the stride-sized square at its centre (the whole patch when stride ≥ size)
    const tileHalf = Math.min(req.stride, req.size) / 2;
    for (const [i, p] of grid.patches.entries()) {
        // SIMBA's `patch_%05d`, by index among every candidate
        c.patch_id[i] = `${req.sample}:patch_${String(p.id).padStart(5, "0")}`;
        c.x0[i] = ox + p.x0 * resolution;
        c.y0[i] = oy + p.y0 * resolution;
        c.x1[i] = ox + p.x1 * resolution;
        c.y1[i] = oy + p.y1 * resolution;
        c.cx[i] = (c.x0[i] + c.x1[i]) / 2;
        c.cy[i] = (c.y0[i] + c.y1[i]) / 2;
        c.edge[i] = p.edge ? 1 : 0;
        c.n_cells[i] = p.support[0];
        setRect(out.geometry, i, c.x0[i], c.y0[i], c.x1[i], c.y1[i]);
        const h = Math.min(tileHalf, (c.x1[i] - c.x0[i]) / 2);
        setRect(out.tiles, i, c.cx[i] - h, c.cy[i] - h, c.cx[i] + h, c.cy[i] + h);
    }
    return out;
}
