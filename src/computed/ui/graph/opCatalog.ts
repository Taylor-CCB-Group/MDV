import type { ParamSpec } from "intraspatial/graph";

/**
 * What the graph editor says about each op: its name, where the palette lists it, what it needs
 * and makes, and the params it can edit without an inspector of its own.
 *
 * This lives beside the editor, not on `ComputedOp`, because the ops are also bundled into the
 * compute worker, which has no use for any of it. Params use intraspatial's `ParamSpec`, so a
 * control reads the same here as in the intraspatial composer (units, range, warp).
 */
export type OpEntry = {
    id: string;
    label: string;
    group: string;
    about: string;
    /** What it reads, in words; `optional` ones are shown as such. */
    needs: { what: string; optional?: boolean }[];
    makes: { what: string; detail: string }[];
    /** Params a generic control can edit (others are edited by the op's own inspector, or not at all). */
    params?: ParamSpec[];
    /** Whether the editor can add it. Cross-PCF is made by its chart, not saved as a graph node yet. */
    addable: boolean;
};

export const OP_CATALOG: readonly OpEntry[] = [
    {
        id: "patchGrid",
        label: "Patch grid",
        group: "Regions",
        about: "SIMBA's square patches at half-size stride over a datasource's cells, kept where they hold enough cells.",
        needs: [
            { what: "Cell positions (x, y)" },
            { what: "A frame in µm" },
            { what: "A region column", optional: true },
        ],
        makes: [
            { what: "Patches", detail: "Rectangles in the frame, drawn as a spatial layer" },
            { what: "A table of patches", detail: "patch_id, sample, n_cells, cx, cy, edge" },
        ],
        params: [
            {
                name: "size",
                type: "number",
                default: 300,
                min: 50,
                max: 600,
                warp: "exp",
                units: "µm",
                describe: "Patch side",
            },
            {
                name: "minCells",
                type: "int",
                default: 1,
                min: 0,
                describe: "A patch is kept when it holds this many cells",
            },
        ],
        addable: true,
    },
    {
        id: "zonalStats",
        label: "Zonal stats",
        group: "Per-patch statistics",
        about: "Median, IQR and other statistics of image channels within each patch, on the GPU, tile by tile.",
        needs: [
            { what: "Regions from a patch grid" },
            { what: "Image channels" },
            { what: "Support rasters: count only where labels or a channel are non-zero", optional: true },
        ],
        makes: [{ what: "Columns on the patch table", detail: "One per channel and statistic, joined on patch_id" }],
        addable: true,
    },
    {
        id: "anchorScreen",
        label: "Anchor screen",
        group: "Screens",
        about: "Spearman ρ of an anchor column against each feature over the patches, per sample, with p from shuffling the anchor.",
        needs: [
            { what: "A table with numeric columns" },
            { what: "A samples column" },
            { what: "The table's filter: reruns on the patches it passes", optional: true },
        ],
        makes: [
            { what: "A screen table", detail: "One row per sample and feature: ρ, |ρ|, p, n_finite" },
            { what: "A table chart", detail: "Opened in this view, sorted by |ρ|" },
        ],
        params: [
            {
                name: "minFinite",
                type: "int",
                default: 3,
                min: 2,
                describe: "Skip a sample with fewer patches where both columns are finite",
            },
            { name: "seed", type: "int", default: 0, describe: "Seeds each sample's shuffles" },
        ],
        addable: true,
    },
    {
        id: "crossPcf",
        label: "Cross-PCF",
        group: "Spatial statistics",
        about: "Pair correlation between cell types inside a domain, with optional edge correction.",
        needs: [{ what: "Cell positions and a type column" }, { what: "A domain: a region outline or a gate" }],
        makes: [{ what: "PCF curves for each pair of types", detail: "Shown by the cross-PCF chart" }],
        addable: false,
    },
];

export function opEntry(id: string): OpEntry | undefined {
    return OP_CATALOG.find((e) => e.id === id);
}

/** The palette's groups, in catalogue order. */
export function opGroups(): { group: string; ops: OpEntry[] }[] {
    const groups: { group: string; ops: OpEntry[] }[] = [];
    for (const op of OP_CATALOG) {
        const g = groups.find((x) => x.group === op.group);
        if (g) g.ops.push(op);
        else groups.push({ group: op.group, ops: [op] });
    }
    return groups;
}
