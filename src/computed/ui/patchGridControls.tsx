import { Slider, TextField, Typography } from "@mui/material";
import { useEffect, useState } from "react";
import type DataStore from "@/datastore/DataStore";
import { showFeaturePreviews } from "@/lib/browserSettings";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { type ComputedNodeSpec, outputTable } from "../computedSpec";
import type { ProjectComputed } from "../derivedDataSources";
import { type PatchGridNodeOptions, PatchGridParamsSchema, patchGridOp } from "../ops/patchGrid";

/** Patch side range; the slider spends its travel evenly in log size (an `"exp"` warp). */
const MIN_SIZE = 50;
const MAX_SIZE = 600;
const toSlider = (size: number) => Math.log(size / MIN_SIZE) / Math.log(MAX_SIZE / MIN_SIZE);
const fromSlider = (t: number) => Math.round(MIN_SIZE * (MAX_SIZE / MIN_SIZE) ** t);

export type Cells = { name: string; x: string; y: string; regionField?: string; regions: string[] };

/** What a patch grid needs of a datasource: positions, and regions if it has them. */
export function cellsOf(dataStore: DataStore): Cells | undefined {
    const r = dataStore.regions;
    const [x, y] = r?.position_fields ?? [];
    if (!x || !y) return undefined;
    return {
        name: dataStore.name,
        x,
        y,
        regionField: r?.region_field,
        regions: Object.keys(r?.all_regions ?? {}),
    };
}

/** Every datasource a patch grid can be laid over: those with positions. */
export function patchGridSources(dataStores: Iterable<DataStore>): Cells[] {
    return [...dataStores].flatMap((ds) => {
        const cells = cellsOf(ds);
        return cells ? [cells] : [];
    });
}

/**
 * Whether a new patch grid is offered over any of `dataStores`. Computed elements are a feature
 * preview, so only while previews show; a patch grid a saved view already has loads and can be
 * edited either way.
 */
export function canMakePatchGrid(computed: ProjectComputed | undefined, dataStores: Iterable<DataStore>): boolean {
    return computed !== undefined && showFeaturePreviews() && patchGridSources(dataStores).length > 0;
}

function regionFile(dataStore: DataStore, region: string | undefined): string | undefined {
    const entry: { spatial?: { file?: string } } | undefined = region
        ? dataStore.regions?.all_regions?.[region]
        : undefined;
    return entry?.spatial?.file;
}

/**
 * The region of `source` that shows the same sample as `region` of `chart`: the same region when
 * they are one datasource, else the region whose SpatialData store is the same file (e.g. the
 * FLIM and IMC regions of `Leap035.zarr`). Falls back to the source's first region.
 */
export function matchingRegion(source: DataStore, chart: DataStore, region: string | undefined): string | undefined {
    const regions = Object.keys(source.regions?.all_regions ?? {});
    if (source === chart && region && regions.includes(region)) return region;
    const file = regionFile(chart, region);
    return (file && regions.find((r) => regionFile(source, r) === file)) || regions[0];
}

/** Options to rebuild a patch-grid node with, read back from its spec. */
export function patchGridOptions(computed: ProjectComputed, nodeId: string): PatchGridNodeOptions | undefined {
    const spec = computed.runtime.spec(nodeId);
    const table = spec && outputTable(spec);
    if (!spec || spec.op !== patchGridOp.id || !table) return undefined;
    const { x, y, regionColumn, frame } = spec.inputs;
    const params = PatchGridParamsSchema.safeParse(spec.params);
    if (x?.kind !== "column" || y?.kind !== "column" || !params.success) return undefined;
    if (typeof x.field !== "string" || typeof y.field !== "string") return undefined;
    // the region the grid is over: its param only when a region column filters the cells, so
    // otherwise its frame's, even when that names none (its datasource's own scale); its
    // element's coordinates' only for a grid with no frame
    const region = params.data.region ?? (frame?.kind === "frame" ? frame.region : elementRegion(spec));
    const coordinatesRegion = elementRegion(spec);
    return {
        id: spec.id,
        name: table.name,
        cells: x.datasource,
        x: x.field,
        y: y.field,
        // only a grid whose cells are filtered to a region keeps its region column: with the
        // fallback region below, the pair would otherwise write a filter the grid never had
        regionField:
            params.data.region !== undefined &&
            regionColumn?.kind === "column" &&
            typeof regionColumn.field === "string"
                ? regionColumn.field
                : undefined,
        region,
        size: params.data.size,
        stride: params.data.stride,
        minCells: params.data.minCells,
        resolution: params.data.resolution,
        live: spec.live,
        ...(coordinatesRegion !== region
            ? { savedCoordinates: { cells: x.datasource, region: coordinatesRegion, withRegion: region } }
            : {}),
    };
}

function elementRegion(spec: ComputedNodeSpec): string | undefined {
    const out = spec.output;
    if (out.kind !== "element") return undefined;
    return out.coordinates.region;
}

export function uniqueName(base: string, taken: (name: string) => boolean) {
    let name = base;
    for (let i = 2; taken(name); i++) name = `${base}_${i}`;
    return name;
}

/** The unit of the frame a datasource's region is analysed in: µm only when the store says so. */
export function useFrameUnit(cells: string | undefined, region: string | undefined) {
    const [unit, setUnit] = useState("µm");
    useEffect(() => {
        if (!cells) return;
        let current = true;
        resolveAnalysisFrame(window.mdv.chartManager.getDataSource(cells), region).then(
            (frame) => current && setUnit(frame.unit),
            () => {},
        );
        return () => {
            current = false;
        };
    }, [cells, region]);
    return unit;
}

/** Patch size (log slider, in the frame's unit) and the minimum cells a kept patch holds. */
export function PatchGridParamFields({
    size,
    minCells,
    unit,
    onChange,
}: {
    size: number;
    minCells: number;
    unit: string;
    onChange(patch: { size?: number; minCells?: number }): void;
}) {
    return (
        <>
            <Typography variant="body2">
                Patch size: {size} {unit}
            </Typography>
            <Slider
                value={toSlider(size)}
                min={0}
                max={1}
                step={0.001}
                scale={fromSlider}
                valueLabelDisplay="auto"
                valueLabelFormat={(v) => `${v} ${unit}`}
                onChange={(_, t) => typeof t === "number" && onChange({ size: fromSlider(t) })}
            />
            <TextField
                label="Minimum cells per patch"
                type="number"
                size="small"
                fullWidth
                value={minCells}
                slotProps={{ htmlInput: { min: 0 } }}
                onChange={(e) => {
                    const v = Number.parseInt(e.target.value, 10);
                    if (Number.isFinite(v) && v >= 0) onChange({ minCells: v });
                }}
                sx={{ mt: 1 }}
            />
        </>
    );
}
