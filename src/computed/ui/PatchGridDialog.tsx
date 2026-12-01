import {
    Alert,
    Button,
    Dialog,
    DialogActions,
    DialogContent,
    DialogTitle,
    FormControl,
    InputLabel,
    MenuItem,
    Select,
    Slider,
    TextField,
    Typography,
} from "@mui/material";
import { observer } from "mobx-react-lite";
import { useEffect, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import DebugErrorComponent from "@/charts/dialogs/DebugErrorComponent";
import type DataStore from "@/datastore/DataStore";
import { createMdvPortal } from "@/react/react_utils";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { BaseDialog } from "@/utilities/Dialog";
import type { ProjectComputed } from "../derivedDataSources";
import { type PatchGridNodeOptions, PatchGridParamsSchema, patchGridNodeSpec, patchGridOp } from "../ops/patchGrid";

/** Patch side range, µm; the slider spends its travel evenly in log size (an `"exp"` warp). */
const MIN_SIZE = 50;
const MAX_SIZE = 600;
const toSlider = (size: number) => Math.log(size / MIN_SIZE) / Math.log(MAX_SIZE / MIN_SIZE);
const fromSlider = (t: number) => Math.round(MIN_SIZE * (MAX_SIZE / MIN_SIZE) ** t);

type Cells = { name: string; x: string; y: string; regionField?: string; regions: string[] };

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

/** The patch-grid node behind a derived datasource, if that is what made it. */
function patchNodeFor(computed: ProjectComputed, name: string) {
    const ds = computed.runtime.derived.get(name);
    const spec = ds?.nodes.length === 1 ? computed.runtime.spec(ds.nodes[0]) : undefined;
    return spec?.op === patchGridOp.id ? spec : undefined;
}

/** Options to rebuild a patch-grid node with, read back from its spec. */
function optionsOf(computed: ProjectComputed, name: string): PatchGridNodeOptions | undefined {
    const spec = patchNodeFor(computed, name);
    if (spec?.output.kind !== "datasource") return undefined;
    const { x, y, regionColumn } = spec.inputs;
    const params = PatchGridParamsSchema.safeParse(spec.params);
    if (x?.kind !== "column" || y?.kind !== "column" || !params.success) return undefined;
    if (typeof x.field !== "string" || typeof y.field !== "string") return undefined;
    return {
        id: spec.id,
        name: spec.output.name,
        cells: x.datasource,
        x: x.field,
        y: y.field,
        regionField:
            regionColumn?.kind === "column" && typeof regionColumn.field === "string" ? regionColumn.field : undefined,
        region: params.data.region,
        size: params.data.size,
        stride: params.data.stride,
        minCells: params.data.minCells,
    };
}

export function isPatchGridDataSource(computed: ProjectComputed, name: string) {
    return patchNodeFor(computed, name) !== undefined;
}

function uniqueName(base: string, taken: (name: string) => boolean) {
    let name = base;
    for (let i = 2; taken(name); i++) name = `${base}_${i}`;
    return name;
}

/** The charts a new patch table opens with: the table, and patch centres coloured by cell count. */
function defaultCharts(name: string) {
    return [
        {
            type: "table_chart_react",
            title: name,
            param: ["patch_id", "sample", "n_cells", "cx", "cy", "edge"],
            position: [10, 10],
            size: [420, 400],
        },
        {
            // the deck 2D scatter the Add Chart dialog offers (`DECK_CONTOUR_SCATTER_TYPE`)
            type: "DeckContourScatter",
            title: "Patch centres",
            param: ["cx", "cy"],
            color_by: "n_cells",
            axis_scaling: "fit",
            position: [440, 10],
            size: [400, 400],
        },
    ];
}

type Props = {
    computed: ProjectComputed;
    /** Create a new patch table over these cells … */
    cells?: Cells;
    /** … or edit the one this derived datasource is. */
    dataSource?: string;
    onClose(): void;
};

/**
 * Create a patch table (a derived datasource made by a `patchGrid` node) over a datasource's
 * cells, or edit one. Edits apply as they are made, with no debounce: each aborts the grid in
 * flight, and the charts on the table follow the last one.
 */
export const PatchGridDialogComponent = observer(({ computed, cells, dataSource, onClose }: Props) => {
    const [editing, setEditing] = useState(dataSource);
    const existing = editing ? optionsOf(computed, editing) : undefined;
    const [region, setRegion] = useState(existing?.region ?? cells?.regions[0] ?? "");
    const [size, setSize] = useState(existing?.size ?? 300);
    const [minCells, setMinCells] = useState(existing?.minCells ?? 10);
    const [creating, setCreating] = useState(false);
    const [error, setError] = useState<string>();

    const regions = cells?.regions ?? (existing?.region ? [existing.region] : []);
    const cm = window.mdv.chartManager;

    // sizes are in the frame's unit, which is µm only when the store says so
    const cellsName = existing?.cells ?? cells?.name;
    const [unit, setUnit] = useState("µm");
    useEffect(() => {
        if (!cellsName) return;
        let current = true;
        resolveAnalysisFrame(cm.getDataSource(cellsName), region || undefined).then(
            (frame) => current && setUnit(frame.unit),
            () => {},
        );
        return () => {
            current = false;
        };
    }, [cm, cellsName, region]);

    const apply = (patch: { region?: string; size?: number; minCells?: number }) => {
        if (patch.region !== undefined) setRegion(patch.region);
        if (patch.size !== undefined) setSize(patch.size);
        if (patch.minCells !== undefined) setMinCells(patch.minCells);
        if (!existing) return;
        try {
            computed.runtime.replaceNode(
                patchGridNodeSpec({
                    ...existing,
                    region: patch.region ?? existing.region,
                    size: patch.size ?? existing.size,
                    minCells: patch.minCells ?? existing.minCells,
                }),
            );
        } catch (e) {
            setError(e instanceof Error ? e.message : String(e));
        }
    };

    const create = async () => {
        if (!cells) return;
        setCreating(true);
        setError(undefined);
        const name = uniqueName(`${cells.name}_patches`, (n) => !!cm.dsIndex[n] || computed.isDerived(n));
        const id = uniqueName(`${name}_grid`, (n) => computed.runtime.spec(n) !== undefined);
        try {
            await computed.create(
                patchGridNodeSpec({
                    id,
                    name,
                    cells: cells.name,
                    x: cells.x,
                    y: cells.y,
                    regionField: cells.regionField,
                    region: region || undefined,
                    size,
                    minCells,
                }),
            );
            await cm.viewManager.addDataSourceToView(name, defaultCharts(name));
            setEditing(name);
        } catch (e) {
            setError(e instanceof Error ? e.message : String(e));
        } finally {
            setCreating(false);
        }
    };

    const run = existing ? computed.runtime.run(existing.id) : undefined;
    const binding = editing ? computed.binding(editing) : undefined;
    const rows = editing ? cm.dsIndex[editing]?.dataStore.size : undefined;
    const status = run?.error
        ? `Error: ${run.error}`
        : run?.pending || run?.status === "running"
          ? "Computing…"
          : rows !== undefined
            ? `${rows.toLocaleString()} patches`
            : "";

    return (
        <Dialog
            open
            onClose={onClose}
            hideBackdrop
            disableEnforceFocus
            disableScrollLock
            // the charts behind stay usable while the patch size is dragged
            sx={{
                pointerEvents: "none",
                "& .MuiDialog-container": { justifyContent: "flex-end", alignItems: "flex-start" },
            }}
            PaperProps={{ sx: { pointerEvents: "auto", width: 360, m: 2 } }}
        >
            <DialogTitle>{editing ? `Patch grid: ${editing}` : "New patch table"}</DialogTitle>
            <DialogContent dividers>
                {!editing && (
                    <Typography variant="body2" color="text.secondary" sx={{ mb: 2 }}>
                        Square patches over {cells?.name}'s cells (SIMBA's grid, at half-size stride), kept when they
                        hold enough cells. The table is computed in this session and recomputes as you change it; it is
                        not saved with the project yet.
                    </Typography>
                )}
                {regions.length > 0 && (
                    <FormControl fullWidth size="small" sx={{ mb: 2 }}>
                        <InputLabel id="patch-grid-region">Region</InputLabel>
                        <Select
                            labelId="patch-grid-region"
                            label="Region"
                            value={region}
                            onChange={(e) => apply({ region: e.target.value })}
                        >
                            {regions.map((r) => (
                                <MenuItem key={r} value={r}>
                                    {r}
                                </MenuItem>
                            ))}
                        </Select>
                    </FormControl>
                )}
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
                    onChange={(_, t) => typeof t === "number" && apply({ size: fromSlider(t) })}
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
                        if (Number.isFinite(v) && v >= 0) apply({ minCells: v });
                    }}
                    sx={{ mt: 1 }}
                />
                {editing && (
                    <Typography variant="body2" color={run?.error ? "error" : "text.secondary"} sx={{ mt: 2 }}>
                        {status}
                        {run?.stale ? " (showing the previous grid)" : ""}
                        {binding?.status === "error" && binding.error ? ` — ${binding.error}` : ""}
                    </Typography>
                )}
                {error && (
                    <Alert severity="error" sx={{ mt: 2 }}>
                        {error}
                    </Alert>
                )}
            </DialogContent>
            <DialogActions>
                {!editing && (
                    <Button onClick={create} disabled={creating || !cells}>
                        {creating ? "Computing…" : "Create"}
                    </Button>
                )}
                <Button onClick={onClose}>{editing ? "Done" : "Cancel"}</Button>
            </DialogActions>
        </Dialog>
    );
});

/** Opens the patch-grid dialog: over `dataStore`'s cells, or on the patch table `dataStore` is. */
export class PatchGridDialog extends BaseDialog {
    root: ReturnType<typeof createMdvPortal>;
    constructor(dataStore: DataStore) {
        super({}, null);
        const computed: ProjectComputed = window.mdv.chartManager.computed;
        const derived = isPatchGridDataSource(computed, dataStore.name);
        this.root = createMdvPortal(
            <ErrorBoundary
                FallbackComponent={({ error }) => (
                    <DebugErrorComponent error={error} title="Unexpected Error: please report to developers." />
                )}
            >
                <PatchGridDialogComponent
                    computed={computed}
                    cells={derived ? undefined : cellsOf(dataStore)}
                    dataSource={derived ? dataStore.name : undefined}
                    onClose={() => this.close()}
                />
            </ErrorBoundary>,
            this.dialog,
            this,
        );
        this.outer.style.display = "none";
    }
    close(): void {
        super.close();
        this.root.unmount();
    }
}
