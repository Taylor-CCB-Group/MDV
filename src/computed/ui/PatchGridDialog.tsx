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
    Typography,
} from "@mui/material";
import { observer } from "mobx-react-lite";
import { useEffect, useRef, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import DebugErrorComponent from "@/charts/dialogs/DebugErrorComponent";
import type DataStore from "@/datastore/DataStore";
import { PreviewChip } from "@/react/components/BrowserSettingsSection";
import { createMdvPortal } from "@/react/react_utils";
import { BaseDialog } from "@/utilities/Dialog";
import type { ProjectComputed } from "../derivedDataSources";
import { type PatchGridNodeOptions, patchGridNodeSpec, patchGridOp } from "../ops/patchGrid";
import {
    type Cells,
    cellsOf,
    cellsPartition,
    PatchGridParamFields,
    patchGridOptions,
    uniqueName,
    useFrameUnit,
} from "./patchGridControls";

/** The patch-grid node behind a derived datasource, if that is what made it. */
function patchNodeFor(computed: ProjectComputed, name: string) {
    const ds = computed.runtime.derived.get(name);
    const spec = ds?.nodes.length === 1 ? computed.runtime.spec(ds.nodes[0]) : undefined;
    return spec?.op === patchGridOp.id ? spec : undefined;
}

/** Options to rebuild the patch-grid node behind a derived datasource. */
function optionsOf(computed: ProjectComputed, name: string): PatchGridNodeOptions | undefined {
    const spec = patchNodeFor(computed, name);
    return spec && patchGridOptions(computed, spec.id);
}

export function isPatchGridDataSource(computed: ProjectComputed, name: string) {
    return patchNodeFor(computed, name) !== undefined;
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
    // the sample a partitioned grid computes while the dialog is open: one, of however many
    const [region, setRegion] = useState(existing?.partition?.only?.[0] ?? cells?.regions[0] ?? "");
    const [size, setSize] = useState(existing?.size ?? 300);
    const [minCells, setMinCells] = useState(existing?.minCells ?? 10);
    const [creating, setCreating] = useState(false);
    const [error, setError] = useState<string>();

    const cm = window.mdv.chartManager;
    // editing a patch table: its source's regions, so another can be chosen
    const sourceStore = existing ? cm.dsIndex[existing.cells]?.dataStore : undefined;
    const source = cells ?? (sourceStore ? cellsOf(sourceStore) : undefined);
    const regions = existing?.partition?.only ?? source?.regions ?? [];
    const partitioned = existing ? existing.partition !== undefined : !!cells && cellsPartition(cells) !== undefined;
    // a create still computing when the dialog closes is abandoned, not added to the view;
    // set on mount too, as StrictMode runs the cleanup once before mounting again
    const closed = useRef(false);
    useEffect(() => {
        closed.current = false;
        return () => {
            closed.current = true;
        };
    }, []);

    const unit = useFrameUnit(existing?.cells ?? cells?.name, region || undefined);
    // the open dialog keeps its sample computed: edits recompute it, and only it
    useEffect(
        () => (editing && existing?.partition && region ? computed.pull(editing, region) : undefined),
        [computed, editing, existing?.partition, region],
    );

    const apply = (patch: { region?: string; size?: number; minCells?: number }) => {
        if (patch.region !== undefined) setRegion(patch.region);
        if (patch.size !== undefined) setSize(patch.size);
        if (patch.minCells !== undefined) setMinCells(patch.minCells);
        if (!existing) return;
        try {
            if (patch.size === undefined && patch.minCells === undefined) return;
            computed.runtime.replaceNode(
                patchGridNodeSpec({
                    ...existing,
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
            const partition = cellsPartition(cells);
            const held = await computed.create(
                patchGridNodeSpec({ id, name, cells: cells.name, x: cells.x, y: cells.y, partition, size, minCells }),
                partition && region ? region : undefined,
            );
            if (closed.current) {
                held.release();
                computed.removeNodes([id]);
                return;
            }
            // the view holds it once it is in the view
            await cm.viewManager.addDataSourceToView(name, defaultCharts(name)).finally(held.release);
            setEditing(name);
        } catch (e) {
            setError(e instanceof Error ? e.message : String(e));
        } finally {
            setCreating(false);
        }
    };

    const run = existing ? computed.runtime.run(existing.id, existing.partition ? region : undefined) : undefined;
    const binding = editing ? computed.binding(editing) : undefined;
    const rows = editing ? cm.dsIndex[editing]?.dataStore.size : undefined;
    const status = run?.error
        ? `Error: ${run.error}`
        : run?.status === "running"
          ? "Computing…"
          : rows !== undefined
            ? `${rows.toLocaleString()} patches${
                  existing?.partition && binding
                      ? ` over ${binding.samplesApplied} of ${regions.length} sample${regions.length === 1 ? "" : "s"} computed so far`
                      : ""
              }`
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
            <DialogTitle>
                {editing ? `Patch grid: ${editing}` : "New patch table"}
                <PreviewChip />
            </DialogTitle>
            <DialogContent dividers>
                {!editing && (
                    <Typography variant="body2" color="text.secondary" sx={{ mb: 2 }}>
                        Square patches over {cells?.name}'s cells (SIMBA's grid, at half-size stride), kept when they
                        hold enough cells. The table recomputes as you change it. Saving the view saves how it is made,
                        not its rows: it is computed again when the project opens.
                    </Typography>
                )}
                {partitioned && regions.length > 0 && (
                    <FormControl fullWidth size="small" sx={{ mb: 2 }}>
                        <InputLabel id="patch-grid-region">Sample</InputLabel>
                        <Select
                            labelId="patch-grid-region"
                            label="Sample"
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
                <PatchGridParamFields size={size} minCells={minCells} unit={unit} onChange={apply} />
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
