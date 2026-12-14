import AccountTreeOutlinedIcon from "@mui/icons-material/AccountTreeOutlined";
import {
    Alert,
    Button,
    FormControl,
    InputLabel,
    MenuItem,
    Select,
    type SelectChangeEvent,
    ToggleButton,
    ToggleButtonGroup,
    Typography,
} from "@mui/material";
import { observer } from "mobx-react-lite";
import { type ReactNode, useState } from "react";
import { type PatchGridNodeOptions, patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { appViewSource } from "@/computed/pruneNodes";
import { PatchStatsStrip } from "@/computed/ui/PatchStatsStrip";
import {
    PatchGridParamFields,
    patchGridOptions,
    patchGridSources,
    sameSampleRegion,
    useFrameUnit,
} from "@/computed/ui/patchGridControls";
import { setPatchGridCells } from "@/computed/ui/patchGridLayer";
import { zonalNodesFor } from "@/computed/ui/patchStats";
import { DEFAULT_COMPUTED_COLOR_BY } from "@/react/spatialdata/computed_element_layers";
import { useRenderStackEntry } from "@/react/spatialdata/render_stack_control";
import { useChart } from "../../context";
import { useChartManager } from "../../hooks";
import { PreviewChip } from "../BrowserSettingsSection";
import type { SpatialDataMdvReact, SpatialDataMdvReactConfig } from "../SpatialDataMDVReact";
import { ComputedTableSummary } from "./ElementTableBadge";

function Labeled({ id, label, children }: { id: string; label: string; children: ReactNode }) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>{label}</InputLabel>
            {children}
        </FormControl>
    );
}

/**
 * A layer drawing a computed element (a patch grid): what it is laid over, its node's params
 * (which recompute the element and its table as they are edited), and how the layer is drawn.
 * This is the node's provenance card, shown where the layer is.
 *
 * The cells may be any datasource with positions, not only the chart's: the element is in the
 * analysis frame, which the chart maps into its own.
 */
const ComputedLayerPanel = observer(function ComputedLayerPanel({
    entryId,
    nodeId,
}: {
    entryId: string;
    nodeId: string;
}) {
    const cm = useChartManager();
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const computed = cm.computed;
    const { entry, patchProps } = useRenderStackEntry(entryId);
    const options = computed ? patchGridOptions(computed, nodeId) : undefined;
    const cellsStore = options ? cm.dsIndex[options.cells]?.dataStore : undefined;
    // the sample this chart shows, as the grid's cells name it: what it draws, and what new
    // statistics read the images of
    const sample = cellsStore && sameSampleRegion(cellsStore, chart.dataStore, chart.config.region);
    const unit = useFrameUnit(options?.cells, sample ?? undefined);
    const [error, setError] = useState<string>();

    if (!computed || !options) {
        return (
            <Alert severity="warning">
                What this layer draws is not in this project's computed graph, so it cannot be drawn. Its node may have
                been removed, or not saved with the project.
            </Alert>
        );
    }

    const sources = patchGridSources(cm.dataSources.map((d) => d.dataStore));
    const source = sources.find((s) => s.name === options.cells);
    const store = cm.dsIndex[options.name]?.dataStore;
    const columns = store ? store.columns.filter((c) => c.datatype !== "unique") : [];
    const colorBy = typeof entry?.props.colorBy === "string" ? entry.props.colorBy : DEFAULT_COMPUTED_COLOR_BY;
    const draw = entry?.props.draw === "shapes" ? "shapes" : "tiles";
    // statistics read the images of this cells datasource and region: another would pair them
    // with patches somewhere else
    const hasStats = zonalNodesFor(computed.runtime, nodeId).length > 0;

    const update = (patch: Partial<PatchGridNodeOptions>) => {
        try {
            computed.runtime.replaceNode(patchGridNodeSpec({ ...options, ...patch }));
            setError(undefined);
        } catch (e) {
            setError(e instanceof Error ? e.message : String(e));
        }
    };
    // the table is named after the new cells while it has the name it was given
    const setSource = (e: SelectChangeEvent) => {
        const next = sources.find((s) => s.name === e.target.value);
        if (!next) return;
        setPatchGridCells(computed, nodeId, next, { views: appViewSource(cm), exists: (n) => !!cm.dsIndex[n] }).then(
            () => setError(undefined),
            (e) => setError(e instanceof Error ? e.message : String(e)),
        );
    };
    const only = options.partition?.only;

    return (
        <div className="grid gap-3">
            <ComputedTableSummary nodeId={nodeId} />
            <Typography variant="caption" color="text.secondary">
                SIMBA's square patches over a datasource's cells, at half-size stride, kept when they hold enough cells.
                Recomputed as you edit. Saving the view saves how it is made, not its rows.
            </Typography>
            <Typography variant="caption" color="text.secondary">
                <PreviewChip /> Still taking shape: its behaviour and how it is saved may change.
            </Typography>
            <Labeled id={`${entryId}-source`} label="Cells">
                <Select
                    labelId={`${entryId}-source`}
                    label="Cells"
                    value={options.cells}
                    onChange={setSource}
                    disabled={hasStats}
                >
                    {sources.map((s) => (
                        <MenuItem key={s.name} value={s.name}>
                            {s.name}
                        </MenuItem>
                    ))}
                </Select>
            </Labeled>
            {options.partition && (
                <Typography variant="caption" color="text.secondary">
                    {only
                        ? `Only for ${only.join(", ")}.`
                        : `Per sample of ${options.cells} (${source?.regions.length ?? "?"}): each sample is computed when a chart shows it.`}
                    {only && !hasStats && (
                        <>
                            {" "}
                            <Button
                                size="small"
                                onClick={() => update({ partition: { kind: "samples", datasource: options.cells } })}
                            >
                                Every sample
                            </Button>
                        </>
                    )}
                </Typography>
            )}
            {hasStats && (
                <Typography variant="caption" color="text.secondary">
                    Remove the patch statistics to change the cells: they read
                    {only ? ` ${only.join(", ")}'s` : " this sample's"} images.
                </Typography>
            )}
            <div>
                <PatchGridParamFields
                    size={options.size}
                    minCells={options.minCells ?? 1}
                    unit={unit}
                    onChange={update}
                />
            </div>
            {error && <Alert severity="error">{error}</Alert>}
            <div>
                <Button
                    size="small"
                    variant="outlined"
                    startIcon={<AccountTreeOutlinedIcon />}
                    onClick={() => computed.graphView.show({ node: nodeId })}
                >
                    Show in computed graph
                </Button>
            </div>
            <PatchStatsStrip
                computed={computed}
                patchNode={nodeId}
                cells={options.cells}
                region={sample}
                onColorBy={(field) => patchProps({ colorBy: field })}
            />
            <Labeled id={`${entryId}-color-by`} label="Colour by">
                <Select
                    labelId={`${entryId}-color-by`}
                    label="Colour by"
                    value={columns.some((c) => c.field === colorBy) ? colorBy : ""}
                    onChange={(e) => patchProps({ colorBy: e.target.value })}
                >
                    {columns.map((c) => (
                        <MenuItem key={c.field} value={c.field}>
                            {c.name}
                        </MenuItem>
                    ))}
                </Select>
            </Labeled>
            <div className="grid gap-1">
                <ToggleButtonGroup
                    size="small"
                    exclusive
                    value={draw}
                    onChange={(_, v) => v && patchProps({ draw: v })}
                    aria-label="draw"
                >
                    <ToggleButton value="tiles">Tiles</ToggleButton>
                    <ToggleButton value="shapes">Whole patches</ToggleButton>
                </ToggleButtonGroup>
                <Typography variant="caption" color="text.secondary">
                    {draw === "tiles"
                        ? "Each patch as the stride-sized square at its centre, so the overlapping patches cover the region once."
                        : "Each patch at its full size. At half-size stride neighbouring patches overlap."}
                </Typography>
            </div>
        </div>
    );
});

export default ComputedLayerPanel;
