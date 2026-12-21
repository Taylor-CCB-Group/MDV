import {
    closestCenter,
    DndContext,
    type DragEndEvent,
    type DragMoveEvent,
    type DragOverEvent,
    type DragStartEvent,
    PointerSensor,
    useSensor,
    useSensors,
} from "@dnd-kit/core";
import { SortableContext, useSortable, verticalListSortingStrategy } from "@dnd-kit/sortable";
import { CSS } from "@dnd-kit/utilities";
import AccountTreeOutlinedIcon from "@mui/icons-material/AccountTreeOutlined";
import AddIcon from "@mui/icons-material/Add";
import ChevronRightIcon from "@mui/icons-material/ChevronRight";
import DragIndicatorIcon from "@mui/icons-material/DragIndicator";
import ErrorOutlineIcon from "@mui/icons-material/ErrorOutline";
import ExpandMoreIcon from "@mui/icons-material/ExpandMore";
import HighlightOffIcon from "@mui/icons-material/HighlightOff";
import InfoOutlinedIcon from "@mui/icons-material/InfoOutlined";
import LayersClearIcon from "@mui/icons-material/LayersClear";
import WarningAmberIcon from "@mui/icons-material/WarningAmber";
import {
    Alert,
    AlertTitle,
    Button,
    Checkbox,
    Collapse,
    Divider,
    IconButton,
    ListSubheader,
    Menu,
    MenuItem,
    Slider,
    TextField,
    Typography,
} from "@mui/material";
import type { ElementIssue } from "@spatialdata/core";
import {
    findRenderStackEntry,
    type RenderStack,
    type RenderStackSpatialElementType,
    walkRenderStackEntries,
} from "@spatialdata/layers";
import type { LayerConfig } from "@spatialdata/vis";
import { action } from "mobx";
import { observer } from "mobx-react-lite";
import { type KeyboardEvent, useCallback, useEffect, useMemo, useRef, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import type { GridBySpec } from "@/charts/charts";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import { appViewSource, pruneComputedNodes } from "@/computed/pruneNodes";
import { canMakePatchGrid } from "@/computed/ui/patchGridControls";
import { addPatchGridNode } from "@/computed/ui/patchGridLayer";
import { dataQualityNotesSetting } from "@/lib/browserSettings";
import type { ColumnTypes } from "@/react/colorFields";
import { renderStackAncestors } from "@/react/spatialdata/blend_modes";
import { DEFAULT_COMPUTED_OPACITY } from "@/react/spatialdata/computed_element_layers";
import {
    DECK_OVERLAY_VISIBILITY_FOLLOWERS,
    type DeckOverlayId,
    deckHostLayerId,
    deckIdFromHostLayerId,
    isDeckHostLayerId,
    LISTED_DECK_OVERLAYS,
    nodeIdFromComputedHostLayerId,
} from "@/react/spatialdata/host_overlay_ids";
import { flattenLayerTree, projectLayerTreeDrop } from "@/react/spatialdata/layer_tree";
import {
    findRenderStackSiblings,
    insertComputedRenderStackEntry,
    insertRenderStackGroup,
    insertSpatialRenderStackEntry,
    isRemovableRenderStackEntry,
    moveRenderStackEntry,
    patchRenderStackEntry,
    removeRenderStackEntry,
    seedRenderStackFromSpatialData,
    ungroupRenderStackEntry,
    useRenderStackEntry,
    useRenderStackMutation,
} from "@/react/spatialdata/render_stack_control";
import {
    defaultPropsForSpatialElement,
    listAvailableSpatialEntries,
    listSpatialElementsMissingFromStack,
} from "@/react/spatialdata/render_stack_defaults";
import {
    customDisplayName,
    DISPLAY_NAME_PROP,
    numberedDefaultName,
    renderStackEntryDisplayName,
} from "@/react/spatialdata/render_stack_display";
import { useChartSpatialData, useChartSpatialDataName } from "@/react/spatialdata/shared_spatial_data";
import { useElementTableAssociation } from "@/react/spatialdata/table_association";
import { useChart, useDataStore } from "../context";
import { useChartManager, useConfig, useDataSources } from "../hooks";
import { PreviewChip } from "./BrowserSettingsSection";
import { colorGridSplitFor } from "./colorGridUtils";
import EntryStatusDetails from "./EntryStatusDetails";
import ErrorComponentReactWrapper from "./ErrorComponentReactWrapper";
import { GridByIcon } from "./GridByControl";
import { fillColumnName, griddedEntry, layerFillGrid, layerFillGridConfig } from "./layerFillGridUtils";
import type { SpatialDataMdvReact, SpatialDataMdvReactConfig } from "./SpatialDataMDVReact";
import { CompositingButton, hasCompositing } from "./spatialLayers/CompositingButton";
import ComputedLayerPanel from "./spatialLayers/ComputedLayerPanel";
import DeckOverlayLayerPanel from "./spatialLayers/DeckOverlayLayerPanel";
import {
    computedTableSummary,
    ElementTableIcon,
    ElementTableMenuHint,
    useElementTableSummary,
} from "./spatialLayers/ElementTableBadge";
import GroupLayerPanel from "./spatialLayers/GroupLayerPanel";
import ImageLayerPanel from "./spatialLayers/ImageLayerPanel";
import LabelsLayerPanel from "./spatialLayers/LabelsLayerPanel";
import PointsLayerPanel from "./spatialLayers/PointsLayerPanel";
import ShapesLayerPanel from "./spatialLayers/ShapesLayerPanel";

/**
 * SpatialData elements, an element computed from the chart's data (a new node in the project's
 * computed graph), or an empty group: MDV overlays are always in the stack, shown or hidden.
 */
type InsertOption =
    | { kind: "spatial"; type: RenderStackSpatialElementType; elementKey: string; label: string }
    | { kind: "computed"; op: "patchGrid"; label: string }
    | { kind: "group"; label: string };

/** The add menu's headings, before the first option of each kind. */
const INSERT_SECTION: Record<InsertOption["kind"], string | null> = {
    group: null,
    spatial: "SpatialData elements",
    computed: "Computed from the project's data",
};

const GROUP_INSERT_OPTION: InsertOption = { kind: "group", label: "Group" };

/** How far each level of the layer tree is indented, and how far a drag must go sideways to change level. */
const TREE_INDENT_PX = 20;

/**
 * Shared row columns for stack + available catalog rows:
 * [drag][expand] name | type | blend | Solo | slider | remove | on/off
 */
const ROW_PAD_LEFT_PX = 8;
const ROW_DRAG_SLOT_CLASS = "box-border flex h-[30px] w-[30px] shrink-0 items-center justify-center";
const ROW_EXPAND_SLOT_CLASS = "box-border flex h-[24px] w-[24px] shrink-0 items-center justify-center";
const ROW_TYPE_SLOT_CLASS =
    "box-border w-16 shrink-0 truncate text-right font-mono text-[11px] leading-none text-gray-500 dark:text-gray-400";
const ROW_BLEND_SLOT_CLASS = "box-border flex h-[30px] w-[30px] shrink-0 items-center justify-center";
const ROW_SLIDER_SLOT_CLASS = "box-border w-20 shrink-0 px-1";
const ROW_REMOVE_SLOT_CLASS = "box-border flex h-[30px] w-[30px] shrink-0 items-center justify-center";
const ROW_CHECK_SLOT_CLASS = "box-border flex h-[30px] w-[30px] shrink-0 items-center justify-center";
const rowLeadingPad = (nested: boolean, depth: number) => ROW_PAD_LEFT_PX + (nested ? 20 : 0) + depth * TREE_INDENT_PX;

/** Dialog-only solo: hide every other stack entry, then restore on exit. */
type SoloState = { focusId: string; snapshot: Record<string, boolean> };

/**
 * Apply a solo visibility snapshot. Layers with a recorded draw failure stay hidden —
 * turning them on is a retry (checkbox / Solo / setEntriesVisible), not an automatic restore.
 */
function restoreSoloVisibilitySnapshot(
    stack: Parameters<typeof patchRenderStackEntry>[0],
    snapshot: Record<string, boolean>,
    failedEntryIds: { has(id: string): boolean },
) {
    for (const [id, visible] of Object.entries(snapshot)) {
        patchRenderStackEntry(stack, id, {
            visible: Boolean(visible) && !failedEntryIds.has(id),
        });
    }
}

/**
 * Ids that stay in the Solo keep-set: the focus, its ancestor groups (so nested
 * focus can draw), and when the focus is a group, every entry in its subtree.
 */
function soloKeepVisibleIds(stack: RenderStack, focusId: string): Set<string> {
    const keep = new Set<string>([focusId]);
    for (const ancestor of renderStackAncestors(stack, focusId) ?? []) {
        keep.add(ancestor.id);
    }
    const focus = findRenderStackEntry(stack, focusId);
    if (focus?.kind === "group") {
        for (const entry of walkRenderStackEntries(focus.children)) {
            keep.add(entry.id);
        }
    }
    return keep;
}

/** Hide everything outside the Solo keep-set; force focus + ancestors on; restore subtree from snapshot. */
function applySoloVisibility(
    stack: RenderStack,
    focusId: string,
    snapshot: Record<string, boolean>,
    setEntriesVisible: (entryIds: string[], visible: boolean) => void,
) {
    const keep = soloKeepVisibleIds(stack, focusId);
    const ancestors = new Set((renderStackAncestors(stack, focusId) ?? []).map((entry) => entry.id));
    const hideIds: string[] = [];
    const showForced: string[] = [];
    const showPreserved: string[] = [];
    const hidePreserved: string[] = [];

    for (const entry of walkRenderStackEntries(stack.entries)) {
        if (!keep.has(entry.id)) {
            hideIds.push(entry.id);
            continue;
        }
        if (entry.id === focusId || ancestors.has(entry.id)) {
            showForced.push(entry.id);
            continue;
        }
        if (snapshot[entry.id]) showPreserved.push(entry.id);
        else hidePreserved.push(entry.id);
    }

    if (hideIds.length) setEntriesVisible(hideIds, false);
    if (showForced.length) setEntriesVisible(showForced, true);
    if (showPreserved.length) setEntriesVisible(showPreserved, true);
    if (hidePreserved.length) setEntriesVisible(hidePreserved, false);
}

function isLayerConfigOfType<TType extends LayerConfig["type"]>(
    layer: LayerConfig | undefined,
    type: TType,
): layer is Extract<LayerConfig, { type: TType }> {
    return layer?.type === type;
}

/**
 * Status chip only for states the checkbox cannot show (solo / error).
 * Visibility is the checkbox; on / hidden / available chips are redundant.
 */
function LayerStatusChip({ label, tone }: { label: string; tone: "error" | "solo" }) {
    const toneClass =
        tone === "error"
            ? "text-red-700 border-red-600/40 dark:text-red-400"
            : "text-blue-700 border-blue-600/45 dark:text-blue-300";
    return (
        <span className={`shrink-0 rounded border px-1 py-px font-mono text-[10px] leading-none ${toneClass}`}>
            {label}
        </span>
    );
}

function statusChipForEntry(args: {
    failure: boolean;
    loadError: boolean;
    soloFocus: boolean;
}): { label: string; tone: "error" | "solo" } | null {
    if (args.soloFocus) return { label: "solo", tone: "solo" };
    if (args.failure || args.loadError) return { label: "error", tone: "error" };
    return null;
}

/**
 * What sd.js reports about the layer: why it could not load (with a retry where that could
 * help), and what is degraded but still drawing.
 */
const LayerStatusDetails = observer(function LayerStatusDetails({ entryId }: { entryId: string }) {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const { status, storageIssues } = chart.visibleEntryStatus(entryId);
    const { retryEntry } = chart;
    return (
        <>
            {status && (
                <Alert
                    severity={status.errors.length > 0 ? "error" : "info"}
                    sx={{ mb: 1, "& .MuiAlert-message": { minWidth: 0, width: "100%" } }}
                >
                    <AlertTitle>
                        {status.errors.length > 0 ? "This layer could not load" : "Notes on this layer"}
                    </AlertTitle>
                    <Typography variant="body2" component="div">
                        <EntryStatusDetails status={status} onRetry={retryEntry && (() => void retryEntry(entryId))} />
                    </Typography>
                </Alert>
            )}
            <StorageIssuesNote issues={storageIssues} />
        </>
    );
});

/**
 * How the layer's element is stored, when that makes it slow or leaves its scale unknown: one
 * muted, collapsed line, as it is about the data rather than the layer, and Settings › Data
 * quality lists it for every store. Not shown at all with `dataQualityNotesSetting` hidden.
 */
const StorageIssuesNote = observer(function StorageIssuesNote({ issues }: { issues: readonly ElementIssue[] }) {
    if (issues.length === 0 || dataQualityNotesSetting.get() === "hidden") return null;
    return (
        <Typography variant="caption" color="text.secondary" component="details" sx={{ display: "block", mb: 1 }}>
            <summary className="cursor-pointer select-none">
                Data quality: {issues.length} {issues.length === 1 ? "note" : "notes"} on how this element is stored
            </summary>
            <EntryStatusDetails
                status={{ errors: [], notices: [{ kind: "element-issues", message: "", issues: [...issues] }] }}
            />
            <span className="block mt-1">
                Listed for every store in Settings › Data › Data quality. Hide these notes there too.
            </span>
        </Typography>
    );
});

/** Why a layer was turned off; shown above its properties until it is turned back on. */
const LayerFailureDetails = observer(function LayerFailureDetails({ entryId }: { entryId: string }) {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const failure = chart.layerFailures.get(entryId);
    if (!failure) return null;
    return (
        <Alert severity="warning" sx={{ mb: 1, "& .MuiAlert-message": { minWidth: 0 } }}>
            <AlertTitle>This layer failed to draw and was turned off</AlertTitle>
            <Typography variant="body2" sx={{ wordBreak: "break-word" }}>
                {failure.reason}
            </Typography>
            {failure.detail && (
                <Typography
                    variant="caption"
                    component="pre"
                    sx={{ mt: 1, whiteSpace: "pre-wrap", wordBreak: "break-word", opacity: 0.8 }}
                >
                    {failure.detail}
                </Typography>
            )}
            <Typography variant="caption" component="p" sx={{ mt: 1 }}>
                {failure.source === "webgpu" ? "WebGPU" : "deck.gl"} error
                {failure.count > 1 ? `, reported ${failure.count} times` : ""}. Turn the layer back on to try again.
            </Typography>
        </Alert>
    );
});

/**
 * Turns the chart's grid by this layer's fill colour on and off, split by the type of its colour
 * column in the table annotating it (`columns`, undefined without one). Turning it on with no
 * column yet (an active link that has not resolved) leaves the grid as it is, for the column to
 * come; with a column that cannot be split, it turns it off.
 */
function useLayerFillGridBy(entryId: string, columns: ColumnTypes | undefined): GridBySpec {
    const config = useConfig<SpatialDataMdvReactConfig>();
    return useMemo(() => {
        const fillColumn = () => {
            const entry = config.renderStack ? findRenderStackEntry(config.renderStack, entryId) : undefined;
            return entry ? fillColumnName(entry.props) : undefined;
        };
        const available = () => {
            const column = fillColumn();
            return colorGridSplitFor(column ? columns?.columnIndex[column] : undefined);
        };
        return {
            get: () => {
                const grid = layerFillGrid(config);
                return grid?.layer === entryId ? grid.split : null;
            },
            available,
            set: action((on: boolean) => {
                if (on && !fillColumn()) return;
                const split = on ? available() : null;
                if (split) config.grid = layerFillGridConfig(entryId, split, config.grid);
                else if (layerFillGrid(config)?.layer === entryId) config.grid = null;
            }),
        };
    }, [config, entryId, columns]);
}

const LayerDetails = observer(function LayerDetails({ entryId }: { entryId: string }) {
    const dataStore = useDataStore();
    const dataSources = useDataSources();
    const { spatialData } = useChartSpatialData();
    const { entry, layer, patchLayer } = useRenderStackEntry(entryId);
    const spatialElementType = entry?.kind === "spatial" ? entry.source.elementType : undefined;
    const spatialElementKey = entry?.kind === "spatial" ? entry.source.elementKey : undefined;
    const spatialDataName = useChartSpatialDataName();
    const tableAssociation = useElementTableAssociation(
        spatialData ?? undefined,
        spatialElementType,
        spatialElementKey,
        dataSources,
        spatialDataName,
    );
    const tableDataStore =
        tableAssociation.status === "resolved"
            ? dataSources.find((dataSource) => dataSource.name === tableAssociation.dataSourceName)?.dataStore
            : undefined;
    const layerDataStore = tableDataStore ?? dataStore;
    const gridBy = useLayerFillGridBy(entryId, tableDataStore);

    if (!entry) return null;

    if (entry.kind === "host") {
        const nodeId = nodeIdFromComputedHostLayerId(entry.source.hostLayerId);
        if (nodeId) return <ComputedLayerPanel entryId={entryId} nodeId={nodeId} />;
        const deckId = deckIdFromHostLayerId(entry.source.hostLayerId);
        if (!deckId) return null;
        return <DeckOverlayLayerPanel deckId={deckId} />;
    }

    if (entry.kind !== "spatial" || !layer) return null;

    switch (entry.source.elementType) {
        case "image":
            return <ImageLayerPanel entryId={entryId} />;
        case "shapes":
            if (!isLayerConfigOfType(layer, "shapes")) return null;
            return (
                <ShapesLayerPanel
                    config={layer}
                    association={tableAssociation}
                    dataStore={layerDataStore}
                    updateLayer={patchLayer}
                    gridBy={gridBy}
                />
            );
        case "points":
            if (!isLayerConfigOfType(layer, "points")) return null;
            return <PointsLayerPanel config={layer} updateLayer={patchLayer} />;
        case "labels":
            if (!isLayerConfigOfType(layer, "labels")) return null;
            return (
                <LabelsLayerPanel
                    config={layer}
                    association={tableAssociation}
                    dataStore={layerDataStore}
                    updateLayer={patchLayer}
                    gridBy={gridBy}
                />
            );
        default:
            return null;
    }
});

/** Properties nested under an expanded layer row (replaces the old bottom select-to-view pane). */
const InlineLayerProperties = observer(function InlineLayerProperties({
    entryId,
    onUngroup,
}: {
    entryId: string;
    onUngroup: (entryId: string) => void;
}) {
    return (
        <ErrorBoundary
            FallbackComponent={({ error }) => (
                <ErrorComponentReactWrapper
                    error={{ message: error.message, stack: error.stack }}
                    title={`Error in ${entryId}`}
                    extraMetaData={{}}
                />
            )}
        >
            <div className="border-t border-dashed border-gray-200 bg-gray-50 px-2 py-2 dark:border-gray-700 dark:bg-gray-900/40">
                <LayerHeader entryId={entryId} />
                <LayerFailureDetails entryId={entryId} />
                <LayerStatusDetails entryId={entryId} />
                <LayerDetails entryId={entryId} />
                <GroupLayerPanel entryId={entryId} onUngroup={onUngroup} />
            </div>
        </ErrorBoundary>
    );
});

/**
 * Edits an entry's name. The draft is local and committed on Enter or blur, so typing
 * does not patch the stack once per keystroke; an empty name goes back to the default.
 */
const LayerNameField = observer(function LayerNameField({
    entryId,
    autoFocus,
    onDone,
    variant = "outlined",
}: {
    entryId: string;
    autoFocus?: boolean;
    onDone?: () => void;
    variant?: "outlined" | "standard";
}) {
    const config = useConfig<SpatialDataMdvReactConfig>();
    const { entry, patchProps } = useRenderStackEntry(entryId);
    const saved = entry ? (customDisplayName(entry) ?? "") : "";
    const [draft, setDraft] = useState(saved);
    // follow renames made elsewhere (the other name field) while this one is not being edited
    const [editing, setEditing] = useState(false);
    useEffect(() => {
        if (!editing) setDraft(saved);
    }, [saved, editing]);
    if (!entry) return null;
    const placeholder = numberedDefaultName(entry, config.renderStack);
    const commit = () => {
        setEditing(false);
        const next = draft.trim();
        if (next !== saved) patchProps({ [DISPLAY_NAME_PROP]: next === "" ? undefined : next });
        onDone?.();
    };
    const onKeyDown = (e: KeyboardEvent) => {
        e.stopPropagation();
        // Enter that confirms an IME composition (e.g. Japanese input) is not the end of the name
        if (e.key === "Enter" && !e.nativeEvent.isComposing) commit();
        if (e.key === "Escape") {
            setEditing(false);
            setDraft(saved);
            onDone?.();
        }
    };
    return (
        <TextField
            size="small"
            fullWidth
            variant={variant}
            label={variant === "outlined" ? "Name" : undefined}
            autoFocus={autoFocus}
            value={draft}
            placeholder={placeholder}
            onFocus={() => setEditing(true)}
            onChange={(e) => {
                setEditing(true);
                setDraft(e.target.value);
            }}
            onBlur={commit}
            onKeyDown={onKeyDown}
            onClick={(e) => e.stopPropagation()}
            slotProps={{ htmlInput: { "aria-label": "layer name" } }}
        />
    );
});

/** What the selected layer is, above its properties: its name, and what it draws. */
const LayerHeader = observer(function LayerHeader({ entryId }: { entryId: string }) {
    const { entry } = useRenderStackEntry(entryId);
    if (!entry) return null;
    const source =
        entry.kind === "spatial"
            ? `SpatialData ${entry.source.elementType} element '${entry.source.elementKey}'`
            : entry.kind === "host"
              ? nodeIdFromComputedHostLayerId(entry.source.hostLayerId)
                  ? "Shapes computed from the project's data"
                  : "MDV overlay"
              : "Layer group";
    return (
        <div className="grid gap-1 mb-3">
            <LayerNameField entryId={entryId} />
            {source && (
                <Typography variant="caption" color="text.secondary">
                    {source}
                </Typography>
            )}
        </div>
    );
});

/** Ids whose visibility a row's checkbox sets: its own, plus any overlay that follows it. */
function visibilityTargets(entryId: string): string[] {
    const deckId = deckIdFromHostLayerId(entryId);
    const followers = deckId ? (DECK_OVERLAY_VISIBILITY_FOLLOWERS[deckId] ?? []) : [];
    return [entryId, ...followers.map(deckHostLayerId)];
}

/** A visibility checkbox's change: the entries (and their followers) shown or hidden together. */
function useSetEntriesVisible() {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const mutateStack = useRenderStackMutation();
    return useCallback(
        (entryIds: string[], visible: boolean) => {
            const targets = entryIds.flatMap(visibilityTargets);
            // turning a failed layer back on is a retry: forget the failure so it can be reported again
            if (visible) for (const id of targets) chart.clearLayerFailure(id);
            mutateStack((stack) => {
                for (const id of targets) patchRenderStackEntry(stack, id, { visible });
            });
        },
        [chart, mutateStack],
    );
}

type DragHandleProps = Pick<ReturnType<typeof useSortable>, "attributes" | "listeners">;

/**
 * Whether "Show in graph" has something to show for a layer's node: the node is in the graph (a
 * saved layer can outlive its node), or the graph couldn't be loaded, which the view explains.
 */
function inGraph(computed: ProjectComputed, nodeId: string): boolean {
    const { runtime } = computed;
    return runtime.loadError !== undefined || runtime.graph.nodes.some((n) => n.id === nodeId);
}

const LayerTreeRow = observer(function LayerTreeRow({
    entryId,
    selected,
    onSelect,
    onRemove,
    dragHandle,
    setNodeRef,
    style,
    nested = false,
    depth = 0,
    expander,
    onUngroup,
    onAddInto,
    propsExpanded = false,
    onToggleProps,
    onSolo,
    soloFocus = false,
    soloDimmed = false,
    onUserToggleVisible,
}: {
    entryId: string;
    selected: boolean;
    onSelect: (entryId: string) => void;
    onRemove: (entryId: string) => void;
    /** Absent for rows that cannot be reordered. */
    dragHandle?: DragHandleProps;
    setNodeRef?: (node: HTMLElement | null) => void;
    style?: React.CSSProperties;
    /** Inside a dialog-only overlay group row. */
    nested?: boolean;
    /** How deep in the stack's groups the row sits. */
    depth?: number;
    /** For a layer group's row: whether its children are shown. */
    expander?: { expanded: boolean; onToggle: () => void };
    onUngroup?: (entryId: string) => void;
    /** For a layer group's row: open the add-layer menu, adding into this group. */
    onAddInto?: (groupId: string, anchor: HTMLElement) => void;
    /** Whether this row's property panel is open under the row. */
    propsExpanded?: boolean;
    onToggleProps?: (entryId: string) => void;
    onSolo?: (entryId: string) => void;
    soloFocus?: boolean;
    soloDimmed?: boolean;
    /** Checkbox visibility change from the user (may clear Solo highlight). */
    onUserToggleVisible?: (entryId: string, visible: boolean) => void;
}) {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const config = useConfig<SpatialDataMdvReactConfig>();
    const setEntriesVisible = useSetEntriesVisible();
    const { entry, patchProps } = useRenderStackEntry(entryId);
    const [renaming, setRenaming] = useState(false);
    const failure = chart.layerFailures.get(entryId);
    const { status } = chart.visibleEntryStatus(entryId);
    const tableSummary = useElementTableSummary();
    const chartManager = useChartManager();

    if (!entry) return null;

    const layerOpacity = typeof entry.props.opacity === "number" ? entry.props.opacity : 1;
    // a computed element's layer is the user's, like a SpatialData one: faded and removed alike
    const computed = entry.kind === "host" && nodeIdFromComputedHostLayerId(entry.source.hostLayerId) !== null;
    const supportsOpacity = entry.kind === "spatial" || entry.kind === "group" || computed;
    const name = renderStackEntryDisplayName(entry, config.renderStack);
    // Element column prefers the store key (or rename); type sits in its own column.
    const elementLabel =
        entry.kind === "spatial"
            ? (customDisplayName(entry) ??
              (() => {
                  const key = entry.source.elementKey;
                  const stack = config.renderStack;
                  if (!stack) return key;
                  const siblings = Array.from(walkRenderStackEntries(stack.entries)).filter(
                      (item) =>
                          item.kind === "spatial" &&
                          item.source.elementType === entry.source.elementType &&
                          item.source.elementKey === entry.source.elementKey,
                  );
                  return siblings.length < 2 ? key : `${key} (${siblings.indexOf(entry) + 1})`;
              })())
            : name;
    const typeClass = entry.kind === "spatial" ? entry.source.elementType : entry.kind === "group" ? "group" : "";
    const computedNodeId = entry.kind === "host" ? nodeIdFromComputedHostLayerId(entry.source.hostLayerId) : null;
    const table =
        entry.kind === "spatial"
            ? tableSummary(entry.source.elementType, entry.source.elementKey)
            : computedNodeId
              ? computedTableSummary(chartManager.computed, chartManager.dsIndex, computedNodeId)
              : null;
    const gridded = griddedEntry(config);
    // a collapsed group stands in for the gridded layer it hides
    const hiddenGridLayer =
        gridded && entry.kind === "group" && expander && !expander.expanded
            ? Array.from(walkRenderStackEntries(entry.children)).find((child) => child.id === gridded.entryId)
            : undefined;
    const chip = statusChipForEntry({
        failure: Boolean(failure),
        loadError: Boolean(status && status.errors.length > 0),
        soloFocus,
    });
    const padLeft = rowLeadingPad(nested, depth);
    const toggleProps = () => {
        onSelect(entryId);
        onToggleProps?.(entryId);
    };

    const rowInactive = !entry.visible;
    return (
        <div
            ref={setNodeRef}
            style={style}
            className={soloDimmed && !soloFocus ? "opacity-80" : rowInactive ? "opacity-60" : undefined}
        >
            <div
                style={{ paddingLeft: padLeft }}
                className={`flex items-center gap-1 py-0.5 rounded pr-1 ${propsExpanded || selected ? "bg-blue-100 dark:bg-blue-900/30" : failure ? "bg-amber-100 hover:bg-amber-200 dark:bg-amber-900/30 dark:hover:bg-amber-900/50" : "hover:bg-gray-100 dark:hover:bg-gray-800"}`}
                title={failure ? `Failed and turned off: ${failure.reason}` : undefined}
            >
                <span className={ROW_DRAG_SLOT_CLASS}>
                    {dragHandle ? (
                        <IconButton
                            {...dragHandle.attributes}
                            {...dragHandle.listeners}
                            size="small"
                            sx={{ cursor: "grab", width: 30, height: 30, p: 0 }}
                            onClick={(e) => e.stopPropagation()}
                        >
                            <DragIndicatorIcon fontSize="small" />
                        </IconButton>
                    ) : null}
                </span>
                <span className={ROW_EXPAND_SLOT_CLASS}>
                    <IconButton
                        size="small"
                        sx={{ width: 24, height: 24, p: 0 }}
                        onClick={(e) => {
                            e.stopPropagation();
                            toggleProps();
                        }}
                        aria-label={propsExpanded ? `collapse properties for ${name}` : `expand properties for ${name}`}
                        aria-expanded={propsExpanded}
                    >
                        {propsExpanded ? <ExpandMoreIcon fontSize="small" /> : <ChevronRightIcon fontSize="small" />}
                    </IconButton>
                </span>
                {expander && (
                    <span className={ROW_EXPAND_SLOT_CLASS}>
                        <IconButton
                            size="small"
                            sx={{ width: 24, height: 24, p: 0 }}
                            onClick={(e) => {
                                e.stopPropagation();
                                expander.onToggle();
                            }}
                            aria-label={expander.expanded ? `collapse ${name}` : `expand ${name}`}
                            aria-expanded={expander.expanded}
                            title="Show or hide layers in this group"
                        >
                            {expander.expanded ? (
                                <ExpandMoreIcon fontSize="small" color="action" />
                            ) : (
                                <ChevronRightIcon fontSize="small" color="action" />
                            )}
                        </IconButton>
                    </span>
                )}
                {failure && <WarningAmberIcon fontSize="small" color="warning" sx={{ flexShrink: 0 }} />}
                {!failure && status && (
                    <span
                        className="flex shrink-0"
                        title={
                            status.errors.length > 0
                                ? `Could not load: ${status.errors.map(({ error }) => error.message).join(" ")}`
                                : status.notices.map((notice) => notice.message).join(" ")
                        }
                    >
                        {status.errors.length > 0 ? (
                            <ErrorOutlineIcon fontSize="small" color="error" />
                        ) : (
                            <InfoOutlinedIcon fontSize="small" color="info" />
                        )}
                    </span>
                )}
                {renaming ? (
                    <div className="grow min-w-0">
                        <LayerNameField
                            entryId={entryId}
                            autoFocus
                            variant="standard"
                            onDone={() => setRenaming(false)}
                        />
                    </div>
                ) : (
                    <Typography
                        variant="body2"
                        className={`grow truncate select-none cursor-pointer rounded focus-visible:outline-solid focus-visible:outline-2 ${entry.visible ? "font-medium text-inherit" : "italic text-gray-600 dark:text-gray-300"}`}
                        title="Click to edit properties · double-click (or F2) to rename"
                        role="button"
                        tabIndex={0}
                        aria-pressed={propsExpanded}
                        onClick={() => toggleProps()}
                        onKeyDown={(e) => {
                            if (e.key === "Enter" || e.key === " ") {
                                e.preventDefault();
                                toggleProps();
                            } else if (e.key === "F2") {
                                e.preventDefault();
                                onSelect(entryId);
                                setRenaming(true);
                            }
                        }}
                        onDoubleClick={(e) => {
                            e.stopPropagation();
                            onSelect(entryId);
                            setRenaming(true);
                        }}
                    >
                        {elementLabel}
                    </Typography>
                )}
                {chip && <LayerStatusChip label={chip.label} tone={chip.tone} />}
                {table && <ElementTableIcon summary={table} />}
                {gridded?.entryId === entryId && <GridByIcon gridded={gridded} />}
                {gridded && hiddenGridLayer && (
                    <GridByIcon
                        gridded={gridded}
                        layerName={renderStackEntryDisplayName(hiddenGridLayer, config.renderStack)}
                    />
                )}
                <span className={ROW_TYPE_SLOT_CLASS} title={typeClass || undefined}>
                    {typeClass}
                </span>
                <span className={ROW_BLEND_SLOT_CLASS}>
                    {hasCompositing(entry.kind, entryId) ? <CompositingButton entryId={entryId} name={name} /> : null}
                </span>
                {onSolo ? (
                    <Button
                        size="small"
                        variant={soloFocus ? "contained" : "text"}
                        onClick={(e) => {
                            e.stopPropagation();
                            onSolo(entryId);
                        }}
                        sx={{ minWidth: 40, px: 0.75, py: 0, fontSize: 11, flexShrink: 0 }}
                        aria-pressed={soloFocus}
                        title={soloFocus ? "Exit solo" : "Show only this layer"}
                    >
                        Solo
                    </Button>
                ) : (
                    <span className="inline-block w-10 shrink-0" aria-hidden />
                )}
                {entry.kind === "group" && onAddInto && (
                    <IconButton
                        size="small"
                        sx={{ flexShrink: 0 }}
                        onClick={(e) => {
                            e.stopPropagation();
                            onAddInto(entryId, e.currentTarget);
                        }}
                        aria-label={`add a layer to ${name}`}
                        title="Add a layer to this group"
                    >
                        <AddIcon fontSize="small" />
                    </IconButton>
                )}
                <div className={`${ROW_SLIDER_SLOT_CLASS}${rowInactive ? " opacity-40" : ""}`}>
                    {supportsOpacity ? (
                        <Slider
                            size="small"
                            min={0}
                            max={1}
                            step={0.01}
                            value={layerOpacity}
                            disabled={rowInactive}
                            aria-label={`${name} opacity`}
                            onChange={(_, value) => {
                                if (typeof value === "number") patchProps({ opacity: value });
                            }}
                        />
                    ) : null}
                </div>
                {entry.kind === "group" && onUngroup && (
                    <IconButton
                        size="small"
                        sx={{ flexShrink: 0 }}
                        onClick={(e) => {
                            e.stopPropagation();
                            onUngroup(entryId);
                        }}
                        aria-label="ungroup"
                        title="Ungroup: keep the layers, remove the group"
                    >
                        <LayersClearIcon fontSize="small" />
                    </IconButton>
                )}
                {computedNodeId && chartManager.computed && inGraph(chartManager.computed, computedNodeId) && (
                    <IconButton
                        size="small"
                        sx={{ flexShrink: 0 }}
                        onClick={(e) => {
                            e.stopPropagation();
                            chartManager.computed?.graphView.show({ node: computedNodeId });
                        }}
                        aria-label="show in graph"
                        title="Show in computed graph"
                    >
                        <AccountTreeOutlinedIcon fontSize="small" />
                    </IconButton>
                )}
                <span className={ROW_REMOVE_SLOT_CLASS}>
                    {(entry.kind === "spatial" || computed) && isRemovableRenderStackEntry(entry) ? (
                        <IconButton
                            size="small"
                            sx={{ width: 30, height: 30, p: 0 }}
                            onClick={(e) => {
                                e.stopPropagation();
                                onRemove(entryId);
                            }}
                            aria-label="remove layer"
                        >
                            <HighlightOffIcon fontSize="small" />
                        </IconButton>
                    ) : null}
                </span>
                <span className={ROW_CHECK_SLOT_CLASS}>
                    <Checkbox
                        size="small"
                        checked={entry.visible}
                        onClick={(e) => e.stopPropagation()}
                        onChange={(e) => {
                            const visible = e.target.checked;
                            if (onUserToggleVisible) onUserToggleVisible(entryId, visible);
                            else setEntriesVisible([entryId], visible);
                        }}
                        sx={{ p: 0.25 }}
                        inputProps={{ "aria-label": `show ${name}` }}
                    />
                </span>
            </div>
            {propsExpanded && (
                <div style={{ paddingLeft: padLeft + 8 }}>
                    <InlineLayerProperties entryId={entryId} onUngroup={onUngroup ?? (() => undefined)} />
                </div>
            )}
        </div>
    );
});

/** Greyed catalog row for a store element not yet in the render stack. */
const AvailableSpatialRow = observer(function AvailableSpatialRow({
    elementType,
    elementKey,
    onEnable,
    onSolo,
}: {
    elementType: RenderStackSpatialElementType;
    elementKey: string;
    onEnable: () => void;
    onSolo: () => void;
}) {
    const label = `${elementType}: ${elementKey}`;
    return (
        <div
            className="flex items-center gap-1 py-0.5 pr-1 hover:bg-gray-100 dark:hover:bg-gray-800"
            style={{ paddingLeft: rowLeadingPad(false, 0) }}
        >
            <span className={ROW_DRAG_SLOT_CLASS} aria-hidden />
            <span className={ROW_EXPAND_SLOT_CLASS} aria-hidden />
            <Typography
                variant="body2"
                className="grow truncate italic text-gray-600 dark:text-gray-300 select-none"
                title={label}
            >
                {elementKey}
            </Typography>
            <span className={ROW_TYPE_SLOT_CLASS} title={elementType}>
                {elementType}
            </span>
            <span className={ROW_BLEND_SLOT_CLASS} aria-hidden />
            <Button
                size="small"
                variant="text"
                onClick={(e) => {
                    e.stopPropagation();
                    onSolo();
                }}
                sx={{ minWidth: 40, px: 0.75, py: 0, fontSize: 11, flexShrink: 0 }}
                title="Add and show only this layer"
            >
                Solo
            </Button>
            <div className={ROW_SLIDER_SLOT_CLASS}>
                <Slider size="small" min={0} max={1} step={0.01} value={1} disabled aria-label={`${label} opacity`} />
            </div>
            <span className={ROW_REMOVE_SLOT_CLASS} aria-hidden />
            <span className={ROW_CHECK_SLOT_CLASS}>
                <Checkbox
                    size="small"
                    checked={false}
                    onChange={() => onEnable()}
                    sx={{ p: 0.25 }}
                    inputProps={{ "aria-label": `add and show ${label}` }}
                />
            </span>
        </div>
    );
});

/**
 * A dialog-only group of MDV overlays (the stack keeps them flat): one checkbox for all
 * of them, and the overlays themselves beneath it.
 */
const OverlayGroupRow = observer(function OverlayGroupRow({
    label,
    deckIds,
    selectedEntryId,
    onSelect,
    onRemove,
    expandedEntryId,
    onToggleProps,
    onSolo,
    solo,
    onUserToggleVisible,
    onDismissSolo,
}: {
    label: string;
    deckIds: DeckOverlayId[];
    selectedEntryId: string | null;
    onSelect: (entryId: string) => void;
    onRemove: (entryId: string) => void;
    expandedEntryId: string | null;
    onToggleProps: (entryId: string) => void;
    onSolo: (entryId: string) => void;
    solo: SoloState | null;
    onUserToggleVisible?: (entryId: string, visible: boolean) => void;
    onDismissSolo?: () => void;
}) {
    const config = useConfig<SpatialDataMdvReactConfig>();
    const setEntriesVisible = useSetEntriesVisible();
    const [collapsed, setCollapsed] = useState(true);
    const stack = config.renderStack;
    const entryIds = deckIds.map(deckHostLayerId).filter((id) => stack && findRenderStackEntry(stack, id));
    if (entryIds.length === 0) return null;
    const shown = entryIds.filter((id) => stack && findRenderStackEntry(stack, id)?.visible);

    return (
        <>
            <div className="flex items-center gap-1 py-0.5 rounded pl-5 pr-1">
                <IconButton
                    size="small"
                    sx={{ flexShrink: 0 }}
                    onClick={() => setCollapsed((c) => !c)}
                    aria-label={collapsed ? `expand ${label}` : `collapse ${label}`}
                    aria-expanded={!collapsed}
                >
                    {collapsed ? <ChevronRightIcon fontSize="small" /> : <ExpandMoreIcon fontSize="small" />}
                </IconButton>
                <Checkbox
                    size="small"
                    checked={shown.length === entryIds.length}
                    indeterminate={shown.length > 0 && shown.length < entryIds.length}
                    onChange={(e) => {
                        onDismissSolo?.();
                        setEntriesVisible(entryIds, e.target.checked);
                    }}
                    sx={{ p: 0.25, flexShrink: 0 }}
                    inputProps={{ "aria-label": `show ${label}` }}
                />
                <Typography variant="body2" className="grow truncate select-none">
                    {label}
                </Typography>
            </div>
            <Collapse in={!collapsed}>
                {entryIds.map((id) => (
                    <LayerTreeRow
                        key={id}
                        entryId={id}
                        selected={selectedEntryId === id}
                        onSelect={onSelect}
                        onRemove={onRemove}
                        nested
                        propsExpanded={expandedEntryId === id}
                        onToggleProps={onToggleProps}
                        onSolo={onSolo}
                        soloFocus={solo?.focusId === id}
                        soloDimmed={solo !== null}
                        onUserToggleVisible={onUserToggleVisible}
                    />
                ))}
            </Collapse>
        </>
    );
});

function SortableLayerTreeRow({
    dragDisabled = false,
    ...props
}: {
    entryId: string;
    selected: boolean;
    onSelect: (entryId: string) => void;
    onRemove: (entryId: string) => void;
    depth: number;
    expander?: { expanded: boolean; onToggle: () => void };
    onUngroup?: (entryId: string) => void;
    onAddInto?: (groupId: string, anchor: HTMLElement) => void;
    propsExpanded?: boolean;
    onToggleProps?: (entryId: string) => void;
    onSolo?: (entryId: string) => void;
    soloFocus?: boolean;
    soloDimmed?: boolean;
    onUserToggleVisible?: (entryId: string, visible: boolean) => void;
    dragDisabled?: boolean;
}) {
    const { attributes, listeners, setNodeRef, transform, transition, isDragging } = useSortable({
        id: props.entryId,
        disabled: dragDisabled,
    });
    return (
        <LayerTreeRow
            {...props}
            dragHandle={dragDisabled ? undefined : { attributes, listeners }}
            setNodeRef={setNodeRef}
            style={{ transform: CSS.Translate.toString(transform), transition, opacity: isDragging ? 0.5 : 1 }}
        />
    );
}

const SpatialLayerDialogComponent = observer(() => {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const chartManager = useChartManager();
    const config = useConfig<SpatialDataMdvReactConfig>();
    const { spatialData } = useChartSpatialData();
    const stack = config.renderStack;
    const mutateStack = useRenderStackMutation();
    const setEntriesVisible = useSetEntriesVisible();
    const [selectedEntryId, setSelectedEntryId] = useState<string | null>(null);
    /** Which row's properties are expanded under the tree (dialog-only). */
    const [expandedEntryId, setExpandedEntryId] = useState<string | null>(null);
    const [spatialCollapsed, setSpatialCollapsed] = useState(false);
    // Layer groups whose children are hidden in the list. Dialog state only, not saved.
    const [collapsedGroups, setCollapsedGroups] = useState<ReadonlySet<string>>(() => new Set());
    // The row being dragged, the row it is over, and how many levels it has been dragged sideways.
    const [drag, setDrag] = useState<{ activeId: string; overId: string; depthOffset: number } | null>(null);
    // The open add-layer menu: where it hangs, and the group it adds into (null: the top level).
    const [addMenu, setAddMenu] = useState<{ anchor: HTMLElement; parentId: string | null } | null>(null);
    const [deckCollapsed, setDeckCollapsed] = useState(false);
    const [catalogFilter, setCatalogFilter] = useState("");
    const [solo, setSolo] = useState<SoloState | null>(null);
    const soloRef = useRef(solo);
    soloRef.current = solo;
    const mutateStackRef = useRef(mutateStack);
    mutateStackRef.current = mutateStack;
    const layerFailuresRef = useRef(chart.layerFailures);
    layerFailuresRef.current = chart.layerFailures;
    const tableSummary = useElementTableSummary();
    const coordinateSystem = //todo datasources schema including spatial regions when referring to dataStore here.
        (chart.dataStore.regions?.all_regions[config.region] as { spatial?: { coordinate_system?: string } })?.spatial
            ?.coordinate_system ?? null;

    useEffect(() => {
        if (!spatialData || !coordinateSystem) return;
        seedRenderStackFromSpatialData(config, spatialData, coordinateSystem, chart);
    }, [chart, config, coordinateSystem, spatialData]);

    // Solo writes visibility into the chart stack; restore the snapshot if the dialog
    // unmounts while solo is still active (close without Exit solo).
    useEffect(() => {
        return () => {
            const active = soloRef.current;
            if (!active) return;
            mutateStackRef.current((s) => {
                restoreSoloVisibilitySnapshot(s, active.snapshot, layerFailuresRef.current);
            });
            chart.setSoloCommittedVisibility(null);
        };
    }, [chart]);

    const filterQuery = catalogFilter.trim().toLowerCase();
    const matchesFilter = useCallback(
        (label: string) => !filterQuery || label.toLowerCase().includes(filterQuery),
        [filterQuery],
    );

    const exitSolo = useCallback(() => {
        if (!solo) {
            setSolo(null);
            chart.setSoloCommittedVisibility(null);
            return;
        }
        const snapshot = solo.snapshot;
        mutateStack((s) => {
            restoreSoloVisibilitySnapshot(s, snapshot, chart.layerFailures);
        });
        setSolo(null);
        chart.setSoloCommittedVisibility(null);
        // Leave expand/collapse alone — Solo must not change the tree open state.
    }, [chart, mutateStack, solo]);

    /** Drop Solo highlight without restoring the snapshot (user changed visibility themselves). */
    const dismissSoloHighlight = useCallback(() => {
        setSolo(null);
        chart.setSoloCommittedVisibility(null);
    }, [chart]);

    const onUserToggleVisible = useCallback(
        (entryId: string, visible: boolean) => {
            if (solo && (entryId !== solo.focusId || !visible)) {
                setSolo(null);
                chart.setSoloCommittedVisibility(null);
            }
            setEntriesVisible([entryId], visible);
        },
        [chart, setEntriesVisible, solo],
    );

    const onSolo = useCallback(
        (entryId: string) => {
            if (!stack) return;
            if (solo?.focusId === entryId) {
                exitSolo();
                return;
            }
            // Reuse the pre-Solo baseline when switching focus; a fresh capture would
            // only see the current Solo visibility (same idea as onSoloAvailable).
            let snapshot = solo?.snapshot;
            if (!snapshot) {
                snapshot = {};
                for (const entry of walkRenderStackEntries(stack.entries)) {
                    snapshot[entry.id] = entry.visible;
                }
            }
            setSolo({ focusId: entryId, snapshot });
            chart.setSoloCommittedVisibility(snapshot);
            applySoloVisibility(stack, entryId, snapshot, setEntriesVisible);
            setSelectedEntryId(entryId);
        },
        [chart, exitSolo, setEntriesVisible, solo, stack],
    );

    const onToggleProps = useCallback(
        (entryId: string) => {
            const collapsing = expandedEntryId === entryId;
            if (collapsing) {
                setExpandedEntryId(null);
                return;
            }
            // Opening settings: show the layer so histograms / canvas match what the user is editing.
            if (solo && solo.focusId !== entryId) {
                setSolo(null);
                chart.setSoloCommittedVisibility(null);
            }
            setEntriesVisible([entryId], true);
            setExpandedEntryId(entryId);
        },
        [chart, expandedEntryId, setEntriesVisible, solo],
    );

    const sensors = useSensors(
        useSensor(PointerSensor, {
            activationConstraint: { distance: 8 },
        }),
    );

    // read here, not in the memo, so this observer re-renders when "Feature previews" is turned on
    const canPatchGrid = canMakePatchGrid(
        chartManager.computed,
        chartManager.dataSources.map((d) => d.dataStore),
    );
    const insertOptions = useMemo<InsertOption[]>(() => {
        if (!stack || !spatialData) return [];
        const options: InsertOption[] = [GROUP_INSERT_OPTION];
        if (coordinateSystem) {
            const available = listAvailableSpatialEntries(spatialData, coordinateSystem);
            for (const entry of available) {
                if (entry.kind !== "spatial") continue;
                // multiple entries for the same element are explicitly allowed
                // (also, stack is a stable mobx reference and I think removed
                // elements weren't added back to insertOptions before)
                // now that the id is more unique rather than, determined by elementKind&Key
                // this wouldn't prevent multiple instances of the object anyway.
                // if (stack.entries.some((item) => item.id === entry.id)) continue;
                options.push({
                    kind: "spatial",
                    type: entry.source.elementType,
                    elementKey: entry.source.elementKey,
                    label: `${entry.source.elementType}: ${entry.source.elementKey}`,
                });
            }
        }
        const [group, ...elements] = options;
        const computedOptions: InsertOption[] = canPatchGrid
            ? [{ kind: "computed", op: "patchGrid", label: "Patch grid…" }]
            : [];
        return [group, ...elements.sort((a, b) => a.label.localeCompare(b.label)), ...computedOptions];
    }, [chartManager, coordinateSystem, spatialData, stack, canPatchGrid]);

    // Memoized by hand: the React Compiler does not optimize observer()-wrapped
    // components — it doesn't recognize mobx-react-lite's `observer` HOC, so every
    // component in this file is invisible to it (verified: a plain sibling panel
    // emits compiler memo-cache output, this all-observer file emits none, in both
    // dev and build). Without explicit useCallback these reallocate on every
    // observer re-render (e.g. per contrast-brush tick), defeating the memoized rows.
    const toggleGroup = useCallback((groupId: string) => {
        setCollapsedGroups((current) => {
            const next = new Set(current);
            if (!next.delete(groupId)) next.add(groupId);
            return next;
        });
    }, []);

    const onDragStart = useCallback((event: DragStartEvent) => {
        const id = String(event.active.id);
        setDrag({ activeId: id, overId: id, depthOffset: 0 });
    }, []);
    const onDragMove = useCallback((event: DragMoveEvent) => {
        const depthOffset = Math.round(event.delta.x / TREE_INDENT_PX);
        setDrag((current) => (current && current.depthOffset !== depthOffset ? { ...current, depthOffset } : current));
    }, []);
    const onDragOver = useCallback((event: DragOverEvent) => {
        const overId = event.over ? String(event.over.id) : null;
        setDrag((current) => (current && overId && current.overId !== overId ? { ...current, overId } : current));
    }, []);
    const onDragCancel = useCallback(() => setDrag(null), []);

    const onUngroup = useCallback(
        (groupId: string) => {
            mutateStack((current) => {
                ungroupRenderStackEntry(current, groupId);
            });
            // the group is gone; its layers keep any failures of their own
            chart.clearLayerFailure(groupId);
            if (selectedEntryId === groupId) setSelectedEntryId(null);
            if (expandedEntryId === groupId) setExpandedEntryId(null);
            if (solo?.focusId === groupId) exitSolo();
        },
        [chart, mutateStack, selectedEntryId, expandedEntryId, solo, exitSolo],
    );

    const onInsert = useCallback(
        (option: InsertOption, parentId: string | null) => {
            // Same policy as enabling an available row: a newly added visible layer ends Solo.
            if (solo) dismissSoloHighlight();
            let id: string | null = null;
            const named = new Set(
                stack
                    ? Array.from(walkRenderStackEntries(stack.entries)).flatMap((e) => {
                          const n = e.kind === "host" ? nodeIdFromComputedHostLayerId(e.source.hostLayerId) : null;
                          return n ? [n] : [];
                      })
                    : [],
            );
            const nodeId = option.kind === "computed" ? addPatchGridNode(chartManager.computed, chart, named) : null;
            mutateStack((current) => {
                id =
                    option.kind === "group"
                        ? insertRenderStackGroup(current, parentId)
                        : option.kind === "computed"
                          ? nodeId &&
                            insertComputedRenderStackEntry(
                                current,
                                nodeId,
                                {
                                    [DISPLAY_NAME_PROP]: option.label.replace("…", ""),
                                    opacity: DEFAULT_COMPUTED_OPACITY,
                                },
                                parentId,
                            )
                          : insertSpatialRenderStackEntry(
                                current,
                                option.type,
                                option.elementKey,
                                defaultPropsForSpatialElement(option.type),
                                parentId,
                            );
            });
            if (parentId) {
                // show what was just added to it
                setCollapsedGroups((current) => {
                    if (!current.has(parentId)) return current;
                    const next = new Set(current);
                    next.delete(parentId);
                    return next;
                });
            }
            if (id) {
                setSelectedEntryId(id);
                setExpandedEntryId(id);
            }
        },
        [chart, chartManager, config, dismissSoloHighlight, mutateStack, solo, stack],
    );
    const onAddInto = useCallback((groupId: string, anchor: HTMLElement) => {
        setAddMenu({ anchor, parentId: groupId });
    }, []);

    const onRemove = useCallback(
        (id: string) => {
            // a grid of the removed layer's fill (or of a layer in a removed group) goes with it
            const gridded = layerFillGrid(config)?.layer;
            const removed = stack ? findRenderStackEntry(stack, id) : undefined;
            const removesGridded =
                removed &&
                gridded &&
                (removed.id === gridded ||
                    (removed.kind === "group" &&
                        Array.from(walkRenderStackEntries(removed.children)).some((e) => e.id === gridded)));
            // the nodes drawn by what is removed, checked once it is gone: see `pruneComputedNodes`
            const nodes = removed
                ? Array.from(walkRenderStackEntries([removed])).flatMap((e) => {
                      const node = e.kind === "host" ? nodeIdFromComputedHostLayerId(e.source.hostLayerId) : null;
                      return node ? [node] : [];
                  })
                : [];
            mutateStack((current) => removeRenderStackEntry(current, id));
            if (nodes.length && chartManager.computed) {
                pruneComputedNodes(chartManager.computed, nodes, appViewSource(chartManager)).catch((e) =>
                    console.error("Removing unused computed nodes failed:", e),
                );
            }
            if (removesGridded) {
                action(() => {
                    config.grid = null;
                })();
            }
            chart.clearLayerFailure(id);
            if (selectedEntryId === id) setSelectedEntryId(null);
            if (expandedEntryId === id) setExpandedEntryId(null);
            if (solo?.focusId === id) exitSolo();
        },
        [chart, chartManager, config, stack, mutateStack, selectedEntryId, expandedEntryId, solo, exitSolo],
    );

    const onEnableAvailable = useCallback(
        (elementType: RenderStackSpatialElementType, elementKey: string) => {
            // Enabling another catalog row leaves current visibility as-is; just drop Solo chrome.
            if (solo) dismissSoloHighlight();
            onInsert({ kind: "spatial", type: elementType, elementKey, label: `${elementType}: ${elementKey}` }, null);
        },
        [dismissSoloHighlight, onInsert, solo],
    );

    /** Enable an available catalog element and solo it immediately. */
    const onSoloAvailable = useCallback(
        (elementType: RenderStackSpatialElementType, elementKey: string) => {
            if (!stack) return;
            // Restore prior solo visibility before capturing the new snapshot.
            if (solo) {
                const prior = solo.snapshot;
                mutateStack((s) => {
                    restoreSoloVisibilitySnapshot(s, prior, chart.layerFailures);
                });
                setSolo(null);
                chart.setSoloCommittedVisibility(null);
            }
            let id: string | null = null;
            mutateStack((current) => {
                id = insertSpatialRenderStackEntry(
                    current,
                    elementType,
                    elementKey,
                    defaultPropsForSpatialElement(elementType),
                    null,
                );
            });
            if (!id) return;
            const snapshot: Record<string, boolean> = {};
            for (const entry of walkRenderStackEntries(stack.entries)) {
                snapshot[entry.id] = entry.visible;
            }
            setSolo({ focusId: id, snapshot });
            chart.setSoloCommittedVisibility(snapshot);
            applySoloVisibility(stack, id, snapshot, setEntriesVisible);
            setSelectedEntryId(id);
        },
        [chart, mutateStack, setEntriesVisible, solo, stack],
    );

    if (!stack?.entries.length) {
        return (
            <div className="block w-full p-3">
                <Typography color="text.secondary">Layer stack is loading…</Typography>
            </div>
        );
    }

    // Top-level entries other than MDV overlays, and groups other than ones holding only MDV
    // overlays (the data points' group): those are listed with the overlays they hold.
    const spatialEntries = stack.entries.filter((entry) =>
        entry.kind === "group"
            ? !Array.from(walkRenderStackEntries(entry.children)).some(
                  (child) => child.kind === "host" && isDeckHostLayerId(child.id),
              )
            : !isDeckHostLayerId(entry.id),
    );
    // While a group is dragged its children go with it, so they are not rows of their own.
    // Reordering while a filter is active is disabled — drop projection would see only
    // filtered rows and can infer the wrong parent from hidden neighbours.
    const filterActive = Boolean(filterQuery);
    const treeRows = flattenLayerTree(spatialEntries, collapsedGroups, drag?.activeId ?? null);
    const projected =
        drag && !filterActive ? projectLayerTreeDrop(treeRows, drag.activeId, drag.overId, drag.depthOffset) : null;
    const onDragEnd = (event: DragEndEvent) => {
        const state = drag;
        setDrag(null);
        if (filterActive || !state || !event.over) return;
        // from the release itself: the last move may not have reached `drag` yet
        const depthOffset = Math.round(event.delta.x / TREE_INDENT_PX);
        const drop = projectLayerTreeDrop(treeRows, state.activeId, String(event.over.id), depthOffset);
        if (!drop) return;
        const from = findRenderStackSiblings(stack, state.activeId);
        const unchanged =
            from &&
            (from.parent?.id ?? null) === drop.parentId &&
            (from.siblings[from.index - 1]?.id ?? null) === drop.afterId;
        if (unchanged) return;
        mutateStack((current) => {
            moveRenderStackEntry(current, state.activeId, drop.parentId, drop.afterId);
        });
    };
    // MDV overlays always draw above SpatialData layers, so they are listed apart, in a fixed
    // order, and cannot be dragged among them. They may sit inside a group.
    const hasEntry = (deckId: DeckOverlayId) => findRenderStackEntry(stack, deckHostLayerId(deckId)) !== undefined;
    const listedOverlays = LISTED_DECK_OVERLAYS.filter((row) =>
        row.kind === "overlay" ? hasEntry(row.deckId) : row.children.some(hasEntry),
    );

    const missingSpatial =
        spatialData && coordinateSystem
            ? listSpatialElementsMissingFromStack(spatialData, coordinateSystem, stack)
            : [];
    const filteredMissing = missingSpatial.filter(
        (item) => matchesFilter(item.elementKey) || matchesFilter(`${item.elementType}: ${item.elementKey}`),
    );

    // Search walks the full tree (including collapsed groups). Matching rows are shown with
    // their ancestors; collapsedGroups is not modified.
    const filteredTreeRows = (() => {
        if (!filterActive) return treeRows;
        const fullRows = flattenLayerTree(spatialEntries, new Set(), drag?.activeId ?? null);
        const nameById = new Map<string, string>();
        for (const entry of walkRenderStackEntries(spatialEntries)) {
            nameById.set(entry.id, renderStackEntryDisplayName(entry, stack));
        }
        const keep = new Set<string>();
        const parentById = new Map(fullRows.map((row) => [row.id, row.parentId]));
        for (const row of fullRows) {
            const name = nameById.get(row.id) ?? "";
            if (!matchesFilter(name)) continue;
            keep.add(row.id);
            let parentId = parentById.get(row.id) ?? null;
            while (parentId) {
                keep.add(parentId);
                parentId = parentById.get(parentId) ?? null;
            }
        }
        return fullRows
            .filter((row) => keep.has(row.id))
            .map((row) => (row.isGroup ? { ...row, expanded: true } : row));
    })();

    const countEffectivelyShownSpatial = (entries: typeof spatialEntries, ancestorsVisible: boolean): number => {
        let n = 0;
        for (const entry of entries) {
            const visible = ancestorsVisible && entry.visible;
            if (entry.kind === "spatial" && visible) n += 1;
            if (entry.kind === "group") n += countEffectivelyShownSpatial(entry.children, visible);
        }
        return n;
    };
    const shownSpatialCount = countEffectivelyShownSpatial(spatialEntries, true);
    const totalSpatialCatalog =
        Array.from(walkRenderStackEntries(spatialEntries)).filter((e) => e.kind === "spatial").length +
        missingSpatial.length;
    const catalogEmpty = spatialEntries.length === 0 && missingSpatial.length === 0;
    const filterHidesAll =
        filterActive && !catalogEmpty && filteredTreeRows.length === 0 && filteredMissing.length === 0;

    return (
        <div className="flex flex-col w-full h-full min-h-0">
            <div className="flex flex-wrap items-center gap-1 border-b border-gray-200 px-2 py-1 dark:border-gray-700">
                <TextField
                    size="small"
                    type="search"
                    value={catalogFilter}
                    onChange={(e) => setCatalogFilter(e.target.value)}
                    placeholder="Filter layers…"
                    aria-label="Filter layers"
                    sx={{ flex: "1 1 140px", minWidth: 120 }}
                />
                {solo && (
                    <Button size="small" variant="outlined" onClick={exitSolo}>
                        Exit solo
                    </Button>
                )}
            </div>
            <div className="min-h-0 flex-1 overflow-y-auto">
                <>
                    <div className="flex items-center pr-1">
                        <button
                            type="button"
                            className="flex grow items-center gap-1 px-1 py-0.5 text-left hover:bg-gray-100 dark:hover:bg-gray-800"
                            onClick={() => setSpatialCollapsed((c) => !c)}
                        >
                            {spatialCollapsed ? (
                                <ChevronRightIcon fontSize="small" />
                            ) : (
                                <ExpandMoreIcon fontSize="small" />
                            )}
                            <Typography
                                variant="caption"
                                color="text.secondary"
                                className="font-semibold uppercase tracking-wide select-none"
                            >
                                Spatial elements
                            </Typography>
                            <Typography variant="caption" color="text.secondary" className="font-mono normal-case">
                                {shownSpatialCount}/{totalSpatialCatalog} shown
                            </Typography>
                        </button>
                        <IconButton
                            size="small"
                            onClick={(e) => setAddMenu({ anchor: e.currentTarget, parentId: null })}
                            aria-label="add a layer"
                            title="Add a layer or group"
                        >
                            <AddIcon fontSize="small" />
                        </IconButton>
                    </div>
                    <Collapse in={!spatialCollapsed}>
                        {catalogEmpty && (
                            <Typography variant="body2" color="text.secondary" className="px-3 py-1">
                                No SpatialData layers for this region.
                            </Typography>
                        )}
                        {filterHidesAll && (
                            <Typography variant="body2" color="text.secondary" className="px-3 py-1">
                                No layers match this filter.
                            </Typography>
                        )}
                        <DndContext
                            sensors={sensors}
                            collisionDetection={closestCenter}
                            onDragStart={filterActive ? () => undefined : onDragStart}
                            onDragMove={filterActive ? () => undefined : onDragMove}
                            onDragOver={filterActive ? () => undefined : onDragOver}
                            onDragEnd={onDragEnd}
                            onDragCancel={onDragCancel}
                        >
                            <SortableContext
                                items={filteredTreeRows.map((row) => row.id)}
                                strategy={verticalListSortingStrategy}
                            >
                                {filteredTreeRows.map((row) => (
                                    <SortableLayerTreeRow
                                        key={row.id}
                                        entryId={row.id}
                                        depth={row.id === drag?.activeId && projected ? projected.depth : row.depth}
                                        selected={selectedEntryId === row.id}
                                        onSelect={setSelectedEntryId}
                                        onRemove={onRemove}
                                        onUngroup={onUngroup}
                                        onAddInto={onAddInto}
                                        propsExpanded={expandedEntryId === row.id}
                                        onToggleProps={onToggleProps}
                                        onSolo={onSolo}
                                        soloFocus={solo?.focusId === row.id}
                                        soloDimmed={solo !== null}
                                        onUserToggleVisible={onUserToggleVisible}
                                        dragDisabled={filterActive}
                                        expander={
                                            row.isGroup
                                                ? {
                                                      expanded: filterActive
                                                          ? row.expanded
                                                          : !collapsedGroups.has(row.id),
                                                      onToggle: () => {
                                                          if (!filterActive) toggleGroup(row.id);
                                                      },
                                                  }
                                                : undefined
                                        }
                                    />
                                ))}
                            </SortableContext>
                        </DndContext>
                        {filteredMissing.map((item) => (
                            <AvailableSpatialRow
                                key={`${item.elementType}:${item.elementKey}`}
                                elementType={item.elementType}
                                elementKey={item.elementKey}
                                onEnable={() => onEnableAvailable(item.elementType, item.elementKey)}
                                onSolo={() => onSoloAvailable(item.elementType, item.elementKey)}
                            />
                        ))}
                    </Collapse>
                </>
                {listedOverlays.length > 0 && (
                    <>
                        <button
                            type="button"
                            className="flex w-full items-center gap-1 px-1 py-0.5 text-left hover:bg-gray-100 dark:hover:bg-gray-800"
                            onClick={() => setDeckCollapsed((c) => !c)}
                        >
                            {deckCollapsed ? (
                                <ChevronRightIcon fontSize="small" />
                            ) : (
                                <ExpandMoreIcon fontSize="small" />
                            )}
                            <Typography
                                variant="caption"
                                color="text.secondary"
                                className="font-semibold uppercase tracking-wide select-none"
                            >
                                MDV data
                            </Typography>
                        </button>
                        <Collapse in={!deckCollapsed}>
                            {listedOverlays.map((row) => {
                                if (row.kind === "overlay") {
                                    const entryId = deckHostLayerId(row.deckId);
                                    const entry = findRenderStackEntry(stack, entryId);
                                    if (!entry || !matchesFilter(renderStackEntryDisplayName(entry, stack))) {
                                        return null;
                                    }
                                    return (
                                        <LayerTreeRow
                                            key={row.deckId}
                                            entryId={entryId}
                                            selected={selectedEntryId === entryId}
                                            onSelect={setSelectedEntryId}
                                            onRemove={onRemove}
                                            propsExpanded={expandedEntryId === entryId}
                                            onToggleProps={onToggleProps}
                                            onSolo={onSolo}
                                            soloFocus={solo?.focusId === entryId}
                                            soloDimmed={solo !== null}
                                            onUserToggleVisible={onUserToggleVisible}
                                        />
                                    );
                                }
                                if (filterQuery) {
                                    const labelMatch = matchesFilter(row.label);
                                    const childMatch = row.children.some((deckId) => {
                                        const entry = findRenderStackEntry(stack, deckHostLayerId(deckId));
                                        return (
                                            entry != null && matchesFilter(renderStackEntryDisplayName(entry, stack))
                                        );
                                    });
                                    if (!labelMatch && !childMatch) return null;
                                }
                                return (
                                    <OverlayGroupRow
                                        key={row.label}
                                        label={row.label}
                                        deckIds={row.children}
                                        selectedEntryId={selectedEntryId}
                                        onSelect={setSelectedEntryId}
                                        onRemove={onRemove}
                                        expandedEntryId={expandedEntryId}
                                        onToggleProps={onToggleProps}
                                        onSolo={onSolo}
                                        solo={solo}
                                        onUserToggleVisible={onUserToggleVisible}
                                        onDismissSolo={dismissSoloHighlight}
                                    />
                                );
                            })}
                        </Collapse>
                    </>
                )}
            </div>

            <Menu
                anchorEl={addMenu?.anchor}
                open={addMenu !== null}
                onClose={() => setAddMenu(null)}
                slotProps={{ paper: { sx: { maxHeight: 360 } } }}
            >
                {insertOptions.flatMap((option, index) => {
                    const section = INSERT_SECTION[option.kind];
                    const newSection = section && INSERT_SECTION[insertOptions[index - 1]?.kind ?? "group"] !== section;
                    const table = option.kind === "spatial" ? tableSummary(option.type, option.elementKey) : null;
                    const item = (
                        <MenuItem
                            key={option.label}
                            dense
                            onClick={() => {
                                const parentId = addMenu?.parentId ?? null;
                                setAddMenu(null);
                                onInsert(option, parentId);
                            }}
                        >
                            {option.kind === "group" ? "Group (drag layers into it)" : option.label}
                            {table && <ElementTableMenuHint summary={table} />}
                            {option.kind === "computed" && <PreviewChip />}
                        </MenuItem>
                    );
                    return newSection
                        ? [
                              <Divider key={`divider-${option.kind}`} />,
                              <ListSubheader key={`section-${option.kind}`}>{section}</ListSubheader>,
                              item,
                          ]
                        : [item];
                })}
            </Menu>
        </div>
    );
});

export default SpatialLayerDialogComponent;
