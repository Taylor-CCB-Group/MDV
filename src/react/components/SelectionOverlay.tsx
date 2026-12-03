import { DrawPolygonByDraggingMode, type GeoJsonEditMode, TranslateMode } from "@deck.gl-community/editable-layers";
import { GridViewOutlined, TuneOutlined } from "@mui/icons-material";
import AddCircleOutlinedIcon from "@mui/icons-material/AddCircleOutlined";
import ChevronLeftIcon from "@mui/icons-material/ChevronLeft";
import ChevronRightIcon from "@mui/icons-material/ChevronRight";
import CloseOutlinedIcon from "@mui/icons-material/CloseOutlined";
import DoneOutlinedIcon from "@mui/icons-material/DoneOutlined";
import LayersOutlinedIcon from "@mui/icons-material/LayersOutlined";
import PanToolOutlinedIcon from "@mui/icons-material/PanToolOutlined";
import { ButtonGroup, Divider, Menu, MenuItem, type Theme, ThemeProvider } from "@mui/material"; //check tree-shaking...
import { LassoIcon, SplinePointerIcon, VectorSquareIcon } from "lucide-react";
import { action } from "mobx";
import { observer } from "mobx-react-lite";
import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { createPortal } from "react-dom";
import { EditMode, PolygonMode, RectangleMode } from "@/editable-layers/selectionModes";
// Debug: registers `__crossPcf.selection(chart)` until cross-PCF has a real consumer.
import "@/spatial_stats/crossPcfDebug";
import { useChart } from "../context";
import type { DualContourLegacyConfig } from "../contour_state";
import { useChartID, useConfig, useParamColumns, useTheme } from "../hooks";
import useGateActions from "../hooks/useGateActions";
import { useSpatialLayers } from "../spatial_context";
import type { DeckScatterConfigWithRegion } from "./DeckScatterReactWrapper";
import GateNameDialog from "./GateNameDialog";
import IconWithTooltip from "./IconWithTooltip";
import ManageGateDialogWrapper from "./ManageGateDialogWrapper";
import PolygonIcon from "./PolygonIcon";

// the conventional icon for each selection tool, from open-licence sets (lucide: ISC)
export const Tools = {
    pan: {
        name: "Pan",
        ToolIcon: PanToolOutlinedIcon,
        mode: TranslateMode,
    },
    rectangle: {
        name: "Rectangle",
        ToolIcon: VectorSquareIcon,
        mode: RectangleMode,
    },
    // todo: add these back in once we have deck EditableGeoJsonLayer etc in place...
    polygon: {
        name: "Polygon",
        ToolIcon: PolygonIcon,
        mode: PolygonMode,
    },
    freehand: {
        name: "Freehand",
        ToolIcon: LassoIcon,
        mode: DrawPolygonByDraggingMode,
    },
    transform: {
        name: "Modify",
        ToolIcon: SplinePointerIcon,
        mode: EditMode,
    },
    // measure: {
    //     name: "Measure",
    //     ToolIcon: StraightenIcon,
    //     mode: DrawLineStringMode
    // },
} as const;
type ToolIcon = (typeof Tools)[keyof typeof Tools]["ToolIcon"];
export type Tool = (typeof Tools)[keyof typeof Tools]["name"];
const ToolArray = Object.values(Tools);
const EDIT_MODE_TOOL_NAMES: Tool[] = ["Pan", "Modify"];

type ToolButtonProps = {
    name: Tool;
    ToolIcon: ToolIcon;
    selectedTool: Tool;
    setSelectedTool: (tool: Tool) => void;
    /** Defaults to the tool's name. */
    tooltipText?: string;
};

const ToolButton = observer(({ name, ToolIcon, selectedTool, setSelectedTool, tooltipText }: ToolButtonProps) => {
    const theme = useTheme();
    const selectedBackgroundColor = theme === "dark" ? "rgba(255,255,255,0.2)" : "rgba(48, 46, 46, 0.18)";
    const style = useMemo(
        () => ({
            backgroundColor: selectedTool === name ? selectedBackgroundColor : "transparent",
            color: "var(--text_color)",
            borderRadius: 10,
            zIndex: 2,
        }),
        [selectedTool, name, selectedBackgroundColor],
    );
    return (
        <IconWithTooltip
            tooltipText={tooltipText ?? name}
            onClick={() => setSelectedTool(name)}
            iconButtonProps={{
                sx: style,
                "aria-label": name,
                "aria-pressed": selectedTool === name,
            }}
        >
            <ToolIcon size={20} />
        </IconWithTooltip>
    );
});

/** Tools in a vertical rail have their tooltips beside them, clear of the next tool. */
const railTheme = (theme: Theme): Theme => ({
    ...theme,
    components: { ...theme.components, MuiTooltip: { defaultProps: { placement: "right" } } },
});

/**
 * Turns the chart's grid off, or on: with a grid shown, back to one plot; without, the grid it
 * can show, or a menu of them when there are several (see `gridChoices`). Density fields are
 * offered only when there are some.
 */
const GridButton = observer(function GridButton() {
    const chart = useChart<DeckScatterConfigWithRegion>();
    const config = useConfig<DeckScatterConfigWithRegion & DualContourLegacyConfig>();
    const [menuAnchor, setMenuAnchor] = useState<HTMLElement | null>(null);
    const hasDensityFields = (config.densityFields?.length ?? 0) > 0;
    const choices = (chart.gridChoices?.() ?? []).filter(
        (choice) => choice.value !== "region" && (choice.value !== "densityFields" || hasDensityFields),
    );
    const buttonSx = { color: "var(--text_color)", borderRadius: 10, zIndex: 2 };
    if (config.grid) {
        return (
            <IconWithTooltip
                tooltipText="Show on one plot"
                onClick={() => chart.showGrid?.("none")}
                iconButtonProps={{ sx: buttonSx, "aria-label": "Show on one plot" }}
            >
                <LayersOutlinedIcon />
            </IconWithTooltip>
        );
    }
    if (choices.length === 0) return null;
    const only = choices.length === 1 ? choices[0] : undefined;
    const label = only ? `Show as a grid: ${only.name.toLowerCase()}` : "Show as a grid…";
    return (
        <>
            <IconWithTooltip
                tooltipText={label}
                onClick={(event) => {
                    if (only) chart.showGrid?.(only.value);
                    else setMenuAnchor(event.currentTarget);
                }}
                iconButtonProps={{
                    sx: buttonSx,
                    "aria-label": label,
                    "aria-haspopup": only ? undefined : "menu",
                }}
            >
                <GridViewOutlined />
            </IconWithTooltip>
            <Menu
                anchorEl={menuAnchor}
                open={menuAnchor !== null}
                onClose={() => setMenuAnchor(null)}
                container={chart.observable.container}
            >
                {choices.map((choice) => (
                    <MenuItem
                        key={choice.value}
                        dense
                        onClick={() => {
                            setMenuAnchor(null);
                            chart.showGrid?.(choice.value);
                        }}
                    >
                        {choice.name}
                    </MenuItem>
                ))}
            </Menu>
        </>
    );
});

export default observer(function SelectionOverlay() {
    const { selectionProps } = useSpatialLayers();
    const chart = useChart<DeckScatterConfigWithRegion>();
    const chartId = useChartID();
    const config = useConfig<DeckScatterConfigWithRegion & DualContourLegacyConfig>();
    // gates are x / y outlines in the data; a 3D selection is an outline on the screen
    const canUseGates = config.dimension !== "3d";
    const {
        setSelectionMode,
        selectionFeatureCollection,
        editingGateId,
        setSelectionFeatureCollection,
        selectedTool,
        setSelectedTool: setSelectedToolX,
        lastDrawTool,
    } = selectionProps;
    const [cx, cy] = useParamColumns();

    const [gateDialogOpen, setGateDialogOpen] = useState(false);
    // open shows every tool; collapsed shows one button that switches between Pan and the last
    // drawing tool, so it covers less of the plot. Kept in the chart config, so it is saved with the view.
    const expanded = config.selection_toolbar_open ?? true;
    const toggleExpanded = useCallback(() => {
        action(() => {
            config.selection_toolbar_open = !(config.selection_toolbar_open ?? true);
        })();
    }, [config]);
    // a popped-out chart has its tools in its own window
    const { toolHost: host, container } = chart.observable;
    const toolHost = host?.ownerDocument === container.ownerDocument ? host : undefined;
    // editing a gate needs the edit tools in view; a tool host covers none of the plot
    const showAllTools = expanded || editingGateId != null || toolHost !== undefined;
    const manageGateByChartRef = useRef<Map<string, ManageGateDialogWrapper<DeckScatterConfigWithRegion>>>(new Map());
    const theme = useTheme();

    const {
        onDeleteGate,
        onExportClick,
        onRenameGate,
        onSaveGate,
        onEditGate,
        onConfirmEditGate,
        onCancelEditGate,
        onColorChange,
    } = useGateActions();

    useEffect(() => {
        // close the open dialog when unmounting the component
        return () => {
            const dlg = manageGateByChartRef.current.get(chartId);
            if (dlg) {
                setTimeout(() => dlg?.close(), 0);
            }
            manageGateByChartRef.current.delete(chartId);
        };
    }, [chartId]);

    const toolsToShow = useMemo(
        () => (editingGateId ? ToolArray.filter((t) => EDIT_MODE_TOOL_NAMES.includes(t.name)) : ToolArray),
        [editingGateId],
    );

    // biome-ignore lint/correctness/useExhaustiveDependencies: need to check that gate id is correct here?
    const setSelectedTool = useCallback(
        (tool: Tool) => {
            // pending refactor
            const mode = Object.values(Tools).find((t) => t.name === tool)?.mode;
            if (!mode) {
                console.error("no mode found for tool", tool);
                return;
            }

            //same composite mode order doesn't work for all tools, so making `mode()` be more explicit for each
            setSelectionMode(new mode() as GeoJsonEditMode);
            setSelectedToolX(tool);
        },
        [setSelectionMode, editingGateId, setSelectionFeatureCollection, setSelectedToolX],
    );
    // add a row of buttons to the top of the chart
    // rectangle, circle, polygon, lasso, magic wand, etc.
    // (thanks copilot, that may be over-ambitious)
    // It would be good to have a poly-line tool with draggable points, though.
    // Also a brush tool for painting on masks with variable radius.
    const toolButtons = useMemo(() => {
        if (!showAllTools) {
            // collapsed: one button that switches between moving the view and the last drawing tool
            const other = toolsToShow.find((t) => t.name === (selectedTool === "Pan" ? lastDrawTool : "Pan"));
            if (!other) return [];
            const tooltipText = other.name === "Pan" ? "Move the view" : `Select with ${other.name}`;
            return [
                <ToolButton
                    key={other.name}
                    name={other.name}
                    ToolIcon={other.ToolIcon}
                    selectedTool={selectedTool}
                    setSelectedTool={setSelectedTool}
                    tooltipText={tooltipText}
                />,
            ];
        }
        return toolsToShow.map(({ name, ToolIcon }) => (
            <ToolButton
                key={name}
                name={name}
                ToolIcon={ToolIcon}
                selectedTool={selectedTool}
                setSelectedTool={setSelectedTool}
            />
        ));
    }, [selectedTool, setSelectedTool, toolsToShow, showAllTools, lastDrawTool]);

    const onManageGatesClick = useCallback(() => {
        if (manageGateByChartRef.current.get(chartId)) {
            // a dialog already exists
            return;
        }

        // Create a new manage gates dialog for a chart
        const dialog = new ManageGateDialogWrapper({
            chart,
            xField: cx?.field,
            yField: cy?.field,
            onDelete: onDeleteGate,
            onColorChange,
            onRenameGate,
            onExportClick,
            onEdit: onEditGate,
            onClose: () => {
                // remove the entry of the dialog
                manageGateByChartRef.current.delete(chartId);
            },
            activeRegion: config?.region,
        });

        // create a new entry for the dialog for a chart
        manageGateByChartRef.current.set(chartId, dialog);
    }, [
        cx?.field,
        cy?.field,
        onDeleteGate,
        onEditGate,
        onColorChange,
        onRenameGate,
        onExportClick,
        chart,
        chartId,
        config?.region,
    ]);

    const hasSelection = useMemo(
        () => selectionFeatureCollection.features.length > 0,
        [selectionFeatureCollection.features.length],
    );

    const floatingSx = {
        backgroundColor: theme === "dark" ? "rgba(37,37,37,0.92)" : "rgba(245,245,245,0.92)",
        borderRadius: 0,
        borderBottomLeftRadius: "5px",
    };

    const toolbar = (
        <ButtonGroup
            variant={toolHost ? "text" : "contained"}
            orientation={toolHost ? "vertical" : "horizontal"}
            aria-label="choose tool for manipulating view or selection"
            //moving this to the top right corner and absolute to avoid interfering with axes
            className={toolHost ? undefined : `z-2 absolute top-0 right-0 opacity-90 ${showAllTools ? "p-2" : "p-1"}`}
            sx={toolHost ? undefined : floatingSx}
        >
            {!editingGateId && !toolHost && (
                <IconWithTooltip
                    tooltipText={expanded ? "Hide tools" : "Show tools"}
                    onClick={toggleExpanded}
                    iconButtonProps={{
                        sx: { color: "var(--text_color)", borderRadius: 10, zIndex: 2, px: 0.25 },
                        "aria-label": expanded ? "Hide tools" : "Show tools",
                        "aria-expanded": expanded,
                    }}
                >
                    {expanded ? <ChevronRightIcon /> : <ChevronLeftIcon />}
                </IconWithTooltip>
            )}
            {toolButtons}
            {showAllTools && (
                <>
                    <GridButton />
                    {canUseGates && (
                        <Divider
                            orientation={toolHost ? "horizontal" : "vertical"}
                            sx={
                                toolHost
                                    ? undefined
                                    : { color: "inherit", width: "5px", height: "35px", padding: "2px" }
                            }
                        />
                    )}
                    {canUseGates && (
                        <IconWithTooltip
                            tooltipText={"Manage Gates"}
                            onClick={onManageGatesClick}
                            iconButtonProps={{
                                sx: {
                                    color: "var(--text_color)",
                                    borderRadius: 10,
                                    zIndex: 2,
                                    ml: toolHost ? 0 : 1,
                                },
                                "aria-label": "Manage Gates",
                            }}
                        >
                            <TuneOutlined />
                        </IconWithTooltip>
                    )}
                </>
            )}
            {canUseGates && hasSelection && !editingGateId && (
                <IconWithTooltip
                    tooltipText={"Save selection as Gate"}
                    onClick={() => setGateDialogOpen(true)}
                    iconButtonProps={{
                        "aria-label": "Save Gate",
                    }}
                >
                    <AddCircleOutlinedIcon />
                </IconWithTooltip>
            )}
            {editingGateId && (
                <>
                    <IconWithTooltip
                        tooltipText={"Confirm"}
                        onClick={() => {
                            onConfirmEditGate().catch(console.error);
                        }}
                        iconButtonProps={{
                            sx: {
                                color: "green",
                                borderRadius: 10,
                                zIndex: 2,
                            },
                            "aria-label": "Confirm",
                        }}
                    >
                        <DoneOutlinedIcon />
                    </IconWithTooltip>
                    <IconWithTooltip
                        tooltipText={"Cancel"}
                        onClick={onCancelEditGate}
                        iconButtonProps={{
                            sx: {
                                color: "red",
                                borderRadius: 10,
                                zIndex: 2,
                            },
                            "aria-label": "Cancel",
                        }}
                    >
                        <CloseOutlinedIcon />
                    </IconWithTooltip>
                </>
            )}
        </ButtonGroup>
    );

    return (
        <>
            {toolHost ? createPortal(<ThemeProvider theme={railTheme}>{toolbar}</ThemeProvider>, toolHost) : toolbar}
            <GateNameDialog open={gateDialogOpen} onClose={() => setGateDialogOpen(false)} onSaveGate={onSaveGate} />
        </>
    );
});
