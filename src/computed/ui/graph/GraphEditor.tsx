import { Alert, Box, Button, Typography, useTheme } from "@mui/material";
import {
    Background,
    Controls,
    type Edge,
    MarkerType,
    type NodeChange,
    type NodeTypes,
    ReactFlow,
    ReactFlowProvider,
} from "@xyflow/react";
import "@xyflow/react/dist/style.css";
import { observer } from "mobx-react-lite";
import { useEffect, useState } from "react";
import { useChartManager } from "@/react/hooks";
import type { ProjectComputed } from "../../derivedDataSources";
import { PatchGridDialog } from "../PatchGridDialog";
import { PatchStatsPanel, ScreenControls } from "../PatchStatsPanel";
import { patchGridOptions } from "../patchGridControls";
import { screenNodeFor, zonalNodesFor } from "../patchStats";
import { type GraphItemFlowNode, GraphItemNode } from "./GraphItemNode";
import {
    type ChartRef,
    connected,
    type GraphLink,
    type GraphLinkStyle,
    graphModel,
    itemId,
    layoutModel,
} from "./graphModel";
import { Inspector } from "./Inspector";
import { type AddAction, NodePalette } from "./NodePalette";

const nodeTypes: NodeTypes = { item: GraphItemNode };

type Panel =
    | { kind: "inspect" }
    | { kind: "add" }
    | { kind: "zonalStats"; patchNode: string }
    | { kind: "anchorScreen"; zonalNode: string };

/** The charts in the view, as the model takes them. Not observable: read again on each render. */
function viewCharts(): ChartRef[] {
    const charts = window.mdv.chartManager.charts as Record<
        string,
        { chart: { config: { id: string; title?: string; type: string } }; dataSource: { name: string } }
    >;
    return Object.values(charts ?? {}).map(({ chart, dataSource }) => ({
        id: chart.config.id,
        title: chart.config.title ?? "",
        type: chart.config.type,
        datasource: dataSource.name,
    }));
}

function useLinkStyle() {
    const theme = useTheme();
    return (style: GraphLinkStyle): Partial<Edge> => {
        const stroke =
            style === "writes"
                ? theme.palette.success.main
                : style === "shows"
                  ? theme.palette.secondary.main
                  : style === "input"
                    ? theme.palette.primary.main
                    : theme.palette.text.disabled;
        return {
            style: {
                stroke,
                strokeWidth: style === "input" || style === "writes" ? 2 : 1.5,
                ...(style === "byName"
                    ? { strokeDasharray: "6 4" }
                    : style === "shows"
                      ? { strokeDasharray: "2 4" }
                      : {}),
            },
            markerEnd: { type: MarkerType.ArrowClosed, color: stroke, width: 16, height: 16 },
        };
    };
}

const LEGEND: { style: GraphLinkStyle; label: string }[] = [
    { style: "input", label: "input edge" },
    { style: "writes", label: "writes the table" },
    { style: "byName", label: "reads columns by name" },
];

/**
 * The project's computed graph: sources → nodes → tables → charts, with an inspector for the
 * selected item and a palette to add nodes. Edits apply as they are made and recompute what is
 * downstream and observed; what is saved with the project is how each table is made, not its rows.
 */
export const GraphEditor = observer(function GraphEditor({
    computed,
    initialSelection,
}: {
    computed: ProjectComputed;
    /** An item id (`itemId`) to select when the editor opens. */
    initialSelection?: string;
}) {
    const cm = useChartManager();
    const theme = useTheme();
    const linkStyle = useLinkStyle();
    // cheap to rebuild: the graph is tens of nodes, and the view's charts are not observable
    const model = graphModel(computed.runtime.graph.nodes, viewCharts());
    const layout = layoutModel(model);
    const [moved, setMoved] = useState<Record<string, { x: number; y: number }>>({});
    const [selected, setSelected] = useState<string | undefined>(initialSelection);
    const [panel, setPanel] = useState<Panel>({ kind: initialSelection ? "inspect" : "add" });
    const [error, setError] = useState<string>();

    const select = (id: string | undefined) => {
        setSelected(id);
        setPanel({ kind: "inspect" });
    };

    // a node made from the palette's pending editor is selected once it exists
    const madeZonal = panel.kind === "zonalStats" ? zonalNodesFor(computed.runtime, panel.patchNode)[0] : undefined;
    const madeScreen = panel.kind === "anchorScreen" ? screenNodeFor(computed.runtime, panel.zonalNode) : undefined;
    const madeId = (madeZonal ?? madeScreen)?.id;
    useEffect(() => {
        if (!madeId) return;
        setSelected(itemId.node(madeId));
        setPanel({ kind: "inspect" });
    }, [madeId]);

    const selectedItem = model.items.find((i) => i.id === selected);
    const lit = selectedItem ? connected(model, selectedItem.id) : undefined;
    const rowsOf = (name: string) => cm.dsIndex[name]?.dataStore?.size;

    const flowNodes: GraphItemFlowNode[] = model.items.map((item) => ({
        id: item.id,
        type: "item",
        position: moved[item.id] ?? layout.get(item.id) ?? { x: 0, y: 0 },
        selected: item.id === selected,
        data: {
            item,
            computed,
            dimmed: lit !== undefined && !lit.has(item.id),
            rows: item.kind === "table" ? rowsOf(item.title) : undefined,
        },
    }));
    const flowEdges: Edge[] = model.links.map((l: GraphLink) => ({
        id: l.id,
        source: l.source,
        target: l.target,
        label: l.label,
        labelStyle: { fontSize: 11, fill: theme.palette.text.secondary },
        labelBgStyle: { fill: theme.palette.background.paper },
        ...linkStyle(l.style),
        ...(lit && !(lit.has(l.source) && lit.has(l.target)) ? { style: { opacity: 0.25 } } : {}),
    }));

    const onNodesChange = (changes: NodeChange<GraphItemFlowNode>[]) => {
        const next: Record<string, { x: number; y: number }> = {};
        for (const c of changes) if (c.type === "position" && c.position) next[c.id] = c.position;
        if (Object.keys(next).length) setMoved((m) => ({ ...m, ...next }));
    };

    const onAdd = (action: AddAction) => {
        setError(undefined);
        switch (action.kind) {
            case "select":
                select(action.id);
                return;
            case "patchGrid": {
                const ds = cm.dsIndex[action.datasource]?.dataStore;
                if (!ds) {
                    setError(`No datasource "${action.datasource}"`);
                    return;
                }
                new PatchGridDialog(ds);
                return;
            }
            case "zonalStats":
            case "anchorScreen":
                setPanel(action);
                return;
        }
    };

    const pendingGrid = panel.kind === "zonalStats" ? patchGridOptions(computed, panel.patchNode) : undefined;

    return (
        <Box sx={{ display: "flex", height: "100%", minHeight: 0, color: "text.primary" }}>
            <Box sx={{ flex: 1, minWidth: 0, display: "flex", flexDirection: "column" }}>
                <Box
                    sx={{
                        display: "flex",
                        alignItems: "center",
                        gap: 1,
                        px: 1.5,
                        py: 1,
                        borderBottom: 1,
                        borderColor: "divider",
                    }}
                >
                    <Button
                        size="small"
                        variant={panel.kind === "add" ? "contained" : "outlined"}
                        onClick={() => setPanel({ kind: panel.kind === "add" ? "inspect" : "add" })}
                    >
                        Add node
                    </Button>
                    <Button size="small" onClick={() => setMoved({})} disabled={Object.keys(moved).length === 0}>
                        Tidy layout
                    </Button>
                    <Box sx={{ flex: 1 }} />
                    {LEGEND.map(({ style, label }) => {
                        const s = linkStyle(style).style ?? {};
                        return (
                            <Box key={style} sx={{ display: "flex", alignItems: "center", gap: 0.5 }}>
                                <svg width="24" height="8" aria-hidden="true">
                                    <line
                                        x1="0"
                                        y1="4"
                                        x2="24"
                                        y2="4"
                                        stroke={String(s.stroke)}
                                        strokeWidth={2}
                                        strokeDasharray={s.strokeDasharray ? String(s.strokeDasharray) : undefined}
                                    />
                                </svg>
                                <Typography variant="caption" color="text.secondary">
                                    {label}
                                </Typography>
                            </Box>
                        );
                    })}
                </Box>
                <Box sx={{ flex: 1, minHeight: 0, position: "relative" }}>
                    {computed.runtime.loadError && (
                        <Alert severity="warning" sx={{ position: "absolute", zIndex: 5, m: 1 }}>
                            {computed.runtime.loadError}
                        </Alert>
                    )}
                    <ReactFlow<GraphItemFlowNode>
                        nodes={flowNodes}
                        edges={flowEdges}
                        nodeTypes={nodeTypes}
                        onNodesChange={onNodesChange}
                        onNodeClick={(_, n) => select(n.id)}
                        onPaneClick={() => select(undefined)}
                        nodesConnectable={false}
                        edgesFocusable={false}
                        colorMode={theme.palette.mode}
                        fitView
                        fitViewOptions={{ padding: 0.15 }}
                        minZoom={0.2}
                        proOptions={{ hideAttribution: true }}
                    >
                        <Background gap={24} size={1} />
                        <Controls showInteractive={false} />
                    </ReactFlow>
                    {model.items.length === 0 && (
                        <Typography
                            variant="body2"
                            color="text.secondary"
                            sx={{
                                position: "absolute",
                                inset: 0,
                                display: "grid",
                                placeItems: "center",
                                pointerEvents: "none",
                            }}
                        >
                            No computed nodes yet. Add a patch grid over a datasource's cells to start.
                        </Typography>
                    )}
                </Box>
            </Box>
            <Box
                sx={{
                    width: 360,
                    flex: "none",
                    borderLeft: 1,
                    borderColor: "divider",
                    overflowY: "auto",
                    p: 2,
                    display: "grid",
                    alignContent: "start",
                    gap: 2,
                }}
            >
                {error && <Alert severity="error">{error}</Alert>}
                {panel.kind === "add" && <NodePalette computed={computed} selection={selectedItem} onAdd={onAdd} />}
                {panel.kind === "zonalStats" &&
                    (pendingGrid ? (
                        <>
                            <Typography variant="subtitle1" sx={{ fontWeight: 600 }}>
                                New zonal stats on {pendingGrid.name}
                            </Typography>
                            <PatchStatsPanel
                                computed={computed}
                                patchNode={panel.patchNode}
                                cells={pendingGrid.cells}
                                region={pendingGrid.region}
                                screen={false}
                            />
                        </>
                    ) : (
                        <Alert severity="warning">The patch grid has been removed.</Alert>
                    ))}
                {panel.kind === "anchorScreen" && (
                    <>
                        <Typography variant="subtitle1" sx={{ fontWeight: 600 }}>
                            New anchor screen
                        </Typography>
                        <ScreenControls computed={computed} zonalNode={panel.zonalNode} />
                    </>
                )}
                {panel.kind === "inspect" &&
                    (selectedItem ? (
                        <Inspector
                            computed={computed}
                            item={selectedItem}
                            model={model}
                            rows={selectedItem.kind === "table" ? rowsOf(selectedItem.title) : undefined}
                            onSelect={select}
                        />
                    ) : (
                        <Typography variant="body2" color="text.secondary">
                            Click a node to edit it. Edits recompute downstream as you make them; what is saved is how
                            each table is made, not its rows.
                        </Typography>
                    ))}
            </Box>
        </Box>
    );
});

/** The editor in its own React Flow context, for a dialog or a panel. */
export function GraphEditorRoot(props: { computed: ProjectComputed; initialSelection?: string }) {
    return (
        <ReactFlowProvider>
            <GraphEditor {...props} />
        </ReactFlowProvider>
    );
}
