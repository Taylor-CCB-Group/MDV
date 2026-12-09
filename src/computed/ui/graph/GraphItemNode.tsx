import { Box, LinearProgress, Typography, useTheme } from "@mui/material";
import { Handle, type Node, type NodeProps, Position } from "@xyflow/react";
import { observer } from "mobx-react-lite";
import type { ProjectComputed } from "../../derivedDataSources";
import type { GraphItem } from "./graphModel";
import { describeRun, type StatusTone } from "./nodeStatus";

export type GraphItemData = {
    item: GraphItem;
    computed: ProjectComputed;
    /** Not connected to the selection: drawn faint. */
    dimmed: boolean;
    /** Rows of a derived table's store, when it is registered. */
    rows?: number;
};

export type GraphItemFlowNode = Node<GraphItemData, "item">;

const KIND_LABEL: Record<GraphItem["kind"], string> = {
    datasource: "Datasource",
    image: "SpatialData image",
    shapes: "SpatialData shapes",
    node: "",
    table: "Derived table",
    chart: "Chart",
};

function useToneColor() {
    const theme = useTheme();
    return (tone: StatusTone) =>
        tone === "done"
            ? theme.palette.success.main
            : tone === "running"
              ? theme.palette.info.main
              : tone === "error"
                ? theme.palette.error.main
                : theme.palette.text.disabled;
}

export const NodeStatusLine = observer(function NodeStatusLine({
    computed,
    nodeId,
}: {
    computed: ProjectComputed;
    nodeId: string;
}) {
    const toneColor = useToneColor();
    const run = computed.runtime.run(nodeId);
    const s = describeRun(run, computed.runtime.isObserved(nodeId));
    return (
        <>
            <Typography variant="caption" sx={{ display: "flex", alignItems: "center", gap: 0.75, lineHeight: 1.3 }}>
                <Box
                    component="span"
                    aria-hidden
                    sx={{ width: 8, height: 8, borderRadius: "50%", bgcolor: toneColor(s.tone), flex: "none" }}
                />
                <Box component="span" sx={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}>
                    {s.text}
                </Box>
            </Typography>
            {s.tone === "running" && (
                <LinearProgress
                    variant={s.fraction !== undefined ? "determinate" : "indeterminate"}
                    value={s.fraction !== undefined ? 100 * s.fraction : undefined}
                    sx={{ mt: 0.5, height: 3 }}
                />
            )}
        </>
    );
});

function subtitle(item: GraphItem, rows: number | undefined): string {
    switch (item.kind) {
        case "image":
            return `${item.region} · ${item.channels.map(String).join(", ")}`;
        case "shapes":
            return item.region;
        case "table":
            return rows !== undefined
                ? `${rows.toLocaleString()} rows · key ${item.table.key}`
                : `Not computed · key ${item.table.key}`;
        case "chart":
            return `${item.chartType} on ${item.datasource}`;
        default:
            return "";
    }
}

/**
 * One item of the graph: a kind label, its name, and for a computed node its run's status. A
 * handle each side, since ports are named on the links rather than on the card.
 */
export function GraphItemNode({ data, selected }: NodeProps<GraphItemFlowNode>) {
    const theme = useTheme();
    const { item, computed, dimmed, rows } = data;
    const kind = item.kind === "node" ? item.opLabel : KIND_LABEL[item.kind];
    const border =
        item.kind === "table"
            ? theme.palette.success.light
            : item.kind === "chart"
              ? theme.palette.secondary.light
              : theme.palette.divider;
    const sub = subtitle(item, rows);
    return (
        <Box
            sx={{
                width: 240,
                px: 1.5,
                py: 1,
                borderRadius: 1,
                border: 2,
                borderColor: selected ? "primary.main" : border,
                bgcolor: "background.paper",
                color: "text.primary",
                opacity: dimmed ? 0.4 : 1,
                boxShadow: selected ? 3 : 0,
            }}
        >
            {item.column !== "source" && <Handle type="target" position={Position.Left} isConnectable={false} />}
            <Typography
                variant="overline"
                component="div"
                sx={{ lineHeight: 1.4, fontSize: 10, color: "text.secondary", fontWeight: 600 }}
            >
                {kind}
            </Typography>
            <Typography
                variant="body2"
                component="div"
                title={item.title}
                sx={{ fontWeight: 600, overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}
            >
                {item.title}
            </Typography>
            {sub && (
                <Typography
                    variant="caption"
                    component="div"
                    color="text.secondary"
                    title={sub}
                    sx={{ overflow: "hidden", textOverflow: "ellipsis", whiteSpace: "nowrap" }}
                >
                    {sub}
                </Typography>
            )}
            {item.kind === "node" && <NodeStatusLine computed={computed} nodeId={item.nodeId} />}
            {item.column !== "chart" && <Handle type="source" position={Position.Right} isConnectable={false} />}
        </Box>
    );
}
