import { Box, Button, List, ListItemButton, ListItemText, ListSubheader, Typography } from "@mui/material";
import { observer } from "mobx-react-lite";
import { useState } from "react";
import type { ProjectComputed } from "../../derivedDataSources";
import { cellsOf } from "../patchGridControls";
import { screenNodeFor, zonalNodesFor } from "../patchStats";
import { type GraphItem, itemId } from "./graphModel";
import { opEntry, opGroups } from "./opCatalog";

/** Something the palette asks the editor to do when "Add" is pressed. */
export type AddAction =
    /** Open the patch-grid dialog over a datasource's cells: it creates the grid and its table. */
    | { kind: "patchGrid"; datasource: string }
    /** Show the zonal-stats editor for a patch grid with no statistics yet: its first channel makes the node. */
    | { kind: "zonalStats"; patchNode: string }
    /** Show the anchor-screen controls for a zonal node with no screen yet. */
    | { kind: "anchorScreen"; zonalNode: string }
    /** The node already exists: select it. */
    | { kind: "select"; id: string };

export type AddPlan = { ok: true; action: AddAction; label: string } | { ok: false; why: string };

/** The node (or a writer of the table) of op `op` behind a selected item. */
function nodeOfOp(computed: ProjectComputed, item: GraphItem | undefined, op: string): string | undefined {
    if (!item) return undefined;
    const runtime = computed.runtime;
    if (item.kind === "node") return item.op === op ? item.nodeId : undefined;
    if (item.kind === "table") return item.table.nodes.find((n) => runtime.spec(n)?.op === op);
    return undefined;
}

/** What adding op `op` would do with the selection, or why it can't. */
export function planAdd(
    computed: ProjectComputed,
    op: string,
    selection: GraphItem | undefined,
    hasCells: (datasource: string) => boolean,
): AddPlan {
    const runtime = computed.runtime;
    switch (op) {
        case "patchGrid":
            if (selection?.kind === "datasource" && hasCells(selection.datasource)) {
                return {
                    ok: true,
                    action: { kind: "patchGrid", datasource: selection.datasource },
                    label: "Add to graph",
                };
            }
            return { ok: false, why: "Select a datasource with cell positions." };
        case "zonalStats": {
            const grid = nodeOfOp(computed, selection, "patchGrid");
            if (!grid) return { ok: false, why: "Select a patch grid, or its table." };
            const zonal = zonalNodesFor(runtime, grid)[0];
            return zonal
                ? { ok: true, action: { kind: "select", id: itemId.node(zonal.id) }, label: "Open it to add channels" }
                : { ok: true, action: { kind: "zonalStats", patchNode: grid }, label: "Add to graph" };
        }
        case "anchorScreen": {
            const zonal = nodeOfOp(computed, selection, "zonalStats");
            if (!zonal) return { ok: false, why: "Select Zonal stats, or the table it writes to." };
            const screen = screenNodeFor(runtime, zonal);
            return screen
                ? { ok: true, action: { kind: "select", id: itemId.node(screen.id) }, label: "Open the screen" }
                : { ok: true, action: { kind: "anchorScreen", zonalNode: zonal }, label: "Add to graph" };
        }
        default:
            return {
                ok: false,
                why: opEntry(op)?.addable === false ? "Made by its chart; not a graph node yet." : "Not offered here.",
            };
    }
}

export function hasCellsIn(datasource: string): boolean {
    const ds = window.mdv.chartManager.dsIndex[datasource]?.dataStore;
    return !!ds && cellsOf(ds) !== undefined;
}

/**
 * The ops by group. Each says what it needs and makes, and whether the selection can feed it:
 * one it can't stays listed, with what it still needs.
 */
export const NodePalette = observer(function NodePalette({
    computed,
    selection,
    onAdd,
}: {
    computed: ProjectComputed;
    selection: GraphItem | undefined;
    onAdd(action: AddAction): void;
}) {
    const [picked, setPicked] = useState("patchGrid");
    const entry = opEntry(picked);
    const plan = planAdd(computed, picked, selection, hasCellsIn);
    return (
        <div className="grid gap-2">
            <div>
                <Typography variant="subtitle1" sx={{ fontWeight: 600 }}>
                    Add a node
                </Typography>
                <Typography variant="caption" color="text.secondary">
                    {selection ? `Connects to the selection: ${selection.title}` : "Select what it should read first."}
                </Typography>
            </div>
            <List dense disablePadding>
                {opGroups().map(({ group, ops }) => (
                    <li key={group}>
                        <ul style={{ padding: 0 }}>
                            <ListSubheader sx={{ lineHeight: "28px", bgcolor: "transparent" }}>{group}</ListSubheader>
                            {ops.map((op) => (
                                <ListItemButton
                                    key={op.id}
                                    selected={op.id === picked}
                                    onClick={() => setPicked(op.id)}
                                >
                                    <ListItemText
                                        primary={op.label}
                                        secondary={op.addable ? undefined : "Charts only"}
                                        primaryTypographyProps={{ variant: "body2" }}
                                    />
                                </ListItemButton>
                            ))}
                        </ul>
                    </li>
                ))}
            </List>
            {entry && (
                <Box sx={{ borderTop: 1, borderColor: "divider", pt: 1 }} className="grid gap-1">
                    <Typography variant="body2">{entry.about}</Typography>
                    <Typography variant="overline" sx={{ color: "text.secondary", fontWeight: 600 }}>
                        Needs
                    </Typography>
                    {entry.needs.map((n) => (
                        <Typography key={n.what} variant="body2">
                            {n.optional ? "○" : "•"} {n.what}
                            {n.optional ? " (optional)" : ""}
                        </Typography>
                    ))}
                    <Typography variant="overline" sx={{ color: "text.secondary", fontWeight: 600 }}>
                        Makes
                    </Typography>
                    {entry.makes.map((m) => (
                        <Typography key={m.what} variant="body2">
                            → <b>{m.what}</b>: {m.detail}
                        </Typography>
                    ))}
                    {plan.ok ? (
                        <Button variant="contained" size="small" sx={{ mt: 1 }} onClick={() => onAdd(plan.action)}>
                            {plan.label}
                        </Button>
                    ) : (
                        <Typography variant="caption" color="warning.main" sx={{ mt: 1 }}>
                            {plan.why}
                        </Typography>
                    )}
                </Box>
            )}
        </div>
    );
});
