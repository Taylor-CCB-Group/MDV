/** PROTOTYPE — the workspace's own chart header, in place of the chart's legacy title bar. */
import { Divider, ListItemIcon, Menu, MenuItem } from "@mui/material";
import {
    ChartBarIcon,
    ChartNoAxesColumnIcon,
    ChartScatterIcon,
    CopyIcon,
    EllipsisIcon,
    ExpandIcon,
    EyeOffIcon,
    LockIcon,
    LockOpenIcon,
    Maximize2Icon,
    Minimize2Icon,
    SlidersHorizontalIcon,
    Table2Icon,
    Trash2Icon,
    TypeIcon,
    XIcon,
} from "lucide-react";
import { type MouseEvent, useState } from "react";
import type { LegacyChartAction, LegacyChartAdapter, LegacyChartSummary, Point } from "./LegacyChartAdapter";

export function chartIcon(type: string) {
    if (/scatter|viv|spatial|umap/i.test(type)) return ChartScatterIcon;
    if (/table/i.test(type)) return Table2Icon;
    if (/text|markdown/i.test(type)) return TypeIcon;
    if (/row|bar|histogram/i.test(type)) return ChartBarIcon;
    return ChartNoAxesColumnIcon;
}

export const pointOf = (e: MouseEvent): Point => {
    const rect = e.currentTarget.getBoundingClientRect();
    return { x: rect.left, y: rect.bottom };
};

type Props = {
    chart: LegacyChartSummary;
    adapter: LegacyChartAdapter;
    locked: boolean;
    maximised: boolean;
    onToggleLock: () => void;
    onToggleMaximised: () => void;
    onOpenSettings: () => void;
    onHide: () => void;
};

export default function WorkspaceCardHeader({
    chart,
    adapter,
    locked,
    maximised,
    onToggleLock,
    onToggleMaximised,
    onOpenSettings,
    onHide,
}: Props) {
    const [menu, setMenu] = useState<{ at: Point; actions: LegacyChartAction[] }>();
    const [duplicating, setDuplicating] = useState(false);
    const Icon = chartIcon(chart.type);
    const maximiseLabel = maximised ? "Restore" : "Maximise";
    const MaximiseIcon = maximised ? Minimize2Icon : Maximize2Icon;
    const LockToggleIcon = locked ? LockOpenIcon : LockIcon;

    /** Closes the menu, then does something the menu offered. */
    const choose = (run: (at: Point) => void) => () => {
        const at = menu?.at ?? { x: 0, y: 0 };
        setMenu(undefined);
        run(at);
    };
    const duplicate = async () => {
        setDuplicating(true);
        await adapter.duplicateChart(chart.id);
        setDuplicating(false);
    };

    return (
        // biome-ignore lint/a11y/noStaticElementInteractions: double-click is a shortcut for the Maximise button
        <header
            className="workspace-card-head"
            onDoubleClick={(e) => {
                if (e.target instanceof Element && !e.target.closest("button")) onToggleMaximised();
            }}
        >
            <Icon className="workspace-card-type" aria-hidden="true" />
            <h3 title={chart.description ? `${chart.title}\n${chart.description}` : chart.title}>{chart.title}</h3>
            <span className="workspace-card-ds" title={`Data source: ${chart.dataSource}`}>
                {chart.dataSource}
            </span>
            {chart.filtering && (
                <button
                    type="button"
                    className="workspace-card-filter"
                    aria-label={`Remove the filter from ${chart.title}`}
                    title="Remove this chart's filter"
                    onClick={() => adapter.clearFilter(chart.id)}
                >
                    <span>Filtering</span>
                    <XIcon aria-hidden="true" />
                </button>
            )}
            {locked && (
                <span className="workspace-card-lock" title="Position locked" role="img" aria-label="Position locked">
                    <LockIcon aria-hidden="true" />
                </span>
            )}
            <div className="workspace-card-actions">
                <button
                    type="button"
                    className="is-optional"
                    aria-label={`Settings for ${chart.title}`}
                    title="Settings"
                    onClick={onOpenSettings}
                >
                    <SlidersHorizontalIcon aria-hidden="true" />
                </button>
                {maximised ? (
                    <button
                        type="button"
                        className="is-optional is-maximise"
                        aria-label={`Restore ${chart.title}`}
                        title="Restore (Esc)"
                        onClick={onToggleMaximised}
                    >
                        <MaximiseIcon aria-hidden="true" />
                    </button>
                ) : (
                    <button
                        type="button"
                        className="is-optional"
                        aria-label={`Full screen ${chart.title}`}
                        title="Full screen (Esc to leave)"
                        onClick={() => adapter.fullscreen(chart.id)}
                    >
                        <ExpandIcon aria-hidden="true" />
                    </button>
                )}
                <button
                    type="button"
                    aria-label={`More actions for ${chart.title}`}
                    aria-haspopup="menu"
                    aria-expanded={!!menu}
                    title="More"
                    onClick={(e) => setMenu({ at: pointOf(e), actions: adapter.chartActions(chart.id) })}
                >
                    <EllipsisIcon aria-hidden="true" />
                </button>
            </div>
            <Menu
                open={!!menu}
                onClose={() => setMenu(undefined)}
                anchorReference="anchorPosition"
                anchorPosition={menu ? { left: menu.at.x, top: menu.at.y } : undefined}
            >
                <MenuItem dense onClick={choose(onOpenSettings)}>
                    <ListItemIcon>
                        <SlidersHorizontalIcon size={16} />
                    </ListItemIcon>
                    Settings
                </MenuItem>
                <MenuItem dense disabled={duplicating} onClick={choose(() => void duplicate())}>
                    <ListItemIcon>
                        <CopyIcon size={16} />
                    </ListItemIcon>
                    Duplicate
                </MenuItem>
                <MenuItem dense onClick={choose(() => adapter.fullscreen(chart.id))}>
                    <ListItemIcon>
                        <ExpandIcon size={16} />
                    </ListItemIcon>
                    Full screen
                </MenuItem>
                <MenuItem dense onClick={choose(onToggleMaximised)}>
                    <ListItemIcon>
                        <MaximiseIcon size={16} />
                    </ListItemIcon>
                    {maximiseLabel}
                </MenuItem>
                <MenuItem dense onClick={choose(onToggleLock)}>
                    <ListItemIcon>
                        <LockToggleIcon size={16} />
                    </ListItemIcon>
                    {locked ? "Unlock position" : "Lock position"}
                </MenuItem>
                <MenuItem dense onClick={choose(onHide)}>
                    <ListItemIcon>
                        <EyeOffIcon size={16} />
                    </ListItemIcon>
                    Hide from view
                </MenuItem>
                {!!menu?.actions.length && <Divider />}
                {menu?.actions.map((action) => (
                    <MenuItem dense key={action.id} disabled={action.disabled} onClick={choose((at) => action.run(at))}>
                        {action.label}
                    </MenuItem>
                ))}
                <Divider />
                <MenuItem dense onClick={choose(() => adapter.deleteChart(chart.id))} sx={{ color: "error.main" }}>
                    <ListItemIcon sx={{ color: "inherit" }}>
                        <Trash2Icon size={16} />
                    </ListItemIcon>
                    Delete chart
                </MenuItem>
            </Menu>
        </header>
    );
}
