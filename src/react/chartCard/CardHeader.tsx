/** PROTOTYPE — a card's header, in place of the chart's legacy title bar. */
import FullscreenIcon from "@mui/icons-material/Fullscreen";
import FullscreenExitIcon from "@mui/icons-material/FullscreenExit";
import { Divider, ListItemIcon, Menu, MenuItem } from "@mui/material";
import {
    CopyIcon,
    EllipsisIcon,
    EyeOffIcon,
    LockIcon,
    LockOpenIcon,
    SlidersHorizontalIcon,
    Trash2Icon,
    WorkflowIcon,
    XIcon,
} from "lucide-react";
import { useState } from "react";
import { chartIcon, pointOf } from "./chartIcon";
import DataSourceChip from "./DataSourceChip";
import type { CardRuntime, ChartAction, ChartSummary, Point } from "./types";
import "./chartCard.css";

type Props = {
    chart: ChartSummary;
    runtime: CardRuntime;
    locked: boolean;
    fullscreen: boolean;
    /** left out where charts cannot be locked in place, as in a tiling */
    onToggleLock?: () => void;
    onToggleFullscreen: () => void;
    onOpenSettings: () => void;
    onHide: () => void;
};

export default function CardHeader({
    chart,
    runtime,
    locked,
    fullscreen,
    onToggleLock,
    onToggleFullscreen,
    onOpenSettings,
    onHide,
}: Props) {
    /** `derived`: whether the chart's data source is a table of the computed graph, as the menu opened */
    const [menu, setMenu] = useState<{ at: Point; actions: ChartAction[]; derived: boolean }>();
    const [duplicating, setDuplicating] = useState(false);
    const Icon = chartIcon(chart.type);
    const fullscreenLabel = fullscreen ? "Exit full screen" : "Full screen";
    const FullscreenToggleIcon = fullscreen ? FullscreenExitIcon : FullscreenIcon;
    const LockToggleIcon = locked ? LockOpenIcon : LockIcon;

    /** Closes the menu, then does something the menu offered. */
    const choose = (run: (at: Point) => void) => () => {
        const at = menu?.at ?? { x: 0, y: 0 };
        setMenu(undefined);
        run(at);
    };
    const duplicate = async () => {
        setDuplicating(true);
        await runtime.duplicateChart(chart.id);
        setDuplicating(false);
    };

    return (
        <header className="workspace-card-head">
            <Icon className="workspace-card-type" aria-hidden="true" />
            <h3 title={chart.description ? `${chart.title}\n${chart.description}` : chart.title}>{chart.title}</h3>
            <DataSourceChip dataSource={chart.dataSource} computed={runtime.computed} />
            {chart.filtering && (
                <button
                    type="button"
                    className="workspace-card-filter"
                    aria-label={`Remove the filter from ${chart.title}`}
                    title="Remove this chart's filter"
                    onClick={() => runtime.clearFilter(chart.id)}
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
                <button
                    type="button"
                    className="is-optional is-fullscreen"
                    aria-label={fullscreen ? fullscreenLabel : `${fullscreenLabel} ${chart.title}`}
                    title={fullscreen ? "Exit full screen (Esc)" : "Full screen (Esc to leave)"}
                    onClick={onToggleFullscreen}
                >
                    <FullscreenToggleIcon className="workspace-fullscreen-icon" aria-hidden="true" />
                </button>
                <button
                    type="button"
                    aria-label={`More actions for ${chart.title}`}
                    aria-haspopup="menu"
                    aria-expanded={!!menu}
                    title="More"
                    onClick={(e) =>
                        setMenu({
                            at: pointOf(e),
                            actions: runtime.chartActions(chart.id),
                            derived: !!runtime.computed?.isDerived(chart.dataSource),
                        })
                    }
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
                <MenuItem dense onClick={choose(onToggleFullscreen)}>
                    <ListItemIcon>
                        <FullscreenToggleIcon className="workspace-fullscreen-icon" />
                    </ListItemIcon>
                    {fullscreenLabel}
                </MenuItem>
                {onToggleLock && (
                    <MenuItem dense onClick={choose(onToggleLock)}>
                        <ListItemIcon>
                            <LockToggleIcon size={16} />
                        </ListItemIcon>
                        {locked ? "Unlock position" : "Lock position"}
                    </MenuItem>
                )}
                <MenuItem dense onClick={choose(onHide)}>
                    <ListItemIcon>
                        <EyeOffIcon size={16} />
                    </ListItemIcon>
                    Hide from view
                </MenuItem>
                {menu?.derived && (
                    <MenuItem
                        dense
                        onClick={choose(() => runtime.computed?.graphView.show({ table: chart.dataSource }))}
                    >
                        <ListItemIcon>
                            <WorkflowIcon size={16} />
                        </ListItemIcon>
                        Show in computed graph
                    </MenuItem>
                )}
                {!!menu?.actions.length && <Divider />}
                {menu?.actions.map((action) => (
                    <MenuItem dense key={action.id} disabled={action.disabled} onClick={choose((at) => action.run(at))}>
                        {action.label}
                    </MenuItem>
                ))}
                <Divider />
                <MenuItem dense onClick={choose(() => runtime.deleteChart(chart.id))} sx={{ color: "error.main" }}>
                    <ListItemIcon sx={{ color: "inherit" }}>
                        <Trash2Icon size={16} />
                    </ListItemIcon>
                    Delete chart
                </MenuItem>
            </Menu>
        </header>
    );
}
