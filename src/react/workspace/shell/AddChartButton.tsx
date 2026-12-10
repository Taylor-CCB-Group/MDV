/** The toolbar's Add chart button: straight to the dialog with one data source, or a choice of them. */
import { Menu, MenuItem } from "@mui/material";
import { PlusIcon } from "lucide-react";
import { useState } from "react";
import type { WorkspaceRuntime } from "../types";

export default function AddChartButton({
    runtime,
    disabled,
}: {
    runtime: Pick<WorkspaceRuntime, "chartSources" | "openAddChart">;
    disabled?: boolean;
}) {
    const [anchor, setAnchor] = useState<HTMLElement>();
    const sources = runtime.chartSources();
    return (
        <>
            <button
                type="button"
                className="workspace-primary-button"
                aria-label="Add chart"
                title="Add chart"
                disabled={disabled || !sources.length}
                aria-haspopup={sources.length > 1 ? "menu" : undefined}
                aria-expanded={sources.length > 1 ? !!anchor : undefined}
                onClick={(e) =>
                    sources.length > 1 ? setAnchor(e.currentTarget) : runtime.openAddChart(sources[0].name)
                }
            >
                <PlusIcon size={15} aria-hidden />
                <span>Add chart</span>
            </button>
            <Menu open={!!anchor} anchorEl={anchor} onClose={() => setAnchor(undefined)}>
                {sources.map(({ name, label }) => (
                    <MenuItem
                        dense
                        key={name}
                        onClick={() => {
                            setAnchor(undefined);
                            runtime.openAddChart(name);
                        }}
                    >
                        From {label}
                    </MenuItem>
                ))}
            </Menu>
        </>
    );
}
