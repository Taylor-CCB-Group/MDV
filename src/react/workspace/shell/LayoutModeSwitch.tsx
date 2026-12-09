/** The view's layout mode: a grid, or tiles that fill the canvas. */
import { Columns2Icon, LayoutGridIcon, type LucideIcon } from "lucide-react";
import type { LayoutMode } from "../WorkspaceSession";
import "./shell.css";

const MODES: { mode: LayoutMode; label: string; title: string; icon: LucideIcon }[] = [
    { mode: "grid", label: "Grid", title: "Lay the view out on a grid", icon: LayoutGridIcon },
    { mode: "tiling", label: "Tiling", title: "Tile the view's charts to fill the canvas", icon: Columns2Icon },
];

export default function LayoutModeSwitch({
    mode: current,
    disabled,
    onChange,
}: {
    mode: LayoutMode;
    disabled: boolean;
    onChange: (mode: LayoutMode) => void;
}) {
    return (
        <fieldset className="workspace-mode-switch" aria-label="Layout">
            {MODES.map(({ mode, label, title, icon: Icon }) => (
                <button
                    key={mode}
                    type="button"
                    aria-pressed={current === mode}
                    title={title}
                    disabled={disabled}
                    onClick={() => onChange(mode)}
                >
                    <Icon aria-hidden="true" />
                    <span>{label}</span>
                </button>
            ))}
        </fieldset>
    );
}
