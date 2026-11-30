/** PROTOTYPE — the app bar's menus. Saving waits for the persistence checkpoint, so there is no Save here. */
import { ListItemIcon, ListSubheader, Menu, MenuItem } from "@mui/material";
import { CheckIcon } from "lucide-react";
import { type MouseEvent, useState } from "react";
import type { Point } from "./LegacyChartAdapter";
import { pointOf } from "./WorkspaceCardHeader";

export type WorkspaceMenuItem = {
    label: string;
    disabled?: boolean;
    danger?: boolean;
    /** given only for an item that is on or off */
    checked?: boolean;
    run(at: Point): void;
};
export type WorkspaceMenu = { name: string; items: WorkspaceMenuItem[] };

export default function WorkspaceMenus({ menus }: { menus: readonly WorkspaceMenu[] }) {
    // the menus are looked up by name as they render, so an open one follows the workspace
    const [open, setOpen] = useState<{ name: string; anchor: HTMLElement; at: Point }>();
    const show = (name: string) => (e: MouseEvent<HTMLElement>) =>
        setOpen({ name, anchor: e.currentTarget, at: pointOf(e) });
    const all = open?.name === "Menu";
    const shown = menus.filter(({ name }) => all || name === open?.name);

    return (
        <nav className="workspace-menus" aria-label="Workspace menus">
            {[...menus.map(({ name }) => name), "Menu"].map((name) => (
                <button
                    type="button"
                    key={name}
                    className={name === "Menu" ? "is-all" : undefined}
                    aria-haspopup="menu"
                    aria-expanded={open?.name === name}
                    onClick={show(name)}
                >
                    {name}
                </button>
            ))}
            <Menu open={!!open} anchorEl={open?.anchor} onClose={() => setOpen(undefined)}>
                {shown.flatMap(({ name, items }) => [
                    all && (
                        <ListSubheader key={name} sx={{ lineHeight: "28px", backgroundColor: "transparent" }}>
                            {name}
                        </ListSubheader>
                    ),
                    ...items.map(({ label, disabled, danger, checked, run }) => (
                        <MenuItem
                            dense
                            key={`${name}:${label}`}
                            disabled={disabled}
                            role={checked === undefined ? "menuitem" : "menuitemcheckbox"}
                            aria-checked={checked}
                            sx={danger ? { color: "error.main" } : undefined}
                            onClick={() => {
                                const at = open?.at ?? { x: 0, y: 0 };
                                setOpen(undefined);
                                run(at);
                            }}
                        >
                            {checked !== undefined && <ListItemIcon>{checked && <CheckIcon size={16} />}</ListItemIcon>}
                            {label}
                        </MenuItem>
                    )),
                ])}
            </Menu>
        </nav>
    );
}
