/** PROTOTYPE — the app bar's menus. Saving waits for the persistence checkpoint, so there is no Save here. */
import { ListItemIcon, ListSubheader, Menu, MenuItem } from "@mui/material";
import { CheckIcon } from "lucide-react";
import { type MouseEvent, useState } from "react";
import { pointOf } from "@/react/chartCard/chartIcon";
import type { Point } from "@/react/chartCard/types";
import "./shell.css";

export type AppMenuItem = {
    label: string;
    disabled?: boolean;
    danger?: boolean;
    /** given only for an item that is on or off */
    checked?: boolean;
    run(at: Point): void;
};
export type AppMenu = { name: string; items: AppMenuItem[] };

export default function AppMenus({ menus }: { menus: readonly AppMenu[] }) {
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
                            sx={{
                                fontSize: 14.5,
                                "&:not(:last-of-type)": { borderBottom: 1, borderColor: "divider" },
                                ...(danger && { color: "error.main" }),
                            }}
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
