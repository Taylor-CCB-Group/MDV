/** PROTOTYPE — the app bar's menus: each a list of groups of items, with an icon, and a shortcut or note where there is one. */
import { Divider, ListSubheader, Menu, MenuItem } from "@mui/material";
import { CheckIcon, type LucideIcon, MenuIcon } from "lucide-react";
import { type MouseEvent, useCallback, useRef, useState } from "react";
import { pointOf } from "@/react/chartCard/chartIcon";
import type { Point } from "@/react/chartCard/types";
import "./shell.css";

export type AppMenuItem = {
    label: string;
    icon?: LucideIcon;
    /** a key that does the same, shown at the end of the item */
    shortcut?: string;
    /** a short line under the label, for what the label alone does not make plain */
    note?: string;
    disabled?: boolean;
    danger?: boolean;
    /** given only for an item that is on or off */
    checked?: boolean;
    run(at: Point): void;
    /** the name quick search lists it under, if not its label: items that share one are listed once */
    searchLabel?: string;
};
/** A menu's items, in groups set apart by a line. */
export type AppMenu = { name: string; groups: AppMenuItem[][] };

export default function AppMenus({ menus }: { menus: readonly AppMenu[] }) {
    // the menus are looked up by name as they render, so an open one follows the workspace
    const [open, setOpen] = useState<{ name: string; anchor: HTMLElement; at: Point }>();
    const navRef = useRef<HTMLElement>(null);
    // inside the workspace, so the menu has its colours; the same one throughout, or a closing menu is left behind
    const container = useCallback(() => navRef.current?.closest<HTMLElement>(".lab-root") ?? document.body, []);
    const show = (name: string) => (e: MouseEvent<HTMLElement>) =>
        setOpen({ name, anchor: e.currentTarget, at: pointOf(e) });
    const all = open?.name === "Menu";
    // on a narrow window one Menu button shows every menu, each under its name
    const shown = menus.filter(({ name }) => all || name === open?.name);
    const groups = shown.flatMap(({ name, groups }) =>
        groups
            .filter((items) => items.length > 0)
            .map((items, i) => ({ key: `${name}:${i}`, heading: all && i === 0 ? name : undefined, items })),
    );

    return (
        <nav ref={navRef} className="workspace-menus" aria-label="Workspace menus">
            {[...menus.map(({ name }) => name), "Menu"].map((name) => (
                <button
                    type="button"
                    key={name}
                    className={name === "Menu" ? "is-all" : undefined}
                    aria-haspopup="menu"
                    aria-expanded={open?.name === name}
                    aria-label={name === "Menu" ? "Menus" : undefined}
                    title={name === "Menu" ? "Menus" : undefined}
                    onClick={show(name)}
                >
                    {name === "Menu" ? <MenuIcon aria-hidden="true" /> : name}
                </button>
            ))}
            <Menu
                open={!!open}
                anchorEl={open?.anchor}
                container={container}
                onClose={() => setOpen(undefined)}
                slotProps={{ paper: { className: "workspace-menu-paper" } }}
            >
                {groups.flatMap(({ key, heading, items }, g) => [
                    g > 0 && <Divider key={`${key}:sep`} className="workspace-menu-sep" />,
                    heading && (
                        <ListSubheader key={`${key}:heading`} className="workspace-menu-heading">
                            {heading}
                        </ListSubheader>
                    ),
                    ...items.map(({ label, icon: Icon, shortcut, note, disabled, danger, checked, run }) => (
                        <MenuItem
                            key={`${key}:${label}`}
                            className={`workspace-menu-item${danger ? " is-danger" : ""}`}
                            disabled={disabled}
                            role={checked === undefined ? "menuitem" : "menuitemcheckbox"}
                            aria-checked={checked}
                            onClick={() => {
                                const at = open?.at ?? { x: 0, y: 0 };
                                setOpen(undefined);
                                run(at);
                            }}
                        >
                            <span className="workspace-menu-icon" aria-hidden="true">
                                {checked !== undefined ? checked && <CheckIcon /> : Icon && <Icon />}
                            </span>
                            <span className="workspace-menu-label">
                                {label}
                                {note && <small>{note}</small>}
                            </span>
                            {shortcut && <kbd className="workspace-menu-shortcut">{shortcut}</kbd>}
                        </MenuItem>
                    )),
                ])}
            </Menu>
        </nav>
    );
}
