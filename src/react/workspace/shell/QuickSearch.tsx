/** PROTOTYPE — quick search (⌘K or Ctrl+K): find an item of the app bar's menus by name, and run it. */
import { Dialog } from "@mui/material";
import { SearchIcon } from "lucide-react";
import { type KeyboardEvent, useEffect, useId, useMemo, useRef, useState } from "react";
import type { Point } from "@/react/chartCard/types";
import type { AppMenu } from "./AppMenus";
import "./shell.css";

export type SearchAction = {
    label: string;
    /** the menu it is in: shown at the end of the row, and searched */
    group: string;
    /** other words it is found by: "add chart" finds Insert's "Chart…" */
    keywords?: string;
    run(at: Point): void;
};

/** other words a menu's items are found by */
const MENU_KEYWORDS: Record<string, string> = {
    View: "show",
    Insert: "add new create",
    Data: "clear",
};

/** What an item acts on, from its name: a chart, then the view, then the rest. Listed in that order. */
function topic(label: string): number {
    if (/\bchart\b/i.test(label)) return 0;
    if (/\b(view|layout|tile)\b/i.test(label)) return 1;
    return 2;
}

/**
 * Every menu item that can be run now: those about a chart, then the view, then the rest, each
 * starting with what Insert adds and otherwise in menu order. Items sharing a search label are listed
 * once, and run the first of them.
 */
export function menuActions(menus: readonly AppMenu[]): SearchAction[] {
    const seen = new Set<string>();
    const actions = menus.flatMap(({ name, groups }) =>
        groups.flat().flatMap(({ label: menuLabel, searchLabel, note, disabled, run }) => {
            const label = searchLabel ?? menuLabel;
            if (disabled || seen.has(label)) return [];
            seen.add(label);
            return [{ label, group: name, keywords: `${MENU_KEYWORDS[name] ?? ""} ${note ?? ""}`, run }];
        }),
    );
    const rank = ({ label, group }: SearchAction) => topic(label) * 2 + (group === "Insert" ? 0 : 1);
    // a stable sort, so items alike keep their menu order
    return actions.sort((a, b) => rank(a) - rank(b));
}

/** The actions every word of `query` is found in: in the label, the group or the keywords. */
export function matchActions(actions: readonly SearchAction[], query: string): SearchAction[] {
    const words = query.toLowerCase().split(/\s+/).filter(Boolean);
    if (words.length === 0) return [...actions];
    const scored = actions.flatMap((action) => {
        const label = action.label.toLowerCase();
        const text = `${label} ${action.group} ${action.keywords ?? ""}`.toLowerCase();
        if (!words.every((word) => text.includes(word))) return [];
        const inLabel = words.filter((word) => label.includes(word)).length;
        return [{ action, all: inLabel === words.length, inLabel, prefix: label.startsWith(words[0]) }];
    });
    // actions whose label has every word come first; then those with more of them in the label; then, among
    // those alike, a label that starts with the first word. A stable sort keeps the rest in menu order
    return scored
        .sort((a, b) => Number(b.all) - Number(a.all) || b.inLabel - a.inLabel || Number(b.prefix) - Number(a.prefix))
        .map(({ action }) => action);
}

const isMac = () => /Mac|iPhone|iPad/.test(navigator.platform);

/** The app bar's search button, and the search it opens. ⌘K or Ctrl+K opens and closes it from anywhere. */
export default function QuickSearch({ menus }: { menus: readonly AppMenu[] }) {
    const [open, setOpen] = useState(false);
    const buttonRef = useRef<HTMLButtonElement>(null);
    // inside the workspace, so the search has its colours, as the menus do
    const container = () => buttonRef.current?.closest<HTMLElement>(".lab-root") ?? document.body;

    useEffect(() => {
        const onKey = (e: globalThis.KeyboardEvent) => {
            if (!(e.metaKey || e.ctrlKey) || e.altKey || e.shiftKey || e.key.toLowerCase() !== "k") return;
            e.preventDefault();
            setOpen((wasOpen) => !wasOpen);
        };
        window.addEventListener("keydown", onKey, { capture: true });
        return () => window.removeEventListener("keydown", onKey, { capture: true });
    }, []);

    // where an item that places something at the pointer puts it: under the search button
    const at = (): Point => {
        const rect = buttonRef.current?.getBoundingClientRect();
        return rect ? { x: rect.left + rect.width / 2, y: rect.bottom } : { x: 0, y: 0 };
    };
    const shortcut = isMac() ? "⌘K" : "Ctrl+K";
    return (
        <>
            <button
                ref={buttonRef}
                type="button"
                className="workspace-search-button"
                aria-haspopup="dialog"
                aria-expanded={open}
                title={`Search actions (${shortcut})`}
                onClick={() => setOpen(true)}
            >
                <SearchIcon className="workspace-search-icon" aria-hidden="true" />
                <span className="workspace-search-label">Search actions</span>
                <kbd>{shortcut}</kbd>
            </button>
            <Dialog
                open={open}
                onClose={() => setOpen(false)}
                container={container}
                // the search field takes focus itself: the dialog's own would move it to the dialog's frame
                disableAutoFocus
                // the paper is the element with role="dialog", so it carries the name
                PaperProps={{ className: "workspace-search-paper", "aria-label": "Search actions" }}
            >
                {open && (
                    <SearchPanel
                        actions={menuActions(menus)}
                        onRun={(action) => {
                            setOpen(false);
                            action.run(at());
                        }}
                    />
                )}
            </Dialog>
        </>
    );
}

function SearchPanel({ actions, onRun }: { actions: readonly SearchAction[]; onRun: (action: SearchAction) => void }) {
    const [query, setQuery] = useState("");
    const [active, setActive] = useState(0);
    const listId = useId();
    const inputRef = useRef<HTMLInputElement>(null);
    const shown = useMemo(() => matchActions(actions, query), [actions, query]);
    const current = Math.min(active, shown.length - 1);

    // the search is opened to type into
    useEffect(() => inputRef.current?.focus(), []);
    // the picked action stays in view as the arrow keys move through the list
    useEffect(() => {
        document.getElementById(`${listId}-${current}`)?.scrollIntoView({ block: "nearest" });
    }, [listId, current]);

    const onKeyDown = (e: KeyboardEvent<HTMLInputElement>) => {
        // keys that compose text (an input method's Enter confirms a character) are the input's, not the list's;
        // Safari reports the confirming Enter only by its key code
        if (e.nativeEvent.isComposing || e.keyCode === 229) return;
        if (e.key === "ArrowDown" || e.key === "ArrowUp") {
            e.preventDefault();
            if (shown.length === 0) return;
            const step = e.key === "ArrowDown" ? 1 : -1;
            setActive((current + step + shown.length) % shown.length);
        } else if (e.key === "Enter" && shown[current]) {
            e.preventDefault();
            onRun(shown[current]);
        }
    };

    return (
        <div className="workspace-search">
            <div className="workspace-search-field">
                <SearchIcon className="workspace-search-icon" aria-hidden="true" />
                <input
                    ref={inputRef}
                    role="combobox"
                    aria-expanded="true"
                    aria-controls={listId}
                    aria-activedescendant={shown[current] ? `${listId}-${current}` : undefined}
                    aria-label="Search actions"
                    placeholder="Search actions"
                    value={query}
                    onChange={(e) => {
                        setQuery(e.target.value);
                        setActive(0);
                    }}
                    onKeyDown={onKeyDown}
                />
            </div>
            <div id={listId} role="listbox" aria-label="Actions" className="workspace-search-list">
                {shown.length === 0 && <p className="workspace-search-empty">No actions match “{query}”</p>}
                {shown.map((action, i) => (
                    <div
                        key={`${action.group}:${action.label}`}
                        id={`${listId}-${i}`}
                        role="option"
                        tabIndex={-1}
                        aria-selected={i === current}
                        className="workspace-search-item"
                        onMouseMove={() => i !== current && setActive(i)}
                        onClick={() => onRun(action)}
                    >
                        <span className="workspace-search-item-label">{action.label}</span>
                        <span className="workspace-search-group">{action.group}</span>
                    </div>
                ))}
            </div>
        </div>
    );
}
