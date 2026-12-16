import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import { SaveIcon } from "lucide-react";
import { afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import type { AppMenu } from "@/react/workspace/shell/AppMenus";
import QuickSearch, { matchActions, menuActions } from "@/react/workspace/shell/QuickSearch";

afterEach(cleanup);
// jsdom lays nothing out, so it has no scrollIntoView: the search scrolls the picked item into view
beforeAll(() => {
    Element.prototype.scrollIntoView = vi.fn();
});

function menus() {
    const run = {
        save: vi.fn(),
        deleteView: vi.fn(),
        duplicate: vi.fn(),
        deleteChart: vi.fn(),
        theme: vi.fn(),
        addChart: vi.fn(),
        addGenesChart: vi.fn(),
        newView: vi.fn(),
        reset: vi.fn(),
    };
    const list: AppMenu[] = [
        {
            name: "File",
            groups: [
                [
                    { label: "Save view", icon: SaveIcon, shortcut: "⌘S", run: run.save },
                    { label: "Delete view…", danger: true, run: run.deleteView },
                ],
            ],
        },
        {
            name: "Edit",
            groups: [
                [
                    { label: "Duplicate chart", disabled: true, run: run.duplicate },
                    { label: "Delete chart", danger: true, run: run.deleteChart },
                ],
            ],
        },
        { name: "View", groups: [[{ label: "Dark theme", checked: false, run: run.theme }]] },
        {
            name: "Insert",
            groups: [
                [
                    { label: "Chart from cells…", searchLabel: "Add chart", run: run.addChart },
                    { label: "Chart from genes…", searchLabel: "Add chart", run: run.addGenesChart },
                ],
                [{ label: "New view…", run: run.newView }],
            ],
        },
        { name: "Data", groups: [[{ label: "Reset all filters", run: run.reset }]] },
    ];
    return { list, run };
}

const labels = (query: string) => matchActions(menuActions(menus().list), query).map(({ label }) => label);

describe("finding menu items", () => {
    test("lists the chart's items, then the view's, then the rest, each starting with Insert's", () => {
        expect(labels("")).toEqual([
            "Add chart",
            "Delete chart",
            "New view…",
            "Save view",
            "Delete view…",
            "Dark theme",
            "Reset all filters",
        ]);
    });

    test("lists items that share a search label once, running the first", () => {
        const { list, run } = menus();
        const addChart = menuActions(list).filter(({ label }) => label === "Add chart");
        expect(addChart).toHaveLength(1);
        addChart[0].run({ x: 0, y: 0 });
        expect(run.addChart).toHaveBeenCalledTimes(1);
        expect(run.addGenesChart).not.toHaveBeenCalled();
    });

    test("leaves out disabled items", () => {
        expect(labels("duplicate")).toEqual([]);
    });

    test("needs every word, in any order and case", () => {
        expect(labels("VIEW delete")).toEqual(["Delete view…"]);
    });

    test("finds an item by its menu's name and other words for it: add view finds Insert's New view…", () => {
        expect(labels("add chart")).toEqual(["Add chart"]);
        expect(labels("add view")).toEqual(["New view…"]);
        expect(labels("insert")).toEqual(["Add chart", "New view…"]);
        expect(labels("clear")).toEqual(["Reset all filters"]);
    });

    test("puts items whose label has the words before those found through their menu", () => {
        // "view" is in three labels, and is the View menu's name
        expect(labels("view")).toEqual(["New view…", "Save view", "Delete view…", "Dark theme"]);
    });
});

test("ranks a label with every word before one with fewer, even when that one starts with the first word", () => {
    const run = vi.fn();
    const list: AppMenu[] = [
        { name: "Insert", groups: [[{ label: "Chart from cells…", run }]] },
        { name: "Edit", groups: [[{ label: "Quick add chart", run }]] },
    ];
    // "Chart from cells…" starts with "chart" and is found by Insert's "add"; "Quick add chart" has both words
    expect(matchActions(menuActions(list), "chart add").map(({ label }) => label)).toEqual([
        "Quick add chart",
        "Chart from cells…",
    ]);
    // between labels that both have every word, the one that starts with the first comes first
    const alike: AppMenu[] = [
        {
            name: "Edit",
            groups: [
                [
                    { label: "Duplicate chart", run },
                    { label: "Chart duplicate", run },
                ],
            ],
        },
    ];
    expect(matchActions(menuActions(alike), "chart").map(({ label }) => label)).toEqual([
        "Chart duplicate",
        "Duplicate chart",
    ]);
});

describe("the quick search", () => {
    test("is a dialog named Search actions", () => {
        render(<QuickSearch menus={menus().list} />);
        fireEvent.keyDown(window, { key: "k", metaKey: true });
        expect(screen.queryByRole("dialog", { name: "Search actions" })).not.toBeNull();
    });

    test("leaves Enter and the arrows to an input method while it composes", () => {
        const { list, run } = menus();
        render(<QuickSearch menus={list} />);
        fireEvent.keyDown(window, { key: "k", metaKey: true });
        const input = screen.getByRole("combobox");
        fireEvent.keyDown(input, { key: "ArrowDown", isComposing: true });
        fireEvent.keyDown(input, { key: "Enter", isComposing: true });
        fireEvent.keyDown(input, { key: "Enter", keyCode: 229 });
        expect(run.addChart).not.toHaveBeenCalled();
        expect(screen.getAllByRole("option")[0].getAttribute("aria-selected")).toBe("true");
        fireEvent.keyDown(input, { key: "Enter" });
        expect(run.addChart).toHaveBeenCalledTimes(1);
    });

    test("opens with ⌘K, filters as you type, and runs the item picked with Enter", () => {
        const { list, run } = menus();
        render(<QuickSearch menus={list} />);
        fireEvent.keyDown(window, { key: "k", metaKey: true });
        const input = screen.getByRole("combobox", { name: "Search actions" });
        fireEvent.change(input, { target: { value: "view" } });
        fireEvent.keyDown(input, { key: "ArrowDown" });
        expect(screen.getAllByRole("option")[1].getAttribute("aria-selected")).toBe("true");
        fireEvent.keyDown(input, { key: "Enter" });
        expect(run.save).toHaveBeenCalledTimes(1);
        expect(run.newView).not.toHaveBeenCalled();
        expect(screen.queryByRole("combobox")).toBeNull();
    });

    test("shows each item's name and menu only: no icons, shortcuts or danger colour", () => {
        render(<QuickSearch menus={menus().list} />);
        fireEvent.keyDown(window, { key: "k", metaKey: true });
        const save = screen.getByRole("option", { name: /Save view/ });
        expect(save.textContent).toBe("Save viewFile");
        expect(save.querySelector("svg")).toBeNull();
        expect(screen.getByRole("option", { name: /Delete view/ }).className).toBe("workspace-search-item");
    });

    test("opens from its button, with Ctrl+K too, and runs a clicked item", () => {
        const { list, run } = menus();
        render(<QuickSearch menus={list} />);
        fireEvent.click(screen.getByRole("button", { name: /Search actions/ }));
        fireEvent.click(screen.getByRole("option", { name: /Add chart/ }));
        expect(run.addChart).toHaveBeenCalledTimes(1);
        fireEvent.keyDown(window, { key: "k", ctrlKey: true });
        expect(screen.queryByRole("combobox")).not.toBeNull();
    });

    test("says when nothing matches", () => {
        render(<QuickSearch menus={menus().list} />);
        fireEvent.keyDown(window, { key: "k", metaKey: true });
        fireEvent.change(screen.getByRole("combobox"), { target: { value: "zebra" } });
        expect(screen.queryAllByRole("option")).toHaveLength(0);
        expect(screen.queryByText(/No actions match/)).not.toBeNull();
    });
});
