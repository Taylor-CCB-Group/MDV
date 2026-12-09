import { autorun } from "mobx";
import { describe, expect, test } from "vitest";
import { createStore } from "./dimensionHarness";

/** `DataStore.columnVersion` and `filterGeneration`: what computed nodes key their inputs on. */
describe("DataStore data versions", () => {
    const store = () =>
        createStore(4, [
            { field: "a", datatype: "double", data: [1, 2, 3, 4] },
            { field: "b", datatype: "double", data: [5, 6, 7, 8] },
        ]);

    test("dataChanged bumps only the columns it names", () => {
        const ds = store();
        const [a, b] = [ds.columnVersion("a"), ds.columnVersion("b")];
        ds.dataChanged(["a"]);
        expect(ds.columnVersion("a")).toBeGreaterThan(a);
        expect(ds.columnVersion("b")).toBe(b);
    });

    test("removing a column bumps it, so a column re-added under its name is new data", () => {
        const ds = store();
        const a = ds.columnVersion("a");
        ds._removeVisibleColumn("a");
        expect(ds.columnVersion("a")).toBeGreaterThan(a);
    });

    test("adding a column bumps it: adding emits no event, so readers keyed on it see it this way", () => {
        const ds = store();
        const c = ds.columnVersion("c");
        ds.addColumn({ field: "c", name: "c", datatype: "double" }, undefined, false, false);
        expect(ds.columnVersion("c")).toBeGreaterThan(c);
    });

    test("filtered events bump the filter generation", () => {
        const ds = store();
        const g = ds.filterGeneration;
        ds.triggerFilter();
        expect(ds.filterGeneration).toBe(g + 1);
    });

    test("versions are observable", () => {
        const ds = store();
        const seen: number[] = [];
        const dispose = autorun(() => seen.push(ds.columnVersion("b")));
        ds.dataChanged(["b"]);
        ds.dataChanged(["a"]);
        dispose();
        expect(seen).toHaveLength(2);
    });
});
