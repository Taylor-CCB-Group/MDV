import { afterEach, describe, expect, test } from "vitest";
import { type ComputedNodeSpec, outputTable } from "@/computed/computedSpec";
import type { DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import type { ViewLike } from "@/computed/nodeReferences";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { createProjectComputed } from "@/computed/projectComputedApp";
import type { Cells } from "@/computed/ui/patchGridControls";
import { setPatchGridCells } from "@/computed/ui/patchGridLayer";

/**
 * Changing the cells a patch grid is laid over: its table is named after them while it still has
 * the name it was given, and nothing else names it.
 */

const host: DerivedDataSourceHost = {
    derivedDataStore: () => undefined,
    addDerivedDataSource: () => {},
    replaceDataStore: async () => {},
    removeDerivedDataSource: () => {},
};

const cells = (name: string): Cells => ({ name, x: `${name}_x`, y: `${name}_y`, regions: [] });

let computed: ProjectComputed | undefined;
afterEach(() => computed?.dispose());

function setup(name: string, ...others: ComputedNodeSpec[]) {
    computed = createProjectComputed(host);
    computed.runtime.addNode(patchGridNodeSpec({ id: "grid", name, cells: "imc", x: "imc_x", y: "imc_y", size: 200 }));
    for (const n of others) computed.runtime.addNode(n);
    return computed;
}

const noViews = { currentView: () => ({}), otherViews: async () => [] };
const viewsWith = (current: ViewLike, ...others: (ViewLike | undefined)[]) => ({
    currentView: () => current,
    otherViews: async () => others,
});

const tableOf = (c: ProjectComputed) => {
    const spec = c.runtime.spec("grid");
    return spec && outputTable(spec)?.name;
};

describe("a patch grid's cells changed", () => {
    test("its table takes the new cells' name, the node keeps its id and reads them", async () => {
        const c = setup("imc_patches");
        expect(await setPatchGridCells(c, "grid", cells("flim"), { views: noViews, exists: () => false })).toBe(
            "flim_patches",
        );
        expect(tableOf(c)).toBe("flim_patches");
        expect(c.isDerived("flim_patches")).toBe(true);
        expect(c.isDerived("imc_patches")).toBe(false);
        expect(c.runtime.spec("grid")?.inputs.x).toEqual({ kind: "column", datasource: "flim", field: "flim_x" });
    });

    test("a name made unique is the given name too, and the new one is made unique", async () => {
        const c = setup("imc_patches_2");
        const exists = (n: string) => n === "flim_patches";
        expect(await setPatchGridCells(c, "grid", cells("flim"), { views: noViews, exists })).toBe("flim_patches_2");
    });

    test("a name the user chose is kept", async () => {
        for (const name of ["tumour patches", "imc_patches_big", "imc_patches_2x", "flim_patches"]) {
            const c = setup(name);
            expect(await setPatchGridCells(c, "grid", cells("flim"), { views: noViews, exists: () => false })).toBe(
                name,
            );
            expect(c.runtime.spec("grid")?.inputs.x).toMatchObject({ datasource: "flim" });
            c.dispose();
        }
    });

    test("a table a view shows as a pane keeps its name: this view, another as saved, or one unread", async () => {
        const pane = { dataSources: { imc_patches: {} } };
        for (const views of [viewsWith(pane), viewsWith({}, pane), viewsWith({}, undefined)]) {
            const c = setup("imc_patches");
            expect(await setPatchGridCells(c, "grid", cells("flim"), { views, exists: () => false })).toBe(
                "imc_patches",
            );
            expect(c.runtime.spec("grid")?.inputs.x).toMatchObject({ datasource: "flim" });
            c.dispose();
        }
    });

    test("a table another node writes or names keeps its name", async () => {
        const stats: ComputedNodeSpec = {
            id: "stats",
            op: "zonalStats",
            opVersion: 1,
            inputs: { patches: { kind: "node", node: "grid" } },
            params: {},
            output: { kind: "datasource", name: "imc_patches", key: "patch_id", columns: [] },
        };
        const reader: ComputedNodeSpec = {
            id: "reader",
            op: "crossPcf",
            opVersion: 1,
            inputs: {
                grid: { kind: "node", node: "grid" },
                rows: { kind: "rows", datasource: "imc_patches", rows: "filtered" },
            },
            params: {},
            output: { kind: "value", type: "pcf" },
        };
        for (const other of [stats, reader]) {
            const c = setup("imc_patches", other);
            expect(await setPatchGridCells(c, "grid", cells("flim"), { views: noViews, exists: () => false })).toBe(
                "imc_patches",
            );
            c.dispose();
        }
    });

    test("a node read only through its edges is renamed: the edge names the node, not the table", async () => {
        const reader: ComputedNodeSpec = {
            id: "reader",
            op: "crossPcf",
            opVersion: 1,
            inputs: { grid: { kind: "node", node: "grid" } },
            params: {},
            output: { kind: "value", type: "pcf" },
        };
        const c = setup("imc_patches", reader);
        expect(await setPatchGridCells(c, "grid", cells("flim"), { views: noViews, exists: () => false })).toBe(
            "flim_patches",
        );
    });
});
