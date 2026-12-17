import { observable } from "mobx";
import { afterEach, describe, expect, test, vi } from "vitest";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedNodeSpec,
    computedFieldName,
    outputTable,
} from "@/computed/computedSpec";
import { forkComputedLayers, forkComputedView } from "@/computed/forkNodes";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { distinctRandom } from "./distinctRandom";

afterEach(() => {
    vi.restoreAllMocks();
});

import { addZonalChannel, screenNodeFor, screenNodeSpec, zonalNodesFor } from "@/computed/ui/patchStats";

/** Duplicating a chart gives its computed layers their own nodes: the copy is edited on its own. */

const env: InputEnv = {
    dataStore: () => {
        throw new Error("not used");
    },
    domainEnv: () => {
        throw new Error("not used");
    },
    loadColumn: async () => {
        throw new Error("not used");
    },
    resolveFrame: async () => {
        throw new Error("not used");
    },
};

const grid = (id: string, name: string) =>
    patchGridNodeSpec({
        id,
        name,
        cells: "cells",
        x: "x",
        y: "y",
        partition: { kind: "samples", datasource: "cells" },
        size: 300,
    });

/** A grid as the layer dialog makes it, with an image's statistics and a screen over them. */
function setup(extra: ComputedNodeSpec[] = []) {
    const runtime = new ComputedGraphRuntime(env);
    runtime.load({
        schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
        nodes: [grid("cells_patches_grid", "cells_patches"), ...extra],
    });
    for (const channel of ["Collagen I", "Ki-67"]) {
        addZonalChannel(runtime, "cells_patches_grid", { region: "R", element: "imc", channel });
    }
    const { spec } = screenNodeSpec(
        runtime,
        "cells_patches_grid",
        { anchor: "imc_collagen_i_median", features: ["imc_ki_67_median"], filtered: true, permutations: 9 },
        () => false,
    );
    runtime.addNode(spec);
    return runtime;
}

const layer = (node: string, props: Record<string, unknown> = {}) => ({
    kind: "host",
    id: `computed:${node}`,
    visible: true,
    source: { hostLayerId: `computed:${node}` },
    props,
});

/** A spatial chart's config with these layers, its grid made from the first one's fill. */
const chart = (...layers: ReturnType<typeof layer>[]) => ({
    id: "copy",
    type: "SpatialDataMdvRegionReact",
    param: ["x", "y"],
    renderStack: { entries: [{ kind: "group", id: "g", visible: true, children: layers, props: {} }] },
    grid: { by: "layer_fill", layer: layers[0]?.id, split: "columns" },
});

const none = () => false;

/** A fork's table: its readable base, then a random part (`freshName`). */
const FORK_TABLE = /^cells_patches-\d[a-z0-9]{4}$/;

/** The table of the grid fork among `added`, checked to be fresh. */
function forkTable(added: string[]): string {
    const t = added[0]?.replace(/_grid$/, "") ?? "";
    expect(t).toMatch(FORK_TABLE);
    return t;
}

describe("forking a duplicated chart's computed layers", () => {
    test("the copy draws its own grid, with its own statistics and screen, in a table of its own", () => {
        const runtime = setup();
        const before = runtime.toJSON().nodes;
        const config = chart(layer("cells_patches_grid", { colorBy: "imc_ki_67_median", opacity: 0.5 }));

        const { config: copy, added } = forkComputedLayers(runtime, config, none);

        const t = forkTable(added);
        expect(added).toEqual([`${t}_grid`, `${t}_grid_imc_stats`, `${t}_screen_node`]);
        // what was there is as it was
        expect(runtime.toJSON().nodes.slice(0, before.length)).toEqual(before);
        const fork = runtime.spec(`${t}_grid`);
        expect(fork && outputTable(fork)?.name).toBe(t);
        if (fork?.output.kind === "element") expect(fork.output.name).toBe(t);
        expect(fork?.params).toEqual(runtime.spec("cells_patches_grid")?.params);
        // the statistics summarise the new grid's patches, into its table
        const [stats] = zonalNodesFor(runtime, `${t}_grid`);
        expect(stats?.id).toBe(`${t}_grid_imc_stats`);
        expect(stats && outputTable(stats)?.name).toBe(t);
        expect(stats?.params).toEqual(runtime.spec("cells_patches_grid_imc_stats")?.params);
        // the screen reads them, and follows the new table's filter
        const screen = screenNodeFor(runtime, `${t}_grid`);
        expect(screen?.id).toBe(`${t}_screen_node`);
        expect(screen && outputTable(screen)?.name).toBe(`${t}_screen`);
        expect(screen?.inputs.table).toEqual({ kind: "node", node: `${t}_grid_imc_stats` });
        expect(screen?.inputs.rows).toEqual({ kind: "rows", datasource: t, rows: "filtered" });
        expect(runtime.derived.get(t)?.nodes).toEqual([`${t}_grid`, `${t}_grid_imc_stats`]);

        // the copy's layer, and its grid, name the new node; how it is drawn is kept
        const entry = copy.renderStack.entries[0].children[0];
        expect(entry.id).toBe(`computed:${t}_grid`);
        expect(entry.source.hostLayerId).toBe(`computed:${t}_grid`);
        expect(entry.props).toEqual({ colorBy: "imc_ki_67_median", opacity: 0.5 });
        expect(copy.grid.layer).toBe(`computed:${t}_grid`);
        // the config given is not changed
        expect(config.renderStack.entries[0].children[0].id).toBe("computed:cells_patches_grid");
    });

    test("editing the copy's grid leaves the original's", () => {
        const runtime = setup();
        const t = forkTable(forkComputedLayers(runtime, chart(layer("cells_patches_grid")), none).added);
        runtime.setParams(`${t}_grid`, { size: 100 });
        expect(runtime.spec("cells_patches_grid")?.params.size).toBe(300);
        expect(runtime.spec(`${t}_grid`)?.params.size).toBe(100);
    });

    test("a copy of a copy is named after the cells again, not after the copy", () => {
        const runtime = setup();
        const once = forkComputedLayers(runtime, chart(layer("cells_patches_grid")), none);
        const twice = forkComputedLayers(runtime, once.config, none);
        const t = forkTable(twice.added);
        expect(t).not.toBe(forkTable(once.added));
        expect(twice.config.renderStack.entries[0].children[0].id).toBe(`computed:${t}_grid`);
    });

    test("two copies of one chart, as two browsers would make them, share no node or table", () => {
        distinctRandom();
        const a = setup();
        const b = setup();
        const forkA = forkComputedLayers(a, chart(layer("cells_patches_grid")), none).added;
        const forkB = forkComputedLayers(b, chart(layer("cells_patches_grid")), none).added;
        expect(forkTable(forkA)).not.toBe(forkTable(forkB));
        expect(forkA.filter((id) => forkB.includes(id))).toEqual([]);
    });

    test("a name another datasource has is not taken", () => {
        const runtime = setup();
        const refused: string[] = [];
        const { added } = forkComputedLayers(runtime, chart(layer("cells_patches_grid")), (n) => {
            if (refused.length) return false;
            refused.push(n);
            return true;
        });
        expect(refused[0]).toMatch(FORK_TABLE);
        expect(forkTable(added)).not.toBe(refused[0]);
    });

    test("two layers drawing one node in the chart draw one fork of it", () => {
        const runtime = setup();
        const config = chart(layer("cells_patches_grid"), { ...layer("cells_patches_grid"), id: "second" });
        const { config: copy, added } = forkComputedLayers(runtime, config, none);
        expect(added).toHaveLength(3);
        const t = forkTable(added);
        const [a, b] = copy.renderStack.entries[0].children;
        expect(a.source.hostLayerId).toBe(`computed:${t}_grid`);
        expect(b.source.hostLayerId).toBe(`computed:${t}_grid`);
    });

    test("only what the chart draws is forked: other grids, computed fields and missing nodes are left", () => {
        const runtime = setup([grid("other_grid", "other_patches")]);
        const count = runtime.toJSON().nodes.length;
        const field = computedFieldName("cells_patches_grid", "n_cells");
        const config = { ...chart(layer("missing")), color_by: field };
        const { config: copy, added } = forkComputedLayers(runtime, config, none);
        expect(added).toEqual([]);
        expect(runtime.toJSON().nodes).toHaveLength(count);
        expect(copy).toEqual(config);
    });
});

/** A view with the chart, a pane of `cells` holding it, and panes of `tables` with a table chart each. */
const view = (
    charts: object[],
    tables: string[] = [],
): { name: string; dataSources: Record<string, object>; initialCharts: Record<string, object[]>; links: [] } => ({
    name: "clone",
    dataSources: {
        cells: { layout: "absolute" },
        ...Object.fromEntries(tables.map((t) => [t, { layout: "gridstack" }])),
    },
    initialCharts: {
        cells: charts,
        ...Object.fromEntries(
            tables.map((t) => [t, [{ id: `table_${t}`, type: "table_chart", title: t, param: ["rho"] }]]),
        ),
    },
    links: [],
});

describe("forking a cloned view's computed nodes", () => {
    test("the clone's layers draw forks, and its panes show the forks' tables, in the same order", () => {
        const runtime = setup();
        const original = view([chart(layer("cells_patches_grid"))], ["cells_patches_screen"]);
        const { view: clone, added } = forkComputedView(runtime, original, none);
        const t = forkTable(added);
        expect(added).toEqual([`${t}_grid`, `${t}_grid_imc_stats`, `${t}_screen_node`]);
        expect(Object.keys(clone.dataSources)).toEqual(["cells", `${t}_screen`]);
        expect(Object.keys(clone.initialCharts)).toEqual(["cells", `${t}_screen`]);
        expect(clone.dataSources[`${t}_screen`]).toEqual({ layout: "gridstack" });
        // a chart titled after its pane's table is titled after the fork's
        expect(clone.initialCharts[`${t}_screen`]).toEqual([
            { id: "table_cells_patches_screen", type: "table_chart", title: `${t}_screen`, param: ["rho"] },
        ]);
        expect(JSON.stringify(clone.initialCharts.cells)).toContain(`"computed:${t}_grid"`);
        expect(JSON.stringify(clone.initialCharts.cells)).not.toContain('"computed:cells_patches_grid"');
        // the view given is not changed
        expect(Object.keys(original.dataSources)).toEqual(["cells", "cells_patches_screen"]);
    });

    test("a view as the app holds it, with observable configs, is copied as it would be saved", () => {
        const runtime = setup();
        const count = runtime.toJSON().nodes.length;
        const live = observable(view([chart(layer("cells_patches_grid"))], ["cells_patches_screen"]));
        const { view: clone, added } = forkComputedView(runtime, live, none);
        expect(added).toHaveLength(3);
        const t = forkTable(added);
        expect(runtime.toJSON().nodes).toHaveLength(count + 3);
        expect(Object.keys(clone.dataSources)).toEqual(["cells", `${t}_screen`]);
        expect(JSON.stringify(clone.initialCharts.cells)).toContain(`"computed:${t}_grid"`);
        expect(Object.keys(live.dataSources)).toEqual(["cells", "cells_patches_screen"]);
    });

    test("a pane of a patch table with no layer drawing it forks its grid too", () => {
        const runtime = setup();
        const { view: clone, added } = forkComputedView(runtime, view([], ["cells_patches"]), none);
        const t = forkTable(added);
        expect(Object.keys(clone.dataSources)).toEqual(["cells", t]);
    });

    test("a view naming no computed node is cloned as it is", () => {
        const runtime = setup();
        const count = runtime.toJSON().nodes.length;
        const original = view([chart()]);
        const { view: clone, added } = forkComputedView(runtime, original, none);
        expect(added).toEqual([]);
        expect(clone).toEqual(original);
        expect(runtime.toJSON().nodes).toHaveLength(count);
    });
});
