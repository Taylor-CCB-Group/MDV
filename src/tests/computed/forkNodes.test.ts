import { describe, expect, test } from "vitest";
import {
    COMPUTED_GRAPH_SCHEMA_VERSION,
    type ComputedNodeSpec,
    computedFieldName,
    outputTable,
} from "@/computed/computedSpec";
import { forkComputedLayers } from "@/computed/forkNodes";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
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

describe("forking a duplicated chart's computed layers", () => {
    test("the copy draws its own grid, with its own statistics and screen, in a table of its own", () => {
        const runtime = setup();
        const before = runtime.toJSON().nodes;
        const config = chart(layer("cells_patches_grid", { colorBy: "imc_ki_67_median", opacity: 0.5 }));

        const { config: copy, added } = forkComputedLayers(runtime, config, none);

        expect(added).toEqual([
            "cells_patches_2_grid",
            "cells_patches_2_grid_imc_stats",
            "cells_patches_2_screen_node",
        ]);
        // what was there is as it was
        expect(runtime.toJSON().nodes.slice(0, before.length)).toEqual(before);
        const fork = runtime.spec("cells_patches_2_grid");
        expect(fork && outputTable(fork)?.name).toBe("cells_patches_2");
        if (fork?.output.kind === "element") expect(fork.output.name).toBe("cells_patches_2");
        expect(fork?.params).toEqual(runtime.spec("cells_patches_grid")?.params);
        // the statistics summarise the new grid's patches, into its table
        const [stats] = zonalNodesFor(runtime, "cells_patches_2_grid");
        expect(stats?.id).toBe("cells_patches_2_grid_imc_stats");
        expect(stats && outputTable(stats)?.name).toBe("cells_patches_2");
        expect(stats?.params).toEqual(runtime.spec("cells_patches_grid_imc_stats")?.params);
        // the screen reads them, and follows the new table's filter
        const screen = screenNodeFor(runtime, "cells_patches_2_grid");
        expect(screen?.id).toBe("cells_patches_2_screen_node");
        expect(screen && outputTable(screen)?.name).toBe("cells_patches_2_screen");
        expect(screen?.inputs.table).toEqual({ kind: "node", node: "cells_patches_2_grid_imc_stats" });
        expect(screen?.inputs.rows).toEqual({ kind: "rows", datasource: "cells_patches_2", rows: "filtered" });
        expect(runtime.derived.get("cells_patches_2")?.nodes).toEqual([
            "cells_patches_2_grid",
            "cells_patches_2_grid_imc_stats",
        ]);

        // the copy's layer, and its grid, name the new node; how it is drawn is kept
        const entry = copy.renderStack.entries[0].children[0];
        expect(entry.id).toBe("computed:cells_patches_2_grid");
        expect(entry.source.hostLayerId).toBe("computed:cells_patches_2_grid");
        expect(entry.props).toEqual({ colorBy: "imc_ki_67_median", opacity: 0.5 });
        expect(copy.grid.layer).toBe("computed:cells_patches_2_grid");
        // the config given is not changed
        expect(config.renderStack.entries[0].children[0].id).toBe("computed:cells_patches_grid");
    });

    test("editing the copy's grid leaves the original's", () => {
        const runtime = setup();
        forkComputedLayers(runtime, chart(layer("cells_patches_grid")), none);
        runtime.setParams("cells_patches_2_grid", { size: 100 });
        expect(runtime.spec("cells_patches_grid")?.params.size).toBe(300);
        expect(runtime.spec("cells_patches_2_grid")?.params.size).toBe(100);
    });

    test("a copy of a copy is named after the cells again, not after the copy", () => {
        const runtime = setup();
        const once = forkComputedLayers(runtime, chart(layer("cells_patches_grid")), none).config;
        const twice = forkComputedLayers(runtime, once, none);
        expect(twice.added[0]).toBe("cells_patches_3_grid");
        expect(twice.config.renderStack.entries[0].children[0].id).toBe("computed:cells_patches_3_grid");
    });

    test("a name another datasource has is not taken", () => {
        const runtime = setup();
        const { added } = forkComputedLayers(
            runtime,
            chart(layer("cells_patches_grid")),
            (n) => n === "cells_patches_2",
        );
        expect(added[0]).toBe("cells_patches_3_grid");
    });

    test("two layers drawing one node in the chart draw one fork of it", () => {
        const runtime = setup();
        const config = chart(layer("cells_patches_grid"), { ...layer("cells_patches_grid"), id: "second" });
        const { config: copy, added } = forkComputedLayers(runtime, config, none);
        expect(added).toHaveLength(3);
        const [a, b] = copy.renderStack.entries[0].children;
        expect(a.source.hostLayerId).toBe("computed:cells_patches_2_grid");
        expect(b.source.hostLayerId).toBe("computed:cells_patches_2_grid");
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
