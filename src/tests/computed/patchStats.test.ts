import { when } from "mobx";
import { describe, expect, test } from "vitest";
import { z } from "zod";
import { TableChartReactConfigSchema } from "@/charts/schemas/ChartConfigSchema";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec, outputTable } from "@/computed/computedSpec";
import type { DerivedDataSourceHost } from "@/computed/derivedDataSources";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { getOp } from "@/computed/opRegistry";
import { patchGridNodeSpec, patchGridOp } from "@/computed/ops/patchGrid";
import { zonalStatsNodeSpec } from "@/computed/ops/zonalStats";
import { createProjectComputed } from "@/computed/projectComputedApp";
import { channelOptions, levelLabel, levelOptions, maskOptions } from "@/computed/ui/imageReadOptions";
import {
    addZonalChannel,
    addZonalStatistics,
    earlierZonalNodes,
    removeScreen,
    screenCharts,
    screenNodeFor,
    screenNodeSpec,
    setZonalMask,
    zonalEdit,
    zonalNodesFor,
} from "@/computed/ui/patchStats";
import { testOp } from "./testOp";

/** The layer panel's edits to a patch grid's statistics and screen, checked by the graph runtime. */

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

function setup() {
    const runtime = new ComputedGraphRuntime(env);
    runtime.load({
        schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
        nodes: [
            patchGridNodeSpec({
                id: "grid",
                name: "cells_patches",
                cells: "cells",
                x: "x",
                y: "y",
                partition: { kind: "samples", datasource: "cells" },
                size: 300,
            }),
        ],
    });
    return runtime;
}

/** A channel of the IMC image, and one of the LA-ICP-MS image (on another grid). */
const imc = (channel: string | number) => ({ region: "R", element: "imc_processed", channel });
const la = (channel: string | number) => ({ region: "R", element: "laicpmsi_processed", channel });
const collagen = imc("Collagen I");

/** The zonal node reading `element` over the grid. */
const nodeOf = (runtime: ComputedGraphRuntime, element = "imc_processed") => {
    const e = zonalNodesFor(runtime, "grid")
        .map(zonalEdit)
        .find((z) => z?.image.element === element);
    if (!e) throw new Error(`no node reading ${element}`);
    return e;
};

describe("patch statistics edits", () => {
    test("statistics over a grid partitioned by sample read each sample's own images", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        expect(nodeOf(runtime).partition).toEqual({ kind: "samples", datasource: "cells" });
        expect(nodeOf(runtime).image).toEqual({ element: "imc_processed" });
        // picked from another sample's store, the same element joins the same node
        addZonalChannel(runtime, "grid", { ...imc("Ki-67"), region: "S" });
        addZonalChannel(runtime, "grid", { ...la("Cu"), region: "S" });
        expect(zonalNodesFor(runtime, "grid")).toHaveLength(2);
        expect(nodeOf(runtime).channels).toEqual(["Collagen I", "Ki-67"]);
    });

    test("statistics an earlier build fixed to one sample's images refuse another sample's", () => {
        const runtime = setup();
        runtime.addNode(
            zonalStatsNodeSpec({
                id: "fixed",
                regionsNode: "grid",
                table: "cells_patches",
                key: "patch_id",
                image: { region: "R", element: "imc_processed" },
                channels: ["Collagen I"],
                partition: { kind: "samples", datasource: "cells", only: ["R"] },
            }),
        );
        addZonalChannel(runtime, "grid", imc("Ki-67"));
        expect(nodeOf(runtime).channels).toEqual(["Collagen I", "Ki-67"]);
        expect(() => addZonalChannel(runtime, "grid", { ...la("Cu"), region: "S" })).toThrow(
            /read only R's images: remove them/,
        );
    });

    test("an unpartitioned grid's statistics name the region they read", () => {
        const runtime = new ComputedGraphRuntime(env);
        runtime.load({
            schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION,
            nodes: [
                patchGridNodeSpec({ id: "grid", name: "cells_patches", cells: "cells", x: "x", y: "y", size: 300 }),
            ],
        });
        addZonalChannel(runtime, "grid", collagen);
        expect(nodeOf(runtime).image).toEqual({ region: "R", element: "imc_processed" });
        expect(nodeOf(runtime).partition).toBeUndefined();
    });

    test("the first channel of an image makes a node reading it, with acquired area on, writing to the patch table", () => {
        const runtime = setup();
        expect(addZonalChannel(runtime, "grid", collagen)).toBe("imc_processed_collagen_i");
        const [spec] = zonalNodesFor(runtime, "grid");
        expect(spec.opVersion).toBe(3);
        expect(spec.output).toMatchObject({ kind: "datasource", name: "cells_patches", key: "patch_id" });
        expect(spec.inputs.frame).toEqual(runtime.spec("grid")?.inputs.frame);
        expect(spec.inputs.imc_processed).toEqual({ kind: "image", element: "imc_processed" });
        expect(spec.params).toMatchObject({
            images: { imc_processed: { channels: ["Collagen I"], acquiredArea: true } },
            level: 0,
            // SIMBA's rule: a patch under half acquired has no statistics
            minSupportFraction: 0.5,
        });
        // the joined table lists the new columns beside the patch grid's
        expect(runtime.derived.get("cells_patches")?.columns.map((c) => c.field)).toContain(
            "imc_processed_collagen_i_median",
        );
    });

    test("statistics drafted in the strip make one node at once: its channels, mask and level", () => {
        const runtime = setup();
        const id = addZonalStatistics(runtime, "grid", {
            region: "R",
            element: "imc_processed",
            channels: ["Collagen I", "Ki-67"],
            mask: "imc_roi_label_map",
            level: 2,
        });
        expect(zonalNodesFor(runtime, "grid").map((n) => n.id)).toEqual([id]);
        const e = nodeOf(runtime);
        expect(e.channels).toEqual(["Collagen I", "Ki-67"]);
        expect(e.level).toBe(2);
        expect(e.mask).toEqual({ element: "imc_roi_label_map", port: "imc_roi_label_map" });
        expect(e.acquiredArea).toBe(true);
        // a coarse preview's columns say so
        const column = runtime.derived
            .get("cells_patches")
            ?.columns.find((c) => c.field === "imc_processed_ki_67_median");
        expect(column?.name).toBe("imc_processed_ki_67_median (coarse preview, pyramid level 2)");
    });

    test("a draft with no channels, or for an image that already has statistics, is refused", () => {
        const runtime = setup();
        const draft = { region: "R", element: "imc_processed", channels: ["Collagen I"], level: 0 };
        expect(() => addZonalStatistics(runtime, "grid", { ...draft, channels: [] })).toThrow(/channel/);
        addZonalStatistics(runtime, "grid", draft);
        expect(() => addZonalStatistics(runtime, "grid", draft)).toThrow(/already/);
        expect(zonalNodesFor(runtime, "grid")).toHaveLength(1);
    });

    test("more channels of an image join its node; another image gets a node of its own on the same table", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", imc("Ki-67"));
        expect(addZonalChannel(runtime, "grid", la("Cu"))).toBe("laicpmsi_processed_cu");
        expect(zonalNodesFor(runtime, "grid")).toHaveLength(2);
        expect(nodeOf(runtime).channels).toEqual(["Collagen I", "Ki-67"]);
        expect(nodeOf(runtime, "laicpmsi_processed").channels).toEqual(["Cu"]);
        const fields = runtime.derived.get("cells_patches")?.columns.map((c) => c.field);
        expect(fields).toEqual(expect.arrayContaining(["imc_processed_ki_67_median", "laicpmsi_processed_cu_median"]));
        expect(() => addZonalChannel(runtime, "grid", collagen)).toThrow(/already/);
    });

    test("two images whose names make one port are refused, not merged", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        expect(() =>
            addZonalChannel(runtime, "grid", { region: "R", element: "IMC-processed", channel: "Cu" }),
        ).toThrow(/already stands for imc_processed/);
        for (const element of ["regions", "Frame"]) {
            expect(() => addZonalChannel(runtime, "grid", { region: "R", element, channel: 0 })).toThrow(
                /not a name an image can take/,
            );
        }
        expect(zonalNodesFor(runtime, "grid")).toHaveLength(1);
    });

    test("the mask is picked per node: an image input on a port named after it", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", la("Cu"));
        const { id } = nodeOf(runtime);
        setZonalMask(runtime, id, "imc_roi_label_map");
        expect(runtime.spec(id)?.inputs.imc_roi_label_map).toEqual({
            kind: "image",
            element: "imc_roi_label_map",
        });
        expect(runtime.spec(id)?.params.images).toMatchObject({ imc_processed: { mask: "imc_roi_label_map" } });
        // the other image's node is untouched
        expect(nodeOf(runtime, "laicpmsi_processed").mask).toBeUndefined();
        setZonalMask(runtime, id, undefined);
        expect(Object.keys(runtime.spec(id)?.inputs ?? {}).sort()).toEqual(["frame", "imc_processed", "regions"]);
        expect(() => setZonalMask(runtime, id, "imc_processed")).toThrow(/the image itself/);
        // another image as the mask: an image input on a port named after it
        setZonalMask(runtime, id, "laicpmsi_processed");
        expect(runtime.spec(id)?.inputs.laicpmsi_processed).toEqual({
            kind: "image",
            element: "laicpmsi_processed",
        });
        expect(runtime.spec(id)?.params.images).toMatchObject({ imc_processed: { mask: "laicpmsi_processed" } });
        // the mask follows the sample, as the image does
        expect(nodeOf(runtime).mask).toEqual({
            element: "laicpmsi_processed",
            port: "laicpmsi_processed",
        });
    });

    test("adding a channel and picking a mask keep the settings the strip does not edit", () => {
        const runtime = setup();
        runtime.addNode(
            zonalStatsNodeSpec({
                id: "z",
                regionsNode: "grid",
                table: "cells_patches",
                key: "patch_id",
                image: { region: "R", element: "la" },
                channels: ["Cu", "Fe"],
                support: { Cu: ["Fe"] },
                valid: { Cu: "positive" },
                bins: 256,
                partition: { kind: "samples", datasource: "cells", only: ["R"] },
            }),
        );
        addZonalChannel(runtime, "grid", { region: "R", element: "la", channel: "Zn" });
        setZonalMask(runtime, "z", "la_mask");
        expect(runtime.spec("z")?.params).toMatchObject({
            images: {
                la: {
                    channels: ["Cu", "Fe", "Zn"],
                    support: { Cu: ["Fe"] },
                    valid: { Cu: "positive" },
                    mask: "la_mask",
                },
            },
            bins: 256,
        });
    });

    test("a screen may take its anchor from one image's node and its features from another's", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", la("Cu"));
        addZonalChannel(runtime, "grid", la("Fe"));
        const imcNode = nodeOf(runtime).id;
        const laNode = nodeOf(runtime, "laicpmsi_processed").id;
        const { spec, isNew } = screenNodeSpec(
            runtime,
            "grid",
            {
                anchor: "imc_processed_collagen_i_median",
                features: ["laicpmsi_processed_cu_median", "laicpmsi_processed_fe_median"],
                filtered: true,
                permutations: 99,
            },
            () => false,
        );
        expect(isNew).toBe(true);
        runtime.addNode(spec); // checked: each port is a column its node outputs
        expect(spec.inputs).toEqual({
            table: { kind: "node", node: laNode },
            anchor: { kind: "node", node: imcNode, port: "imc_processed_collagen_i_median" },
            samples: { kind: "node", node: "grid", port: "sample" },
            rows: { kind: "rows", datasource: "cells_patches", rows: "filtered" },
        });
        expect(spec.params).toMatchObject({
            features: ["laicpmsi_processed_cu_median", "laicpmsi_processed_fe_median"],
            regionKey: "patch_id",
        });
        expect(spec.output).toMatchObject({ name: "cells_patches_screen", key: "row" });
        expect(screenNodeFor(runtime, "grid")?.id).toBe(spec.id);
        // features from two images' nodes wait for port groups
        expect(() =>
            screenNodeSpec(
                runtime,
                "grid",
                {
                    anchor: "laicpmsi_processed_cu_median",
                    features: ["imc_processed_collagen_i_median", "laicpmsi_processed_fe_median"],
                    filtered: false,
                    permutations: 9,
                },
                () => false,
            ),
        ).toThrow(/one image/);
        const again = screenNodeSpec(
            runtime,
            "grid",
            {
                anchor: "laicpmsi_processed_fe_median",
                features: ["imc_processed_collagen_i_median"],
                filtered: false,
                permutations: 9,
            },
            () => false,
        );
        expect(again.isNew).toBe(false);
        expect(again.spec.id).toBe(spec.id);
        expect(again.spec.inputs.table).toEqual({ kind: "node", node: imcNode });
    });

    test("adding to a node keeps the image port it was saved with", () => {
        const runtime = setup();
        runtime.addNode(
            zonalStatsNodeSpec({
                id: "z",
                regionsNode: "grid",
                table: "cells_patches",
                key: "patch_id",
                image: { region: "R", element: "laicpmsi_processed", port: "la" },
                channels: ["Cu"],
                partition: { kind: "samples", datasource: "cells", only: ["R"] },
            }),
        );
        expect(addZonalChannel(runtime, "grid", la("Fe"))).toBe("la_fe");
        expect(runtime.spec("z")?.params).toMatchObject({ images: { la: { channels: ["Cu", "Fe"] } } });
    });

    test("an image's channels as picker options: by label, by index where a label repeats or is missing", () => {
        expect(channelOptions(["DNA", "Cu", "DNA", undefined])).toEqual([
            { index: 0, label: "DNA (0)", ref: 0 },
            { index: 1, label: "Cu", ref: "Cu" },
            { index: 2, label: "DNA (2)", ref: 2 },
            { index: 3, label: "Channel 3", ref: 3 },
        ]);
    });

    test("masks offered: labels elements, then the other images, marked where placed by their transformation", () => {
        const grid = (scale: number, w: number, h: number) => ({
            toAnalysis: [scale, 0, 0, 0, 0, scale, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1],
            dims: [w, h] as const,
        });
        const store = {
            images: [
                { name: "imc", channels: ["SMA"], levels: 5, grid: grid(1, 100, 80) },
                { name: "la_native", channels: ["Cu"], levels: 3, grid: grid(5, 20, 16) },
                { name: "he", channels: ["R", "G", "B"], levels: 5 },
            ],
            labels: [
                { name: "cells", levels: 5, grid: grid(1, 100, 80) },
                { name: "rois", levels: 5, grid: grid(1, 100, 81) },
            ],
        };
        expect(maskOptions(store, "imc")).toEqual([
            { name: "cells", kind: "labels", placed: false },
            { name: "rois", kind: "labels", placed: true },
            { name: "la_native", kind: "images", placed: true },
            // no grid known: the picker can't say
            { name: "he", kind: "images" },
        ]);
    });

    test("the levels offered are those the image has (a mask is placed at any), and always the one read now", () => {
        expect(levelOptions([5, 3])).toEqual([0, 1, 2]);
        expect(levelOptions([1])).toEqual([0]);
        // a saved level the image lacks is shown, with nothing invented between
        expect(levelOptions([2], 3)).toEqual([0, 1, 3]);
        expect(levelOptions([2], 2 ** 32)).toEqual([0, 1, 2 ** 32]);
        expect(levelOptions([9])).toEqual([0, 1, 2, 3, 4]);
        // named by level, not a factor: a level's scale is the store's to declare
        expect(levelLabel(2)).toBe("Pyramid level 2: coarse preview");
    });

    test("updating a screen keeps the settings the panel does not show, and refuses invalid ones", () => {
        const runtime = setup();
        for (const name of ["Collagen I", "Ki-67"]) addZonalChannel(runtime, "grid", imc(name));
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 99,
        };
        const { spec } = screenNodeSpec(runtime, "grid", choice, () => false);
        runtime.addNode({ ...spec, params: { ...spec.params, seed: 17, minFinite: 6 } });
        const again = screenNodeSpec(runtime, "grid", { ...choice, permutations: 9 }, () => false);
        expect(again.spec.params).toEqual({
            features: ["imc_processed_ki_67_median"],
            regionKey: "patch_id",
            permutations: 9,
            seed: 17,
            minFinite: 6,
        });
        expect(() =>
            screenNodeSpec(runtime, "grid", { ...choice, features: ["imc_processed_sma_median"] }, () => false),
        ).toThrow(/imc_processed_sma_median/);
        expect(() => screenNodeSpec(runtime, "grid", { ...choice, permutations: 100_001 }, () => false)).toThrow(
            /not valid/,
        );
    });

    test("updating a screen keeps the samples it groups by, or that it has none", () => {
        const runtime = setup();
        for (const name of ["Collagen I", "Ki-67"]) addZonalChannel(runtime, "grid", imc(name));
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 99,
        };
        const { spec } = screenNodeSpec(runtime, "grid", choice, () => false);
        expect(spec.inputs.samples).toEqual({ kind: "node", node: "grid", port: "sample" });
        const byCells = { kind: "node" as const, node: "grid", port: "n_cells" };
        runtime.addNode({ ...spec, inputs: { ...spec.inputs, samples: byCells } });
        const again = screenNodeSpec(runtime, "grid", { ...choice, permutations: 9 }, () => false);
        expect(again.spec.inputs.samples).toEqual(byCells);

        // a grouping read by name, from a stored column or (an earlier MDV) the patch table, cannot
        // run: the update is refused, not carried into the new screen
        for (const byName of [
            { kind: "column" as const, datasource: "cells", field: "sample" },
            { kind: "column" as const, datasource: "cells_patches", field: "sample" },
        ]) {
            runtime.replaceNode({ ...spec, inputs: { ...spec.inputs, samples: byName } });
            expect(() => screenNodeSpec(runtime, "grid", { ...choice, permutations: 9 }, () => false)).toThrow(
                /remove the screen/,
            );
        }

        const { samples: _, ...ungrouped } = spec.inputs;
        runtime.replaceNode({ ...spec, inputs: ungrouped });
        const still = screenNodeSpec(runtime, "grid", { ...choice, permutations: 9 }, () => false);
        expect(still.spec.inputs).not.toHaveProperty("samples");
    });
});

describe("zonal nodes made by an earlier MDV", () => {
    /** A version 1 node: a raster input per channel, its ports named in `channels`. */
    const old = (): ComputedNodeSpec => ({
        id: "old",
        op: "zonalStats",
        opVersion: 1,
        inputs: {
            regions: { kind: "node", node: "grid" },
            la_cu: { kind: "raster", region: "R", element: "la", channel: "Cu", level: 2 },
        },
        params: { channels: ["la_cu"], stats: ["median"], support: {}, regionKey: "patch_id" },
        output: {
            kind: "datasource",
            name: "cells_patches",
            key: "patch_id",
            columns: [{ field: "la_cu_median", datatype: "double" }],
        },
        // as a version 1 graph is read: the single-region grid's partition
        partition: { kind: "samples", datasource: "cells", only: ["R"] },
    });

    /** The patch grid as a stub, so it computes without a datastore. */
    const gridOp = testOp({
        name: "patchGrid",
        version: patchGridOp.version,
        params: z.looseObject({}),
        perSample: true,
        run: { main: async () => ({ size: 0, geometry: new Float32Array(0), columns: { patch_id: [] } }) },
    });

    test("fails on its own, saying to remove it and add it again, while the patch grid computes", async () => {
        const runtime = new ComputedGraphRuntime(env, (id) => (id === "patchGrid" ? gridOp : getOp(id)));
        const grid = setup().spec("grid");
        if (!grid) throw new Error("no grid");
        // the grid reads nothing here, so it computes in this stub environment
        runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [{ ...grid, inputs: {} }, old()] });
        expect(runtime.loadError).toBeUndefined();
        const release = runtime.observe("old", "R");
        await when(() => runtime.run("old", "R")?.status === "error" && runtime.run("grid", "R")?.status === "done");
        expect(runtime.run("old", "R")?.error).toMatch(/earlier MDV: remove it and add it again/);
        release();
        runtime.dispose();
    });

    test("its screen is found, to be removed with it", () => {
        const runtime = setup();
        runtime.addNode(old());
        const screen: ComputedNodeSpec = {
            id: "old_screen",
            op: "anchorScreen",
            opVersion: 2,
            inputs: {
                table: { kind: "node", node: "old" },
                anchor: { kind: "node", node: "old", port: "la_cu_median" },
            },
            params: { features: ["la_cu_median"], regionKey: "patch_id" },
            output: { kind: "datasource", name: "old_screen", key: "row", columns: [] },
            partition: { kind: "samples", datasource: "cells", only: ["R"] },
        };
        runtime.addNode(screen);
        expect(screenNodeFor(runtime, "grid")?.id).toBe("old_screen");
    });

    test("is listed for the panel to remove, and statistics wait until it is gone", () => {
        const runtime = setup();
        runtime.addNode(old());
        expect(zonalEdit(old())).toBeUndefined();
        expect(earlierZonalNodes(runtime, "grid").map((n) => n.id)).toEqual(["old"]);
        expect(() => addZonalChannel(runtime, "grid", collagen)).toThrow(/earlier MDV/);
        runtime.removeNode("old");
        expect(addZonalChannel(runtime, "grid", collagen)).toBe("imc_processed_collagen_i");
    });
});

describe("zonal nodes saved by version 2", () => {
    /** A node as version 2 saved it: no column for the level read, even above level 0. */
    const saved = (level: number, channel = "Collagen I"): ComputedNodeSpec => {
        const n = zonalStatsNodeSpec({
            id: `v2_${level}`,
            regionsNode: "grid",
            table: "cells_patches",
            key: "patch_id",
            image: { element: "imc_processed" },
            channels: [channel],
            stats: ["median"],
            level,
            partition: { kind: "samples", datasource: "cells" },
        });
        if (n.output.kind !== "datasource") throw new Error("not a table");
        const columns = n.output.columns.filter((c) => c.field !== "imc_processed_level");
        return { ...n, opVersion: 2, output: { ...n.output, columns } };
    };
    const load = (...nodes: ComputedNodeSpec[]) => {
        const runtime = setup();
        const grid = runtime.spec("grid");
        if (!grid) throw new Error("no grid");
        runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [grid, ...nodes] });
        expect(runtime.loadError).toBeUndefined();
        return runtime;
    };

    test("are read as the current version, recording the level read above level 0", () => {
        const runtime = load(saved(0), saved(2, "CD3"));
        const fields = (id: string) => outputTable(runtime.spec(id) ?? saved(0))?.columns.map((c) => c.field);
        expect(runtime.spec("v2_0")?.opVersion).toBe(3);
        expect(fields("v2_0")).toEqual(["imc_processed_collagen_i_median"]);
        expect(runtime.spec("v2_2")?.opVersion).toBe(3);
        expect(fields("v2_2")).toEqual(["imc_processed_cd3_median", "imc_processed_level"]);
        expect(earlierZonalNodes(runtime, "grid")).toEqual([]);
        expect(zonalEdit(runtime.spec("v2_2") ?? saved(0))).toBeDefined();
    });
});

describe("removing the screen", () => {
    const host: DerivedDataSourceHost = {
        derivedDataStore: () => undefined,
        addDerivedDataSource: () => {},
        replaceDataStore: async () => {},
        removeDerivedDataSource: () => {},
    };

    /** A project with two channels and a screen, and saved views that load when released. */
    function project() {
        const computed = createProjectComputed(host);
        const runtime = computed.runtime;
        runtime.addNode(
            patchGridNodeSpec({
                id: "grid",
                name: "cells_patches",
                cells: "cells",
                x: "x",
                y: "y",
                partition: { kind: "samples", datasource: "cells" },
                size: 300,
            }),
        );
        for (const name of ["Collagen I", "Ki-67"]) addZonalChannel(runtime, "grid", imc(name));
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 9,
        };
        const { spec: screen } = screenNodeSpec(runtime, "grid", choice, () => false);
        runtime.addNode(screen);
        let release = () => {};
        const loaded = new Promise<void>((r) => {
            release = r;
        });
        const views = {
            currentView: () => ({}),
            otherViews: async () => {
                await loaded;
                return [{}];
            },
        };
        return { computed, runtime, zonal, screen, views, release: () => release() };
    }

    test("goes, with what it takes along, when no view shows it", async () => {
        const { computed, runtime, zonal, screen, views, release } = project();
        release();
        const refused = await removeScreen(computed, screen, {
            paneShown: () => false,
            views,
            alsoRemove: [zonal],
            unchangedNodes: [zonal],
        });
        expect(refused).toBeUndefined();
        expect(runtime.spec(screen.id)).toBeUndefined();
        expect(runtime.spec(zonal)).toBeUndefined();
        computed.dispose();
    });

    test("stays if its pane is reopened while the saved views are read", async () => {
        const { computed, runtime, screen, views, release } = project();
        let open = false;
        const removing = removeScreen(computed, screen, { paneShown: () => open, views });
        open = true; // "Update screen" reopens the pane meanwhile
        release();
        expect(await removing).toMatch(/Close the .* pane first/);
        expect(runtime.spec(screen.id)).toBeDefined();
        computed.dispose();
    });

    test("stays, with the statistics, if a channel is added while the saved views are read", async () => {
        const { computed, runtime, zonal, screen, views, release } = project();
        const removing = removeScreen(computed, screen, {
            paneShown: () => false,
            views,
            alsoRemove: [zonal],
            unchangedNodes: [zonal],
        });
        addZonalChannel(runtime, "grid", imc("SMA"));
        release();
        expect(await removing).toMatch(/changed while the saved views were read/);
        const spec = runtime.spec(zonal);
        expect(spec && zonalEdit(spec)?.channels).toHaveLength(3);
        expect(runtime.spec(screen.id)).toBeDefined();
        computed.dispose();
    });

    test("says so when another node reading the screen keeps it", async () => {
        const { computed, runtime, screen, views, release } = project();
        const reader = {
            ...screen,
            id: "reader",
            inputs: { ...screen.inputs, table: { kind: "node" as const, node: screen.id } },
        };
        if (reader.output.kind !== "datasource") throw new Error("not a datasource");
        runtime.addNode({ ...reader, output: { ...reader.output, name: "reader_table" } });
        release();
        expect(await removeScreen(computed, screen, { paneShown: () => false, views })).toMatch(/Not removed/);
        expect(runtime.spec(screen.id)).toBeDefined();
        computed.dispose();
    });
});

describe("the screen's table", () => {
    test("shows ρ with a diverging bar from −1 to 1, sorted by |ρ|, largest first", () => {
        const [table] = screenCharts("cells_patches_screen");
        const config = TableChartReactConfigSchema.parse({ id: "t", legend: "", ...table });
        expect(config.param).toContain("rho");
        expect(config.param).not.toContain("abs_rho");
        expect(config.sort).toEqual({ columnId: "rho", ascending: false, absolute: true });
        expect(config.column_display).toEqual({ rho: { mode: "diverging", limit: 1 } });
    });
});
