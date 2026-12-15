import { describe, expect, test } from "vitest";
import { COMPUTED_GRAPH_SCHEMA_VERSION } from "@/computed/computedSpec";
import type { DerivedDataSourceHost } from "@/computed/derivedDataSources";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { zonalStatsNodeSpec } from "@/computed/ops/zonalStats";
import { createProjectComputed } from "@/computed/projectComputedApp";
import {
    addZonalChannel,
    portName,
    removeScreen,
    removeZonalChannel,
    screenNodeSpec,
    setMinSupportFraction,
    setZonalLevel,
    zonalEdit,
    zonalNodesFor,
} from "@/computed/ui/patchStats";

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

const collagen = {
    region: "R",
    element: "imc_processed",
    channel: "Collagen I",
    channelName: "Collagen I",
    support: { kind: "labels", element: "imc_roi_label_map" },
} as const;

describe("patch statistics edits", () => {
    test("statistics over a grid partitioned by sample cover the sample whose images they read", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        const zonal = zonalNodesFor(runtime, "grid")[0];
        expect(zonal.partition).toEqual({ kind: "samples", datasource: "cells", only: ["R"] });
        expect(() => addZonalChannel(runtime, "grid", { ...collagen, region: "S", channel: "Ki-67" })).toThrow(
            /read R's images/,
        );
    });

    test("port names read as column prefixes", () => {
        expect(portName("imc_processed", "Collagen I")).toBe("imc_processed_collagen_i");
        expect(portName("imc_roi_label_map", "")).toBe("imc_roi_label_map");
    });

    test("the first channel makes a zonal node writing to the patch table, with its support", () => {
        const runtime = setup();
        expect(addZonalChannel(runtime, "grid", collagen)).toBe("imc_processed_collagen_i");
        const [spec] = zonalNodesFor(runtime, "grid");
        expect(spec.output).toMatchObject({ kind: "datasource", name: "cells_patches", key: "patch_id" });
        expect(spec.inputs.frame).toEqual(runtime.spec("grid")?.inputs.frame);
        expect(spec.params.support).toEqual({ imc_processed_collagen_i: ["imc_roi_label_map"] });
        expect(spec.inputs.imc_roi_label_map).toEqual({
            kind: "raster",
            region: "R",
            element: "imc_roi_label_map",
            channel: 0,
        });
        // the joined table lists the new columns beside the patch grid's
        expect(runtime.derived.get("cells_patches")?.columns.map((c) => c.field)).toContain(
            "imc_processed_collagen_i_median",
        );
    });

    test("more channels join the same node; any channel of an image as support adds each", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", {
            region: "R",
            element: "laicpmsi_processed",
            channel: "Cu",
            channelName: "Cu",
            support: { kind: "image", element: "laicpmsi_processed" },
            supportChannels: [
                { ref: "Cu", name: "Cu" },
                { ref: "Zn", name: "Zn" },
            ],
        });
        const specs = zonalNodesFor(runtime, "grid");
        expect(specs).toHaveLength(1);
        const e = zonalEdit(specs[0]);
        expect(e?.channels.map((c) => c.port)).toEqual(["imc_processed_collagen_i", "laicpmsi_processed_cu"]);
        // Cu supports itself: it is a channel port, not a second raster
        expect(e?.support.laicpmsi_processed_cu).toEqual(["laicpmsi_processed_cu", "laicpmsi_processed_zn"]);
        expect(e?.supportRasters.map((s) => s.port).sort()).toEqual(["imc_roi_label_map", "laicpmsi_processed_zn"]);
        expect(() => addZonalChannel(runtime, "grid", collagen)).toThrow(/already/);
    });

    test("removing a channel drops the support only it used; the last one is left to the caller", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", {
            ...collagen,
            channel: "Ki-67",
            channelName: "Ki-67",
            support: { kind: "none" },
        });
        const id = zonalNodesFor(runtime, "grid")[0].id;
        expect(removeZonalChannel(runtime, id, "imc_processed_collagen_i")).toBeUndefined();
        const e = zonalEdit(zonalNodesFor(runtime, "grid")[0]);
        expect(e?.channels.map((c) => c.port)).toEqual(["imc_processed_ki_67"]);
        expect(e?.supportRasters).toEqual([]);
        expect(removeZonalChannel(runtime, id, "imc_processed_ki_67")?.id).toBe(id);
    });

    test("the resolution applies to every raster of the node", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        const id = zonalNodesFor(runtime, "grid")[0].id;
        setZonalLevel(runtime, id, 2);
        const e = zonalEdit(zonalNodesFor(runtime, "grid")[0]);
        expect([...(e?.channels ?? []), ...(e?.supportRasters ?? [])].map((c) => c.raster.level)).toEqual([2, 2]);
        setZonalLevel(runtime, id, 0);
        expect(zonalEdit(zonalNodesFor(runtime, "grid")[0])?.channels[0].raster.level).toBeUndefined();
    });

    test("a screen over the statistics is a valid node, reading the table's columns through edges", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        addZonalChannel(runtime, "grid", {
            ...collagen,
            channel: "Ki-67",
            channelName: "Ki-67",
            support: { kind: "none" },
        });
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const { spec, isNew } = screenNodeSpec(
            runtime,
            zonal,
            {
                anchor: "imc_processed_collagen_i_median",
                features: ["imc_processed_ki_67_median", "imc_processed_collagen_i_median"],
                filtered: true,
                permutations: 99,
            },
            () => false,
        );
        expect(isNew).toBe(true);
        runtime.addNode(spec); // checked: each port is a column its node outputs
        expect(spec.inputs).toEqual({
            table: { kind: "node", node: zonal },
            anchor: { kind: "node", node: zonal, port: "imc_processed_collagen_i_median" },
            samples: { kind: "node", node: "grid", port: "sample" },
            rows: { kind: "rows", datasource: "cells_patches", rows: "filtered" },
        });
        expect(spec.params).toMatchObject({ features: ["imc_processed_ki_67_median"], regionKey: "patch_id" });
        expect(spec.output).toMatchObject({ name: "cells_patches_screen", key: "row" });
        const again = screenNodeSpec(
            runtime,
            zonal,
            { anchor: "imc_processed_ki_67_median", features: [], filtered: false, permutations: 9 },
            () => false,
        );
        expect(again.isNew).toBe(false);
        expect(again.spec.id).toBe(spec.id);
    });

    test("edits keep the settings the panel does not edit", () => {
        const runtime = setup();
        const cu = { kind: "raster", region: "R", element: "la", channel: "Cu" } as const;
        runtime.addNode(
            zonalStatsNodeSpec({
                id: "z",
                regionsNode: "grid",
                table: "cells_patches",
                key: "patch_id",
                channels: [{ port: "cu", raster: cu }],
                valid: { cu: "positive" },
                bins: 256,
                partition: { kind: "samples", datasource: "cells", only: ["R"] },
            }),
        );
        setMinSupportFraction(runtime, "z", 0.5);
        expect(runtime.spec("z")?.params).toMatchObject({
            valid: { cu: "positive" },
            bins: 256,
            minSupportFraction: 0.5,
        });
    });

    test("two rasters that make one port are refused, not merged", () => {
        const runtime = setup();
        addZonalChannel(runtime, "grid", collagen);
        // "IMC-ROI-label-map" makes the port of the "imc_roi_label_map" already in use
        expect(() =>
            addZonalChannel(runtime, "grid", {
                ...collagen,
                channel: "Ki-67",
                channelName: "Ki-67",
                support: { kind: "labels", element: "IMC-ROI-label-map" },
            }),
        ).toThrow(/already stands for/);
        // the same raster again is shared
        expect(() =>
            addZonalChannel(runtime, "grid", { ...collagen, channel: "SMA", channelName: "SMA" }),
        ).not.toThrow();
    });

    test("two channels of one support image that make one port are refused, not merged", () => {
        const runtime = setup();
        expect(() =>
            addZonalChannel(runtime, "grid", {
                ...collagen,
                support: { kind: "image", element: "roi" },
                supportChannels: [
                    { ref: "ROI-A", name: "ROI-A" },
                    { ref: "ROI_A", name: "ROI_A" },
                ],
            }),
        ).toThrow(/already stands for/);
        expect(zonalNodesFor(runtime, "grid")).toEqual([]);
    });

    test("a channel another one counts over stays as its support when removed", () => {
        const runtime = setup();
        const la = { region: "R", element: "la", support: { kind: "image", element: "la" } } as const;
        const both = [
            { ref: "Cu", name: "Cu" },
            { ref: "Zn", name: "Zn" },
        ];
        addZonalChannel(runtime, "grid", { ...la, channel: "Cu", channelName: "Cu", supportChannels: both });
        addZonalChannel(runtime, "grid", { ...la, channel: "Zn", channelName: "Zn", supportChannels: both });
        const id = zonalNodesFor(runtime, "grid")[0].id;
        removeZonalChannel(runtime, id, "la_zn");
        const spec = runtime.spec(id);
        expect(spec?.params.support).toEqual({ la_cu: ["la_cu", "la_zn"] });
        expect(spec?.inputs.la_zn).toMatchObject({ kind: "raster", element: "la", channel: "Zn" });
    });

    test("a channel the screen reads cannot be removed", () => {
        const runtime = setup();
        for (const name of ["Collagen I", "Ki-67", "SMA"]) {
            addZonalChannel(runtime, "grid", {
                ...collagen,
                channel: name,
                channelName: name,
                support: { kind: "none" },
            });
        }
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const { spec } = screenNodeSpec(
            runtime,
            zonal,
            {
                anchor: "imc_processed_collagen_i_median",
                features: ["imc_processed_ki_67_median"],
                filtered: false,
                permutations: 9,
            },
            () => false,
        );
        runtime.addNode(spec);
        expect(() => removeZonalChannel(runtime, zonal, "imc_processed_ki_67")).toThrow(/screen reads/);
        expect(removeZonalChannel(runtime, zonal, "imc_processed_sma")).toBeUndefined();
    });

    test("a raster cannot take the name of the zonal node's own inputs", () => {
        const runtime = setup();
        for (const element of ["regions", "Frame"]) {
            expect(() =>
                addZonalChannel(runtime, "grid", { ...collagen, support: { kind: "labels", element } }),
            ).toThrow(/not a name a raster can take/);
        }
        expect(zonalNodesFor(runtime, "grid")).toEqual([]);
    });

    test("updating a screen keeps the settings the panel does not show, and refuses invalid ones", () => {
        const runtime = setup();
        for (const name of ["Collagen I", "Ki-67"]) {
            addZonalChannel(runtime, "grid", {
                ...collagen,
                channel: name,
                channelName: name,
                support: { kind: "none" },
            });
        }
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 99,
        };
        const { spec } = screenNodeSpec(runtime, zonal, choice, () => false);
        runtime.addNode({ ...spec, params: { ...spec.params, seed: 17, minFinite: 6 } });
        const again = screenNodeSpec(runtime, zonal, { ...choice, permutations: 9 }, () => false);
        expect(again.spec.params).toEqual({
            features: ["imc_processed_ki_67_median"],
            regionKey: "patch_id",
            permutations: 9,
            seed: 17,
            minFinite: 6,
        });
        expect(() =>
            screenNodeSpec(runtime, zonal, { ...choice, features: ["imc_processed_sma_median"] }, () => false),
        ).toThrow(/imc_processed_sma_median/);
        expect(() => screenNodeSpec(runtime, zonal, { ...choice, permutations: 100_001 }, () => false)).toThrow(
            /not valid/,
        );
    });

    test("updating a screen keeps the samples it groups by, or that it has none", () => {
        const runtime = setup();
        for (const name of ["Collagen I", "Ki-67"]) {
            addZonalChannel(runtime, "grid", {
                ...collagen,
                channel: name,
                channelName: name,
                support: { kind: "none" },
            });
        }
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 99,
        };
        const { spec } = screenNodeSpec(runtime, zonal, choice, () => false);
        expect(spec.inputs.samples).toEqual({ kind: "node", node: "grid", port: "sample" });
        const byCells = { kind: "node" as const, node: "grid", port: "n_cells" };
        runtime.addNode({ ...spec, inputs: { ...spec.inputs, samples: byCells } });
        const again = screenNodeSpec(runtime, zonal, { ...choice, permutations: 9 }, () => false);
        expect(again.spec.inputs.samples).toEqual(byCells);

        // a grouping read by name, from a stored column or (an earlier MDV) the patch table, cannot
        // run: the update is refused, not carried into the new screen
        for (const byName of [
            { kind: "column" as const, datasource: "cells", field: "sample" },
            { kind: "column" as const, datasource: "cells_patches", field: "sample" },
        ]) {
            runtime.replaceNode({ ...spec, inputs: { ...spec.inputs, samples: byName } });
            expect(() => screenNodeSpec(runtime, zonal, { ...choice, permutations: 9 }, () => false)).toThrow(
                /remove the screen/,
            );
        }

        const { samples: _, ...ungrouped } = spec.inputs;
        runtime.replaceNode({ ...spec, inputs: ungrouped });
        const still = screenNodeSpec(runtime, zonal, { ...choice, permutations: 9 }, () => false);
        expect(still.spec.inputs).not.toHaveProperty("samples");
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
        for (const name of ["Collagen I", "Ki-67"]) {
            addZonalChannel(runtime, "grid", {
                ...collagen,
                channel: name,
                channelName: name,
                support: { kind: "none" },
            });
        }
        const zonal = zonalNodesFor(runtime, "grid")[0].id;
        const choice = {
            anchor: "imc_processed_collagen_i_median",
            features: ["imc_processed_ki_67_median"],
            filtered: false,
            permutations: 9,
        };
        const { spec: screen } = screenNodeSpec(runtime, zonal, choice, () => false);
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
        addZonalChannel(runtime, "grid", {
            ...collagen,
            channel: "SMA",
            channelName: "SMA",
            support: { kind: "none" },
        });
        release();
        expect(await removing).toMatch(/changed while the saved views were read/);
        expect(runtime.spec(zonal)?.params.channels).toHaveLength(3);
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
