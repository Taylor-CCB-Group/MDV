import { describe, expect, test } from "vitest";
import { COMPUTED_GRAPH_SCHEMA_VERSION } from "@/computed/computedSpec";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import {
    addZonalChannel,
    portName,
    removeZonalChannel,
    screenNodeSpec,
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
                region: "R",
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
            supportChannels: ["Cu", "Zn"],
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

    test("a screen over the statistics is a valid node, reading the table by name through its edge", () => {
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
        runtime.addNode(spec); // checked: its reads of cells_patches are covered by its edge
        expect(spec.inputs.features).toEqual({
            kind: "columns",
            datasource: "cells_patches",
            fields: ["imc_processed_ki_67_median"],
        });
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
});
