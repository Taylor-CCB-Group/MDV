import { defineDescriptor, OP_CATEGORIES, paramsJSONSchema } from "intraspatial/graph/descriptor";
import { describe, expect, test } from "vitest";
import { z } from "zod";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { MDV_OPS } from "@/computed/mdvOps";
import type { AnyComputedOp } from "@/computed/ops";
import { anchorScreenNodeSpec } from "@/computed/ops/anchorScreen";
import { crossPcfNodeSpec } from "@/computed/ops/crossPcf";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { zonalStatsNodeSpec } from "@/computed/ops/zonalStats";
import { geometryDomainSource } from "@/spatial_stats/domainSource";

/**
 * MDV's ops are intraspatial op descriptors with MDV's host runtime, so intraspatial's descriptor
 * functions read them as they are.
 */

/** A node from each op's spec builder, with every optional input it can write. */
const builtNodes: Record<string, ComputedNodeSpec> = {
    patchGrid: patchGridNodeSpec({
        id: "g",
        name: "patches",
        cells: "cells",
        x: "x",
        y: "y",
        partition: { kind: "samples", datasource: "cells" },
        size: 200,
    }),
    crossPcf: crossPcfNodeSpec({
        id: "pcf",
        datasource: "cells",
        domain: { kind: "gate", gateId: "g1" },
        source: geometryDomainSource("g", { type: "FeatureCollection", features: [] }, ["x", "y"], "A"),
        typeColumn: "cell_type",
        regionField: "sample",
        rMax: 100,
        nBins: 20,
        edgeCorrected: true,
    }),
    zonalStats: zonalStatsNodeSpec({
        id: "z",
        regionsNode: "g",
        table: "patches",
        key: "patch_id",
        frame: { kind: "frame", datasource: "cells", region: "A" },
        image: { region: "A", element: "metals" },
        channels: ["Cu"],
        mask: { region: "A", element: "tissue" },
    }),
    anchorScreen: anchorScreenNodeSpec({
        id: "s",
        table: "patches",
        key: "patch_id",
        tableNode: "z",
        name: "screen",
        anchor: { node: "z", field: "metals_cu_median" },
        features: ["metals_cu_iqr"],
        samples: { node: "g", field: "sample" },
        filtered: true,
    }),
};

/** Inputs no op declares: zonal statistics' image and mask, named by its `images` param until port groups. */
const undeclared: Record<string, string[]> = { zonalStats: ["metals", "tissue"] };

const byName = (name: string): AnyComputedOp => {
    const op = MDV_OPS.find((o) => o.name === name);
    if (!op) throw new Error(`no op ${name}`);
    return op;
};

describe("MDV's ops as op descriptors", () => {
    test("are the four ops MDV registers", () => {
        expect(MDV_OPS.map((o) => o.name).sort()).toEqual(["anchorScreen", "crossPcf", "patchGrid", "zonalStats"]);
    });

    test.each(MDV_OPS.map((o) => [o.name, o] as const))(
        "%s passes defineDescriptor's checks and describes itself",
        (_, op) => {
            expect(() => defineDescriptor(op)).not.toThrow();
            expect(op.label.length).toBeGreaterThan(0);
            expect(op.describe?.length).toBeGreaterThan(0);
            expect(op.help?.detail?.length).toBeGreaterThan(0);
            expect(op.category).toBeTruthy();
            expect(op.outputs.length).toBe(1);
        },
    );

    test.each(MDV_OPS.map((o) => [o.name, o] as const))("%s has params intraspatial can describe as JSON", (_, op) => {
        const { properties } = paramsJSONSchema(op.params);
        expect(Object.keys(properties)).toEqual(Object.keys(op.params.shape));
    });

    test.each(Object.entries(builtNodes))("%s declares every input its spec builder writes", (name, spec) => {
        const op = byName(name);
        expect(spec.op).toBe(op.name);
        const declared = op.inputs.map((p) => p.name);
        const written = Object.keys(spec.inputs).filter((k) => !undeclared[name]?.includes(k));
        expect(declared.sort()).toEqual(written.sort());
    });

    test("required inputs are the ones a spec builder always writes", () => {
        const minimal = patchGridNodeSpec({ id: "g", name: "p", cells: "c", x: "x", y: "y", size: 200 });
        const required = byName("patchGrid")
            .inputs.filter((p) => !("optional" in p && p.optional))
            .map((p) => p.name);
        expect(required.sort()).toEqual(Object.keys(minimal.inputs).sort());
    });

    test("categories are intraspatial's where one fits, and MDV's Statistics otherwise", () => {
        expect(byName("patchGrid").category).toBe("Image & grid");
        expect(byName("crossPcf").category).toBe("Spatial & TDA");
        expect(byName("zonalStats").category).toBe("Statistics");
        expect(byName("anchorScreen").category).toBe("Statistics");
        expect(OP_CATEGORIES).not.toContain("Statistics");
    });

    test("meta written on an MDV param schema reaches intraspatial's JSON form: one zod, one registry", () => {
        const params = z.object({ size: z.number().meta({ label: "Patch size", units: "µm", step: 10 }) });
        expect(paramsJSONSchema(params).properties.size).toMatchObject({
            label: "Patch size",
            units: "µm",
            step: 10,
        });
    });
});
