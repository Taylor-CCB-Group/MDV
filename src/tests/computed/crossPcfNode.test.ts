import { describe, expect, test } from "vitest";
import { ComputedNodeSpecSchema } from "@/computed/computedSpec";
import { crossPcfNodeSpec } from "@/computed/ops/crossPcf";
import type { DomainSource } from "@/spatial_stats/domainSource";
import { geometryDomainSource } from "@/spatial_stats/domainSource";

const square = (size: number) => ({
    type: "FeatureCollection" as const,
    features: [
        {
            type: "Feature" as const,
            properties: {},
            geometry: {
                type: "Polygon" as const,
                coordinates: [
                    [
                        [0, 0],
                        [size, 0],
                        [size, size],
                        [0, size],
                        [0, 0],
                    ],
                ],
            },
        },
    ],
});

const options = (source: DomainSource) => ({
    id: "chart1",
    datasource: "cells",
    domain: { kind: "gate" as const, gateId: "g1" },
    source,
    typeColumn: "cell_type",
    regionField: "sample_id",
    rMax: 100,
    nBins: 20,
    edgeCorrected: true,
});

describe("crossPcfNodeSpec", () => {
    test("is a valid node whose x/y inputs are the source's columns", () => {
        const spec = crossPcfNodeSpec(options(geometryDomainSource("g", square(10), ["cx", "cy"])));
        expect(ComputedNodeSpecSchema.parse(spec)).toEqual(spec);
        expect(spec.inputs.x).toEqual({ kind: "column", datasource: "cells", field: "cx" });
        expect(spec.inputs.y).toEqual({ kind: "column", datasource: "cells", field: "cy" });
        expect(spec.inputs.regionColumn).toBeUndefined();
        expect(spec.params).toEqual({ rMax: 100, nBins: 20, edgeCorrected: true });
    });

    test("restricts to the source's region through the region column", () => {
        const spec = crossPcfNodeSpec(options(geometryDomainSource("g", square(10), ["cx", "cy"], "Leap034")));
        expect(spec.inputs.regionColumn).toEqual({ kind: "column", datasource: "cells", field: "sample_id" });
        expect(spec.params.region).toBe("Leap034");
        expect(spec.inputs.frame).toEqual({ kind: "frame", datasource: "cells", region: "Leap034" });
    });

    test("an unset µm per unit is left out of the frame input", () => {
        const source = geometryDomainSource("g", square(10), ["cx", "cy"]);
        expect(crossPcfNodeSpec({ ...options(source), micrometresPerUnit: 0 }).inputs.frame).not.toHaveProperty(
            "micrometresPerUnit",
            0,
        );
        expect(crossPcfNodeSpec({ ...options(source), micrometresPerUnit: 0.5 }).inputs.frame).toMatchObject({
            micrometresPerUnit: 0.5,
        });
    });
});

describe("geometry domain source keys", () => {
    test("equal geometry gives an equal key, whatever its label; different geometry differs", () => {
        const a = geometryDomainSource("selection", square(10), ["x", "y"]);
        const b = geometryDomainSource("gate", square(10), ["x", "y"]);
        const c = geometryDomainSource("gate", square(11), ["x", "y"]);
        expect(a.key).toBe(b.key);
        expect(a.key).not.toBe(c.key);
    });
});
