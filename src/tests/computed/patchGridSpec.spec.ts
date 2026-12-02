import { describe, expect, test } from "vitest";
import type { DerivedDataSourceHost } from "@/computed/derivedDataSources";
import { patchGridNodeSpec } from "@/computed/ops/patchGrid";
import { createProjectComputed } from "@/computed/projectComputedApp";
import { patchGridOptions } from "@/computed/ui/patchGridControls";

const host: DerivedDataSourceHost = {
    derivedDataStore: () => undefined,
    addDerivedDataSource: () => {},
    replaceDataStore: async () => {},
    removeDerivedDataSource: () => {},
};

describe("a patch-grid node rebuilt from its spec", () => {
    test("keeps what no editor sets: resolution and live", () => {
        const computed = createProjectComputed(host);
        const options = { id: "g", name: "patches", cells: "cells", x: "x", y: "y", size: 200 };
        computed.runtime.addNode({
            ...patchGridNodeSpec(options),
            params: { size: 200, minCells: 1, resolution: 2 },
            live: { filters: "follow" },
        });
        const read = patchGridOptions(computed, "g");
        expect(read?.resolution).toBe(2);
        expect(read?.live).toEqual({ filters: "follow" });
        // as an editor does: change one param, rebuild the rest from the spec
        computed.runtime.replaceNode(patchGridNodeSpec({ ...options, ...read, size: 300 }));
        const spec = computed.runtime.spec("g");
        expect(spec?.params).toMatchObject({ size: 300, resolution: 2 });
        expect(spec?.live).toEqual({ filters: "follow" });
        computed.dispose();
    });

    test("does not write the defaults", () => {
        const spec = patchGridNodeSpec({ id: "g", name: "p", cells: "c", x: "x", y: "y", size: 200 });
        expect(spec.params).not.toHaveProperty("resolution");
        expect(spec).not.toHaveProperty("live");
    });
});
