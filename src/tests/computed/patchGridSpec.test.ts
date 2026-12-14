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

    test("a grid whose cells are not filtered to a region gains no filter from an edit", () => {
        const computed = createProjectComputed(host);
        const filtered = patchGridNodeSpec({
            id: "g",
            name: "patches",
            cells: "cells",
            x: "x",
            y: "y",
            regionField: "sample",
            region: "R",
            size: 200,
        });
        // a region column without the region param: every cell, in R's frame
        const { region: _, ...params } = filtered.params;
        computed.runtime.addNode({ ...filtered, params });
        const read = patchGridOptions(computed, "g");
        expect(read?.region).toBe("R");
        expect(read && patchGridNodeSpec({ ...read, size: 300 }).params.region).toBeUndefined();

        computed.runtime.replaceNode(filtered);
        const again = patchGridOptions(computed, "g");
        expect(again && patchGridNodeSpec({ ...again, size: 300 }).params.region).toBe("R");
        computed.dispose();
    });

    test("a size edit keeps a frame that names no region, whatever its element's coordinates say", () => {
        const computed = createProjectComputed(host);
        const spec = patchGridNodeSpec({ id: "g", name: "patches", cells: "cells", x: "x", y: "y", size: 200 });
        if (spec.output.kind !== "element") throw new Error("not an element");
        computed.runtime.addNode({
            ...spec,
            output: { ...spec.output, coordinates: { ...spec.output.coordinates, region: "B" } },
        });
        const read = patchGridOptions(computed, "g");
        const edited = read && patchGridNodeSpec({ ...read, size: 300 });
        expect(edited?.inputs.frame).toEqual({ kind: "frame", datasource: "cells", region: undefined });
        expect(edited?.output).toMatchObject({ coordinates: { datasource: "cells", region: "B" } });
        // moved to another region, the grid is drawn in that region's coordinates
        const moved = read && patchGridNodeSpec({ ...read, region: "C" });
        expect(moved?.output).toMatchObject({ coordinates: { datasource: "cells", region: "C" } });
        computed.dispose();
    });
});
