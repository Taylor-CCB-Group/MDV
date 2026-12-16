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

    test("a grid partitioned by sample keeps its partition, and the samples in scope, across an edit", () => {
        const computed = createProjectComputed(host);
        const partition = { kind: "samples" as const, datasource: "cells", only: ["R"] };
        computed.runtime.addNode(
            patchGridNodeSpec({ id: "g", name: "patches", cells: "cells", x: "x", y: "y", partition, size: 200 }),
        );
        const read = patchGridOptions(computed, "g");
        expect(read?.partition).toEqual(partition);
        const edited = read && patchGridNodeSpec({ ...read, size: 300 });
        expect(edited?.partition).toEqual(partition);
        expect(edited?.params).toEqual({ size: 300, minCells: 1 });
        computed.dispose();
    });

    test("names no region: each sample's run resolves its own frame and cells", () => {
        const spec = patchGridNodeSpec({
            id: "g",
            name: "patches",
            cells: "cells",
            x: "x",
            y: "y",
            partition: { kind: "samples", datasource: "cells" },
            size: 200,
        });
        expect(spec.inputs).toEqual({
            x: { kind: "column", datasource: "cells", field: "x" },
            y: { kind: "column", datasource: "cells", field: "y" },
            frame: { kind: "frame", datasource: "cells" },
        });
        expect(spec.output).toMatchObject({ coordinates: { datasource: "cells" } });
        expect(spec.output.kind === "element" && spec.output.coordinates).not.toHaveProperty("region");
    });

    test("over another datasource's samples, it is partitioned over its own cells", () => {
        const spec = patchGridNodeSpec({
            id: "g",
            name: "patches",
            cells: "cells",
            x: "x",
            y: "y",
            partition: { kind: "samples", datasource: "other" },
            size: 200,
        });
        expect(spec.partition).toEqual({ kind: "samples", datasource: "cells" });
    });
});
