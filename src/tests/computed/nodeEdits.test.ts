import { describe, expect, test } from "vitest";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec, outputTable } from "@/computed/computedSpec";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { editNodeParams, nodeEditRefusal } from "@/computed/nodeEdits";
import type { AnyComputedOp } from "@/computed/ops";
import { anchorScreenNodeSpec, anchorScreenOp } from "@/computed/ops/anchorScreen";
import { patchGridNodeSpec, patchGridOp } from "@/computed/ops/patchGrid";
import { zonalStatsNodeSpec, zonalStatsOp } from "@/computed/ops/zonalStats";

/** Value edits from the graph view's inspector, checked by the op's schema and the graph. */

const notUsed = (): never => {
    throw new Error("not used");
};
const env: InputEnv = { dataStore: notUsed, domainEnv: notUsed, loadColumn: notUsed, resolveFrame: notUsed };

const grid = patchGridNodeSpec({ id: "grid", name: "cells_patches", cells: "cells", x: "x", y: "y", size: 300 });
const stats = zonalStatsNodeSpec({
    id: "stats",
    regionsNode: "grid",
    table: "cells_patches",
    key: "patch_id",
    image: { region: "R", element: "imc" },
    channels: ["CD3", "CD8"],
    stats: ["median", "iqr"],
});
const screen = anchorScreenNodeSpec({
    id: "screen",
    table: "cells_patches",
    key: "patch_id",
    tableNode: "stats",
    name: "cells_patches_screen",
    anchor: { node: "stats", field: "imc_cd3_median" },
    features: ["imc_cd8_median"],
    filtered: false,
    permutations: 9,
});

/** MDV's own ops, as the app registers them. */
const ops = new Map<string, AnyComputedOp>([patchGridOp, zonalStatsOp, anchorScreenOp].map((op) => [op.name, op]));

function setup(...nodes: ComputedNodeSpec[]) {
    const runtime = new ComputedGraphRuntime(env, (id) => ops.get(id));
    runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
    return runtime;
}

const fields = (runtime: ComputedGraphRuntime, id: string) => {
    const spec = runtime.spec(id);
    return spec && outputTable(spec)?.columns.map((c) => c.field);
};

describe("editNodeParams", () => {
    test("a param edit applies, merged into the stored params, and the node's output is kept when its op has no output function", () => {
        const runtime = setup(grid);
        const before = runtime.spec("grid")?.output;
        expect(editNodeParams(runtime, "grid", { minCells: 5 })).toEqual({ ok: true });
        expect(runtime.spec("grid")?.params).toMatchObject({ size: 300, minCells: 5 });
        expect(runtime.spec("grid")?.output).toEqual(before);
    });

    test("an edit to a node run per sample keeps its partition, and the sample it reads", () => {
        const samples = { kind: "samples" as const, datasource: "cells" };
        const perSampleGrid = patchGridNodeSpec({
            id: "grid",
            name: "cells_patches",
            cells: "cells",
            x: "x",
            y: "y",
            size: 300,
            partition: samples,
        });
        const runtime = setup(perSampleGrid, { ...stats, partition: { ...samples, only: ["R"] } });
        expect(editNodeParams(runtime, "stats", { stats: ["mean"] }).ok).toBe(true);
        expect(runtime.spec("stats")?.partition).toEqual({ kind: "samples", datasource: "cells", only: ["R"] });
        expect(fields(runtime, "stats")).toEqual(["imc_cd3_mean", "imc_cd8_mean"]);
        expect(editNodeParams(runtime, "grid", { size: 200 }).ok).toBe(true);
        expect(runtime.spec("grid")?.partition).toEqual({ kind: "samples", datasource: "cells" });
    });

    test("changing zonal statistics' channels or stats rewrites the columns it writes", () => {
        const runtime = setup(grid, stats);
        const images = { imc: { channels: ["CD3", "CD8", "Ki-67"], acquiredArea: true } };
        expect(editNodeParams(runtime, "stats", { images }).ok).toBe(true);
        expect(fields(runtime, "stats")).toEqual([
            "imc_cd3_median",
            "imc_cd3_iqr",
            "imc_cd8_median",
            "imc_cd8_iqr",
            "imc_ki_67_median",
            "imc_ki_67_iqr",
        ]);
        expect(editNodeParams(runtime, "stats", { stats: ["mean"] }).ok).toBe(true);
        expect(fields(runtime, "stats")).toEqual(["imc_cd3_mean", "imc_cd8_mean", "imc_ki_67_mean"]);
        // the patch table offers what the node now makes
        expect(runtime.derived.get("cells_patches")?.columns.map((c) => c.field)).toContain("imc_ki_67_mean");
        const out = runtime.spec("stats")?.output;
        expect(out).toMatchObject({ kind: "datasource", name: "cells_patches", key: "patch_id" });
    });

    test("a coarser level names each column as a coarse preview, and its default label says so", () => {
        const runtime = setup(grid, stats);
        expect(editNodeParams(runtime, "stats", { level: 2 }).ok).toBe(true);
        const spec = runtime.spec("stats");
        const columns = spec?.output.kind === "datasource" ? spec.output.columns : [];
        expect(columns?.[0]).toMatchObject({
            field: "imc_cd3_median",
            name: "imc_cd3_median (coarse preview, pyramid level 2)",
        });
        expect(spec?.label).toBe("Zonal statistics of imc: CD3, CD8 (coarse preview)");
    });

    test("a label someone wrote is kept when the channels change", () => {
        const runtime = setup(grid, { ...stats, label: "T cells" });
        editNodeParams(runtime, "stats", { images: { imc: { channels: ["CD3"] } } });
        expect(runtime.spec("stats")?.label).toBe("T cells");
    });

    test("dropping a column another node reads through a port edge is refused, and the graph is unchanged", () => {
        const runtime = setup(grid, stats, screen);
        const before = runtime.spec("stats");
        const result = editNodeParams(runtime, "stats", { images: { imc: { channels: ["CD8"] } } });
        expect(result.ok).toBe(false);
        expect(!result.ok && result.error).toMatch(/imc_cd3_median/);
        expect(runtime.spec("stats")).toBe(before);
    });

    test("dropping a column a screen reads as a feature is refused; dropping one nothing reads is not", () => {
        const runtime = setup(grid, stats, screen);
        const before = runtime.spec("stats");
        // CD3 stays (the anchor), CD8 goes: the screen's feature imc_cd8_median with it
        const result = editNodeParams(runtime, "stats", { images: { imc: { channels: ["CD3"] } } });
        expect(result.ok).toBe(false);
        expect(!result.ok && result.error).toMatch(/screen.*imc_cd8_median/);
        expect(runtime.spec("stats")).toBe(before);
        // the IQRs are read by nothing
        expect(editNodeParams(runtime, "stats", { stats: ["median"] }).ok).toBe(true);
    });

    test("a param edited to undefined is left out again, so the op's own rule applies", () => {
        const runtime = setup(grid);
        expect(editNodeParams(runtime, "grid", { stride: 100 }).ok).toBe(true);
        expect(runtime.spec("grid")?.params.stride).toBe(100);
        expect(editNodeParams(runtime, "grid", { stride: undefined }).ok).toBe(true);
        expect(runtime.spec("grid")?.params).not.toHaveProperty("stride");
    });

    test("params the op's schema refuses are refused, saying which", () => {
        const runtime = setup(grid, stats);
        const before = runtime.spec("stats");
        const result = editNodeParams(runtime, "stats", { minSupportFraction: 2 });
        expect(result.ok).toBe(false);
        expect(!result.ok && result.error).toMatch(/minSupportFraction/);
        expect(runtime.spec("stats")).toBe(before);
        expect(editNodeParams(runtime, "stats", { stats: [] }).ok).toBe(false);
    });

    test("nodes saved by an older op version, or whose op is missing, can't be edited", () => {
        const runtime = setup(
            grid,
            { ...stats, opVersion: 1 },
            {
                id: "ghost",
                op: "noSuchOp",
                opVersion: 1,
                inputs: {},
                params: {},
                output: { kind: "value", type: "number" },
            },
        );
        expect(runtime.loadError).toBeUndefined();
        expect(nodeEditRefusal(runtime, "stats")).toMatch(/version 1/);
        expect(editNodeParams(runtime, "stats", { level: 1 }).ok).toBe(false);
        expect(nodeEditRefusal(runtime, "ghost")).toMatch(/noSuchOp/);
        expect(nodeEditRefusal(runtime, "grid")).toBeUndefined();
        expect(nodeEditRefusal(runtime, "nope")).toMatch(/nope/);
    });

    test("a screen's features are edited as a param", () => {
        const runtime = setup(grid, stats, screen);
        expect(editNodeParams(runtime, "screen", { features: ["imc_cd8_median", "imc_cd8_iqr"] }).ok).toBe(true);
        expect(runtime.spec("screen")?.params.features).toEqual(["imc_cd8_median", "imc_cd8_iqr"]);
    });
});
