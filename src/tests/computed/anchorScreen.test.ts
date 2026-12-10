import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import { z } from "zod/v4";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import { type DerivedTable, isDerivedTable } from "@/computed/derivedTable";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import { columnValues, type InputEnv, type ResolvedInputs } from "@/computed/inputs";
import { type AnyComputedOp, defineOp } from "@/computed/ops";
import { AnchorScreenParamsSchema, anchorScreenNodeSpec, anchorScreenRequest } from "@/computed/ops/anchorScreen";
import { anchorScreenCompute, screenRowKey } from "@/computed/ops/anchorScreenCompute";
import type DataStore from "@/datastore/DataStore";
import { identityFrame } from "@/spatial_stats/analysisFrame";
import { stubWorker } from "../datastore/dimensionHarness";

/**
 * The anchor screen as a node: it reads columns of a derived table that two nodes write, by name
 * through its edge, follows the table's filter by key, and outputs the long table.
 */

/** Regions r0…r(n−1) in two samples, anchor `a` = i. */
const regionsOp = defineOp({
    id: "regions",
    version: 1,
    params: z.object({ n: z.number().int() }),
    run: {
        main: async (_ctx, _inputs, { n }): Promise<DerivedTable> => ({
            size: n,
            columns: {
                id: Array.from({ length: n }, (_, i) => `r${i}`),
                sample: Array.from({ length: n }, (_, i) => (i % 2 ? "B" : "A")),
                a: Float64Array.from({ length: n }, (_, i) => i),
            },
        }),
    },
});

/** Features of the regions it reads, joined on `id`: `up` rises with `a`, `down` falls. */
const featuresOp = defineOp({
    id: "features",
    version: 1,
    params: z.object({}),
    run: {
        main: async (_ctx, inputs): Promise<DerivedTable> => {
            const v = inputs.regions;
            if (v?.kind !== "node") throw new Error("no regions");
            const t = v.value;
            if (!isDerivedTable(t) || !t.columns.a || !t.columns.id) throw new Error("regions are not a table");
            const a = Array.from(t.columns.a, Number);
            return {
                size: t.size,
                columns: {
                    id: t.columns.id,
                    up: Float64Array.from(a, (x) => x * x),
                    down: Float64Array.from(a, (x) => -x),
                },
            };
        },
    },
});

/** Another writer of the table, whose columns the screen does not read: it fails. */
const brokenOp = defineOp({
    id: "broken",
    version: 1,
    params: z.object({}),
    run: {
        main: async (): Promise<DerivedTable> => {
            throw new Error("broken writer");
        },
    },
});

/** The real screen, on the main thread (the app runs it in the compute worker). */
const screenOp = defineOp({
    id: "anchorScreen",
    version: 1,
    params: AnchorScreenParamsSchema,
    run: {
        main: async (_ctx, inputs, params) => anchorScreenCompute(anchorScreenRequest(inputs, params)),
    },
});

const nodes = (filtered = false): ComputedNodeSpec[] => [
    {
        id: "regions",
        op: "regions",
        opVersion: 1,
        inputs: {},
        params: { n: 8 },
        output: {
            kind: "datasource",
            name: "tbl",
            key: "id",
            columns: [
                { field: "id", datatype: "unique" },
                { field: "sample", datatype: "text" },
                { field: "a", datatype: "double" },
            ],
        },
    },
    {
        id: "features",
        op: "features",
        opVersion: 1,
        inputs: { regions: { kind: "node", node: "regions" } },
        params: {},
        output: {
            kind: "datasource",
            name: "tbl",
            key: "id",
            columns: [
                { field: "up", datatype: "double" },
                { field: "down", datatype: "double" },
            ],
        },
    },
    anchorScreenNodeSpec({
        id: "screen",
        table: "tbl",
        tableNode: "features",
        name: "screen",
        anchor: "a",
        features: ["up", "down"],
        samples: "sample",
        filtered,
        permutations: 99,
    }),
];

class FakeHost implements DerivedDataSourceHost {
    stores = new Map<string, DataStore>();
    derivedDataStore(name: string) {
        return this.stores.get(name);
    }
    addDerivedDataSource(store: DataStore) {
        this.stores.set(store.name, store);
    }
    removeDerivedDataSource(name: string) {
        this.stores.delete(name);
    }
    async replaceDataStore(name: string, store: DataStore) {
        this.stores.set(name, store);
    }
}

let project: ProjectComputed | undefined;
beforeEach(() => stubWorker());
afterEach(() => {
    project?.dispose();
    vi.unstubAllGlobals();
});

const broken: ComputedNodeSpec = {
    id: "broken",
    op: "broken",
    opVersion: 1,
    inputs: { regions: { kind: "node", node: "regions" } },
    params: {},
    output: { kind: "datasource", name: "tbl", key: "id", columns: [{ field: "other", datatype: "double" }] },
};

function setup(filtered = false, extra: ComputedNodeSpec[] = []) {
    const host = new FakeHost();
    const env: InputEnv = {
        dataStore: (name) => {
            const s = host.stores.get(name);
            if (!s) throw new Error(`no ${name}`);
            return s;
        },
        domainEnv: () => {
            throw new Error("not used");
        },
        loadColumn: async () => {
            throw new Error("not used");
        },
        resolveFrame: async () => identityFrame("µm"),
    };
    const ops = new Map<string, AnyComputedOp>([regionsOp, featuresOp, screenOp, brokenOp].map((o) => [o.id, o]));
    for (const op of ops.values()) op.cache.clear();
    const runtime = new ComputedGraphRuntime(env, (id) => ops.get(id));
    runtime.load({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [...nodes(filtered), ...extra] });
    project = new ProjectComputed(runtime, host);
    return { runtime, host, project };
}

const until = (fn: () => boolean) =>
    vi.waitFor(() => {
        if (!fn()) throw new Error("not yet");
    });

/** Row i's value of `field`: text as its string, numbers as stored. */
const cell = (store: DataStore | undefined, field: string, i: number) => {
    const c = store?.columnIndex[field];
    if (!c) return undefined;
    return c.datatype === "double" || c.datatype === "integer" ? c.data?.[i] : String(c.getValue(i));
};

/** ρ by row key. */
function rhos(store: DataStore | undefined) {
    const out: Record<string, number> = {};
    if (!store) return out;
    for (let i = 0; i < store.size; i++) out[String(cell(store, "row", i))] = Number(cell(store, "rho", i));
    return out;
}

describe("anchor screen node", () => {
    test("screens a joined table's columns per sample", async () => {
        const { host, project } = setup();
        await project.acquire("screen").binding.ready;
        const store = host.stores.get("screen");
        expect(store?.size).toBe(4);
        expect(rhos(store)).toEqual({ "A|up": 1, "A|down": -1, "B|up": 1, "B|down": -1 });
        // the patch table itself was never registered: the screen read its writers' results
        expect(host.stores.has("tbl")).toBe(false);
        expect(cell(store, "p", 0)).toBeGreaterThan(0);
        expect(cell(store, "skip", 0)).toBe("none");
    });

    test("a writer of the table whose columns the screen does not read cannot fail it", async () => {
        const { host, project } = setup(false, [broken]);
        // the table's binding follows every writer, the broken one included
        const table = project.acquire("tbl");
        await table.binding.ready;
        expect(table.binding.status).toBe("error");
        await project.acquire("screen").binding.ready;
        expect(rhos(host.stores.get("screen"))).toEqual({ "A|up": 1, "A|down": -1, "B|up": 1, "B|down": -1 });
    });

    test("a screen that follows the table's filter reruns on the regions it passes", async () => {
        const { host, project } = setup(true);
        const table = project.acquire("tbl");
        await table.binding.ready;
        await project.acquire("screen").binding.ready;
        expect(cell(host.stores.get("screen"), "n_finite", 0)).toBe(4);
        // filter out r0 and r2 (sample A)
        const tbl = host.stores.get("tbl");
        if (!tbl) throw new Error("no table");
        tbl.filterArray[0] = 1;
        tbl.filterArray[2] = 1;
        tbl.filterSize = tbl.size - 2;
        tbl._callListeners("filtered");
        const nFinite = () => {
            const screen = host.stores.get("screen");
            const n = Array.from({ length: screen?.size ?? 0 }, (_, i) => [
                String(cell(screen, "row", i)),
                cell(screen, "n_finite", i),
            ]);
            return Object.fromEntries(n);
        };
        // sample A now has 2 regions, B still 4
        await until(() => nFinite()["A|up"] === 2);
        expect(nFinite()).toEqual({ "A|up": 2, "A|down": 2, "B|up": 4, "B|down": 4 });
    });

    test("filtered rows need a node that follows filters", () => {
        const spec = anchorScreenNodeSpec({
            id: "s",
            table: "tbl",
            tableNode: "features",
            name: "s",
            anchor: "a",
            features: ["up"],
            filtered: true,
        });
        expect(spec.live).toEqual({ filters: "follow" });
        expect(spec.inputs.rows).toEqual({ kind: "rows", datasource: "tbl", rows: "filtered" });
    });

    test("filtered rows are matched to the values by key, whatever order the table is in", () => {
        const keys = ["r3", "r1", "r0", "r2"];
        const inputs: ResolvedInputs = {
            anchor: {
                kind: "columns",
                key: "a",
                size: 4,
                columns: [{ field: "a", values: Float64Array.from([30, 10, 0, 20]) }],
                rowKeys: keys,
            },
            features: {
                kind: "columns",
                key: "f",
                size: 4,
                columns: [{ field: "up", values: Float64Array.from([3, 1, 0, 2]) }],
                rowKeys: keys,
            },
            rows: { kind: "rows", key: "r", all: false, keys: new Set(["r2", "r1"]) },
        };
        const request = anchorScreenRequest(inputs, AnchorScreenParamsSchema.parse({}));
        expect(Array.from(request.anchor)).toEqual([10, 20]);
        expect(Array.from(request.features[0].values)).toEqual([1, 2]);
    });

    test("a blank text value is missing, not a measured zero", () => {
        const inputs: ResolvedInputs = {
            anchor: { kind: "columns", key: "a", size: 3, columns: [{ field: "a", values: ["1", " ", "3"] }] },
            features: { kind: "columns", key: "f", size: 3, columns: [{ field: "f", values: ["0", "", "2.5"] }] },
        };
        const request = anchorScreenRequest(inputs, AnchorScreenParamsSchema.parse({}));
        expect(Array.from(request.anchor)).toEqual([1, Number.NaN, 3]);
        expect(Array.from(request.features[0].values)).toEqual([0, Number.NaN, 2.5]);
    });

    test("row keys tell apart pairs whose names hold the separator", () => {
        expect(screenRowKey("A", "up")).toBe("A|up");
        expect(screenRowKey("A|B", "C")).not.toBe(screenRowKey("A", "B|C"));
        expect(screenRowKey("A\\", "B")).not.toBe(screenRowKey("A", "\\|B"));
    });

    test("a stored text column of one string per row is read one value per row", async () => {
        const { host, project } = setup();
        await project.acquire("screen").binding.ready;
        const store = host.stores.get("screen");
        const column = store?.columnIndex.row;
        if (!store || !column?.data) throw new Error("no row column");
        expect(column.datatype).toBe("unique");
        const rows = Array.from({ length: store.size }, (_, i) => String(column.getValue(i)));
        expect(columnValues({ ...column, data: column.data })).toEqual(rows);
        expect(rows).toContain("A|up");
    });
});
