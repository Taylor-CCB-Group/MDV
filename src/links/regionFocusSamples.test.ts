import { describe, expect, test, vi } from "vitest";
import { RegionFocusStore } from "./regionFocus";
import {
    findSamplesTable,
    linkRegionFocusToSamples,
    REGION_FOCUS_HIGHLIGHT_SOURCE,
    regionsForRows,
    rowsForRegions,
} from "./regionFocusSamples";

const regions = { region_field: "region", all_regions: { r1: {}, r2: {}, r3: {} } };

function regionColumn(labels: string[]) {
    const values = [...new Set(labels)];
    return { datatype: "text", values, data: new Uint8Array(labels.map((label) => values.indexOf(label))) };
}

function makeStore(name: string, extra: Record<string, unknown> = {}) {
    const listeners = new Map<string, (type: string, data: { indexes?: number[]; source?: unknown }) => void>();
    let highlighted: number[] = [];
    return {
        name,
        columnIndex: {} as Record<string, ReturnType<typeof regionColumn> | undefined>,
        links: undefined as Record<string, unknown> | undefined,
        regions: undefined as typeof regions | undefined,
        addListener: (id: string, listener: (type: string, data: { indexes?: number[]; source?: unknown }) => void) =>
            listeners.set(id, listener),
        removeListener: (id: string) => listeners.delete(id),
        dataHighlighted: vi.fn((indexes: number[], source: unknown) => {
            highlighted = [...indexes].sort((a, b) => a - b);
            for (const listener of listeners.values()) listener("data_highlighted", { indexes: highlighted, source });
        }),
        getHighlightedData: () => highlighted,
        listenerCount: () => listeners.size,
        ...extra,
    };
}

describe("findSamplesTable", () => {
    test("is a linked datasource with a category column named like the region column", () => {
        const cells = makeStore("cells", { regions, links: { samples: { index: "region" } } });
        const samples = makeStore("samples");
        samples.columnIndex.region = regionColumn(["r1", "r2"]);
        const other = makeStore("genes");
        expect(findSamplesTable(cells, [cells, samples, other])?.dataStore).toBe(samples);
    });

    test("is linked either way", () => {
        const cells = makeStore("cells", { regions });
        const samples = makeStore("samples", { links: { cells: { valueset: {} } } });
        samples.columnIndex.region = regionColumn(["r1"]);
        expect(findSamplesTable(cells, [cells, samples])?.dataStore).toBe(samples);
    });

    test("is none without a link, a category column, or with more than one candidate", () => {
        const cells = makeStore("cells", { regions, links: { a: {}, b: {} } });
        const a = makeStore("a");
        a.columnIndex.region = regionColumn(["r1"]);
        const unlinked = makeStore("unlinked");
        unlinked.columnIndex.region = regionColumn(["r1"]);
        expect(findSamplesTable(cells, [cells, a, unlinked])?.dataStore).toBe(a);
        const b = makeStore("b");
        b.columnIndex.region = regionColumn(["r1"]);
        expect(findSamplesTable(cells, [cells, a, b])).toBeUndefined();
        const numeric = makeStore("numeric");
        numeric.columnIndex.region = { ...regionColumn(["r1"]), datatype: "double" };
        expect(findSamplesTable(cells, [cells, numeric])).toBeUndefined();
    });
});

describe("rows and regions", () => {
    const column = regionColumn(["r2", "r1", "r3", "r1"]);

    test("the rows of some regions, in row order", () => {
        expect(rowsForRegions(column, ["r1", "r2"])).toEqual([0, 1, 3]);
        expect(rowsForRegions(column, ["nowhere"])).toEqual([]);
    });

    test("the regions of some rows, once each, leaving out ones the cells don't have", () => {
        expect(regionsForRows(column, [1, 3, 0], ["r1", "r2"])).toEqual(["r1", "r2"]);
        expect(regionsForRows(column, [2], ["r1", "r2"])).toEqual([]);
    });
});

describe("linkRegionFocusToSamples", () => {
    function setUp() {
        const cells = makeStore("cells", { regions, links: { samples: {} } });
        const samples = makeStore("samples");
        samples.columnIndex.region = regionColumn(["r1", "r2", "r3"]);
        const store = new RegionFocusStore();
        const loadColumn = vi.fn(async () => {});
        const unlink = linkRegionFocusToSamples([cells, samples], loadColumn, store);
        return { cells, samples, store, unlink };
    }
    const settle = () => new Promise((resolve) => setTimeout(resolve, 0));

    test("highlighting sample rows focuses their regions", async () => {
        const { samples, store, unlink } = setUp();
        samples.dataHighlighted([2, 0], null);
        await settle();
        expect(store.get("cells")).toEqual(["r1", "r3"]);
        unlink();
    });

    test("the same regions highlighted in another order keep their slots", async () => {
        const { samples, store, unlink } = setUp();
        store.set("cells", ["r3", "r1"]);
        await settle();
        samples.dataHighlighted([0, 2], null);
        await settle();
        expect(store.get("cells")).toEqual(["r3", "r1"]);
        unlink();
    });

    test("focusing regions highlights their sample rows, marked as the focus's own", async () => {
        const { samples, store, unlink } = setUp();
        store.set("cells", ["r2"]);
        await settle();
        expect(samples.dataHighlighted).toHaveBeenLastCalledWith([1], REGION_FOCUS_HIGHLIGHT_SOURCE);
        // and that highlight doesn't come back as a focus
        expect(store.get("cells")).toEqual(["r2"]);
        unlink();
    });

    test("unlinking stops both ways", async () => {
        const { samples, store, unlink } = setUp();
        unlink();
        expect(samples.listenerCount()).toBe(0);
        store.set("cells", ["r2"]);
        await settle();
        expect(samples.dataHighlighted).not.toHaveBeenCalled();
    });
});
