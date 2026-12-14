import { describe, expect, test } from "vitest";
import {
    getOwnerVisibleRows,
    isRowFilteredByOtherOwner,
    rowsInMask,
    scopeMaskOf,
    writeOwnerVisibility,
} from "@/lib/filterOwnership";

function toRows(rows: Uint32Array) {
    return Array.from(rows);
}

describe("filter ownership", () => {
    test("derives owner-visible rows from the current global filter without local filters", () => {
        const globalFilter = new Uint8Array([0, 0, 0]);

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0]),
            globalFilter,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 1, 2]);
    });

    test("treats global-only filters as external", () => {
        const globalFilter = new Uint8Array([0, 1, 0]);

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0, 2]),
            globalFilter,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 2]);
        expect(isRowFilteredByOtherOwner(1, globalFilter)).toBe(true);
    });

    test("keeps locally filtered rows visible to the owning chart", () => {
        const globalFilter = new Uint8Array([0, 1, 0]);
        const localFilter = new Uint8Array([0, 1, 0]);

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0, 2]),
            globalFilter,
            localFilter,
            localFilterIsActive: true,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 1, 2]);
        expect(isRowFilteredByOtherOwner(1, globalFilter, localFilter)).toBe(false);
    });

    test("hides rows filtered by both the owner and another filter", () => {
        const globalFilter = new Uint8Array([0, 2, 1, 1]);
        const localFilter = new Uint8Array([0, 1, 1, 0]);

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0]),
            globalFilter,
            localFilter,
            localFilterIsActive: true,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 2]);
        expect(isRowFilteredByOtherOwner(1, globalFilter, localFilter)).toBe(true);
        expect(isRowFilteredByOtherOwner(3, globalFilter, localFilter)).toBe(true);
    });

    test("treats local filter value 2 as chart-local exclusion", () => {
        const globalFilter = new Uint8Array([0, 2, 0]);
        const localFilter = new Uint8Array([0, 2, 0]);

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0, 2]),
            globalFilter,
            localFilter,
            localFilterIsActive: true,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 2]);
        expect(isRowFilteredByOtherOwner(1, globalFilter, localFilter)).toBe(false);
    });

    test("applies chart-scope predicates before ownership checks", () => {
        const globalFilter = new Uint8Array([0, 1, 0, 1]);
        const localFilter = new Uint8Array([0, 1, 0, 1]);
        const scopePredicate = (rowIndex: number) => rowIndex !== 1 && rowIndex !== 2;

        const ownerVisibleRows = getOwnerVisibleRows({
            aggregateRows: new Uint32Array([0, 2]),
            globalFilter,
            localFilter,
            localFilterIsActive: true,
            scopePredicate,
        });

        expect(toRows(ownerVisibleRows)).toEqual([0, 3]);
        expect(isRowFilteredByOtherOwner(1, globalFilter, localFilter, scopePredicate)).toBe(false);
    });
});

describe("writeOwnerVisibility", () => {
    // every combination of store count (0-2) and local state (0-3) per row, with scope and hidden rows
    const globalStates = [0, 1, 2];
    const localStates = [0, 1, 2, 3];
    const rows: [number, number][] = [];
    for (const g of globalStates) for (const l of localStates) rows.push([g, l]);
    const size = rows.length * 4;
    const globalFilter = new Uint8Array(size);
    const localFilter = new Uint8Array(size);
    const scopeMask = new Uint8Array(size);
    const hiddenMask = new Uint8Array(size);
    for (let i = 0; i < size; i++) {
        const [g, l] = rows[i % rows.length];
        globalFilter[i] = g;
        localFilter[i] = l;
        scopeMask[i] = i % 3 === 0 ? 0 : 1;
        hiddenMask[i] = i % 5 === 0 ? 1 : 0;
    }
    const scopePredicate = (i: number) => scopeMask[i] === 1;

    test.each([true, false])("shows the rows getOwnerVisibleRows lists (local filter active: %s)", (active) => {
        const expected = getOwnerVisibleRows({
            aggregateRows: new Uint32Array(0),
            globalFilter,
            localFilter,
            localFilterIsActive: active,
            scopePredicate,
        }).filter((i) => hiddenMask[i] === 0);
        const values = writeOwnerVisibility(new Float32Array(size), {
            globalFilter,
            localFilter,
            localFilterIsActive: active,
            scopeMask,
            hiddenMask,
        });
        const shown = [...values.keys()].filter((i) => values[i] === 1);
        expect(shown).toEqual([...expected]);
        expect(values.every((v) => v === 0 || v === 1)).toBe(true);
    });
});

describe("rowsInMask", () => {
    test("keeps the rows whose mask byte is set, in order", () => {
        const mask = new Uint8Array([1, 0, 1, 1, 0]);
        expect([...rowsInMask(new Uint32Array([4, 3, 2, 0]), mask)]).toEqual([3, 2, 0]);
        expect([...scopeMaskOf((i) => i % 2 === 0, 5)]).toEqual([1, 0, 1, 0, 1]);
    });
});
