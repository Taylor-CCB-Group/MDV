import { describe, expect, test } from "vitest";
import {
    moveTilePosition,
    positionOfRow,
    selectByKeyboard,
    selectTile,
} from "../../../../react/components/imageTable/imageTableSelection";

// display order is filtered and sorted, so positions and row indices differ
const order = new Uint32Array([40, 10, 30, 20, 50]);

describe("selectTile", () => {
    test("a plain click selects that row alone and becomes the anchor", () => {
        expect(selectTile({ order, position: 2, anchor: 10, current: [10, 20] })).toEqual({
            rows: [30],
            anchor: 30,
        });
    });

    test("uses row indices, not positions", () => {
        expect(selectTile({ order, position: 0, anchor: null, current: [] })?.rows).toEqual([40]);
    });

    test("ctrl or cmd toggles a row", () => {
        expect(selectTile({ order, position: 1, anchor: 40, current: [40], modifiers: { ctrlKey: true } })).toEqual({
            rows: [40, 10],
            anchor: 10,
        });
        expect(selectTile({ order, position: 1, anchor: 40, current: [40, 10], modifiers: { metaKey: true } })).toEqual(
            { rows: [40], anchor: 10 },
        );
    });

    test("shift selects the range from the anchor in display order, either direction", () => {
        expect(selectTile({ order, position: 3, anchor: 10, current: [10], modifiers: { shiftKey: true } })).toEqual({
            rows: [10, 30, 20],
            anchor: 10,
        });
        expect(selectTile({ order, position: 0, anchor: 30, current: [30], modifiers: { shiftKey: true } })).toEqual({
            rows: [40, 10, 30],
            anchor: 30,
        });
    });

    test("shift with ctrl adds the range to the selection", () => {
        const next = selectTile({
            order,
            position: 4,
            anchor: 20,
            current: [40],
            modifiers: { shiftKey: true, ctrlKey: true },
        });
        expect(next).toEqual({ rows: [40, 20, 50], anchor: 20 });
    });

    test("shift without a visible anchor acts as a plain click", () => {
        expect(selectTile({ order, position: 2, anchor: null, current: [], modifiers: { shiftKey: true } })).toEqual({
            rows: [30],
            anchor: 30,
        });
        // row 99 was filtered out since it was clicked
        expect(selectTile({ order, position: 2, anchor: 99, current: [99], modifiers: { shiftKey: true } })).toEqual({
            rows: [30],
            anchor: 30,
        });
    });

    test("a position outside the order selects nothing", () => {
        expect(selectTile({ order, position: 5, anchor: null, current: [] })).toBeNull();
        expect(selectTile({ order, position: -1, anchor: null, current: [] })).toBeNull();
    });
});

describe("moveTilePosition", () => {
    test("left and right step one tile, clamped to the ends", () => {
        expect(moveTilePosition(2, "ArrowRight", 3, 5)).toBe(3);
        expect(moveTilePosition(2, "ArrowLeft", 3, 5)).toBe(1);
        expect(moveTilePosition(0, "ArrowLeft", 3, 5)).toBe(0);
        expect(moveTilePosition(4, "ArrowRight", 3, 5)).toBe(4);
    });

    test("up and down step one grid row", () => {
        expect(moveTilePosition(1, "ArrowDown", 3, 10)).toBe(4);
        expect(moveTilePosition(4, "ArrowUp", 3, 10)).toBe(1);
        expect(moveTilePosition(8, "ArrowDown", 3, 10)).toBe(9);
        expect(moveTilePosition(1, "ArrowUp", 3, 10)).toBe(0);
    });

    test("home and end jump to the ends", () => {
        expect(moveTilePosition(4, "Home", 3, 10)).toBe(0);
        expect(moveTilePosition(4, "End", 3, 10)).toBe(9);
    });

    test("with no active tile, an arrow starts at the first", () => {
        expect(moveTilePosition(null, "ArrowDown", 3, 10)).toBe(0);
        expect(moveTilePosition(-1, "ArrowRight", 3, 10)).toBe(0);
    });

    test("other keys and an empty table do nothing", () => {
        expect(moveTilePosition(1, "a", 3, 10)).toBeNull();
        expect(moveTilePosition(1, "ArrowDown", 3, 0)).toBeNull();
    });
});

describe("selectByKeyboard", () => {
    test("moves the selection to one row", () => {
        expect(selectByKeyboard({ order, position: 3, anchor: 40 })).toEqual({ rows: [20], anchor: 20 });
    });

    test("with shift extends from the anchor", () => {
        expect(selectByKeyboard({ order, position: 3, anchor: 10, shiftKey: true })).toEqual({
            rows: [10, 30, 20],
            anchor: 10,
        });
    });

    test("with shift and no anchor yet, extends from the tile the move started at", () => {
        // e.g. row 10 was highlighted before the chart opened
        expect(selectByKeyboard({ order, position: 2, anchor: null, from: 1, shiftKey: true })).toEqual({
            rows: [10, 30],
            anchor: 10,
        });
    });

    test("with shift and no anchor or starting tile, selects one row", () => {
        expect(selectByKeyboard({ order, position: 0, anchor: null, from: null, shiftKey: true })).toEqual({
            rows: [40],
            anchor: 40,
        });
    });
});

test("positionOfRow finds a row in display order", () => {
    expect(positionOfRow(order, 20)).toBe(3);
    expect(positionOfRow(order, 99)).toBe(-1);
    expect(positionOfRow(order, null)).toBe(-1);
});
