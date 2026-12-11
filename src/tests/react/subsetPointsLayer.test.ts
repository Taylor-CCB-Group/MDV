import type { PickingInfo } from "@deck.gl/core";
import { ScatterplotLayer } from "@deck.gl/layers";
import type { MjolnirKeyEvent } from "mjolnir.js";
import { describe, expect, test } from "vitest";
import { subsetPointsLayer } from "@/react/components/subsetPointsLayer";
import { markEveryRow } from "@/webgl/sharedPositions";

const pick = (index: number): PickingInfo => ({
    color: null,
    layer: null,
    index,
    picked: index >= 0,
    x: 0,
    y: 0,
    pixelRatio: 1,
});

/** Any event will do: the handlers only pass it on. */
function anEvent(): MjolnirKeyEvent {
    const element = document.createElement("div");
    return {
        type: "keyup",
        key: "x",
        srcEvent: new KeyboardEvent("keyup"),
        target: element,
        rootElement: element,
        handled: false,
        stopPropagation: () => {},
        stopImmediatePropagation: () => {},
    };
}

/** The index the parent layer's click handler receives for a click on `subset`'s point `at`. */
function clickedIndex(data: Uint32Array, at: number) {
    let received = Number.NaN;
    const parent = new ScatterplotLayer({
        id: "points",
        data,
        onClick: (info) => {
            received = info.index;
        },
    });
    // visible rows [2, 4]: a grid cell showing both of them
    const subset = subsetPointsLayer(parent, { rows: new Uint32Array([2, 4]), positions: new Uint32Array([0, 1]) }, []);
    subset.props.onClick?.(pick(at), anEvent());
    return received;
}

describe("subsetPointsLayer picks", () => {
    test("name the row itself when the parent draws every row", () => {
        expect(clickedIndex(markEveryRow(new Uint32Array([0, 1, 2, 3, 4])), 1)).toBe(4);
    });

    test("name the row's position when the parent draws a list of rows", () => {
        expect(clickedIndex(new Uint32Array([2, 4]), 1)).toBe(1);
    });

    test("leave a miss as a miss", () => {
        expect(clickedIndex(markEveryRow(new Uint32Array([0, 1, 2, 3, 4])), -1)).toBe(-1);
    });
});
