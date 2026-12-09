import { describe, expect, test } from "vitest";
import {
    clampDockWidth,
    clampFloat,
    DEFAULT_PLACEMENT,
    DOCK_WIDTH,
    initialFloat,
    parsePlacement,
} from "@/react/inspector/placement";

describe("inspector placement", () => {
    test("a docked width stays between its limits and leaves the canvas room", () => {
        expect(clampDockWidth(100, 1400)).toBe(DOCK_WIDTH.min);
        expect(clampDockWidth(500, 1400)).toBe(500);
        expect(clampDockWidth(2000, 1400)).toBe(DOCK_WIDTH.max);
        // 900 wide: the canvas keeps 320
        expect(clampDockWidth(700, 900)).toBe(580);
        // too narrow for both: the inspector keeps its smallest width
        expect(clampDockWidth(400, 500)).toBe(DOCK_WIDTH.min);
    });

    test("a floating inspector stays inside the canvas", () => {
        const bounds = { width: 1000, height: 700 };
        expect(clampFloat({ x: 900, y: -40, width: 340, height: 500 }, bounds)).toEqual({
            x: 660,
            y: 0,
            width: 340,
            height: 500,
        });
        expect(clampFloat({ x: 10, y: 10, width: 100, height: 2000 }, bounds)).toEqual({
            x: 10,
            y: 0,
            width: 280,
            height: 700,
        });
    });

    test("first floats at the top right, as wide as it was docked", () => {
        expect(initialFloat({ width: 1200, height: 800 }, 360)).toEqual({ x: 828, y: 12, width: 360, height: 640 });
        expect(initialFloat({ width: 1200, height: 500 }, 360).height).toBe(476);
    });

    test("reads what was stored, and falls back on anything it does not understand", () => {
        const rect = { x: 1, y: 2, width: 300, height: 400 };
        expect(parsePlacement(JSON.stringify({ floating: true, width: 420, rect }))).toEqual({
            floating: true,
            width: 420,
            rect,
        });
        expect(parsePlacement(null)).toBe(DEFAULT_PLACEMENT);
        expect(parsePlacement("not json")).toBe(DEFAULT_PLACEMENT);
        expect(parsePlacement(JSON.stringify({ floating: "yes", width: "wide", rect: { x: 1 } }))).toEqual({
            floating: false,
            width: DEFAULT_PLACEMENT.width,
            rect: undefined,
        });
    });
});
