import { describe, expect, test } from "vitest";
import { interleave, isEveryRow, markEveryRow } from "@/webgl/sharedPositions";

describe("shared positions", () => {
    test("rows are x, y, z then deck's zero low half; z is 0 in 2D; only the first n rows", () => {
        const x = new Float32Array([1, 2, 3]);
        const y = new Float32Array([4, 5, 6]);
        const z = new Float32Array([7, 8, 9]);
        expect(Array.from(interleave({ x, y, z, n: 2, version: "" }))).toEqual([1, 4, 7, 0, 0, 0, 2, 5, 8, 0, 0, 0]);
        expect(Array.from(interleave({ x, y, z: null, n: 1, version: "" }))).toEqual([1, 4, 0, 0, 0, 0]);
    });

    test("only row lists marked as every row may draw from them", () => {
        const rows = markEveryRow(new Uint32Array([0, 1, 2]));
        expect(isEveryRow(rows)).toBe(true);
        expect(isEveryRow(rows.subarray(1))).toBe(false);
        expect(isEveryRow([0, 1, 2])).toBe(false);
        expect(isEveryRow(null)).toBe(false);
    });
});
