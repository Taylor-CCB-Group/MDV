import { describe, expect, it } from "vitest";
import { computeColumnHistogram } from "@/react/utils/histogram";

function column(values: number[]) {
    const data = new SharedArrayBuffer(values.length * Float32Array.BYTES_PER_ELEMENT);
    new Float32Array(data).set(values);
    return { data, arrayType: "float32" as const, byteOffset: 0, length: values.length };
}

describe("computeColumnHistogram", () => {
    it("bins values over [min, max], putting max in the last bin and leaving out NaN", () => {
        const histogram = computeColumnHistogram({ ...column([0, 1, 2.5, 4, Number.NaN]), min: 0, max: 4, bins: 4 });
        expect(histogram).toEqual([1, 1, 1, 1]);
    });

    it("reads only the column's own slice of the buffer", () => {
        const { data } = column([9, 1, 3, 9]);
        const histogram = computeColumnHistogram({
            data,
            arrayType: "float32",
            byteOffset: Float32Array.BYTES_PER_ELEMENT,
            length: 2,
            min: 0,
            max: 4,
            bins: 2,
        });
        expect(histogram).toEqual([1, 1]);
    });

    it("puts every row of a constant column in the last bin", () => {
        const histogram = computeColumnHistogram({ ...column([5, 5, 5]), min: 5, max: 5, bins: 3 });
        expect(histogram).toEqual([0, 0, 3]);
    });
});
