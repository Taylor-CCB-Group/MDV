import { renderHook } from "@testing-library/react";
import { describe, expect, it } from "vitest";
import { useNewestAnswer } from "@/react/hooks/useNewestAnswer";

describe("useNewestAnswer", () => {
    it("applies a superseded answer while nothing newer has been, and drops one older than what was applied", () => {
        const { result } = renderHook(() => useNewestAnswer());
        const ask = result.current;
        const [first, second, third] = [ask(), ask(), ask()];
        const applied: string[] = [];

        first(() => applied.push("first")); // superseded, but the newest answer so far
        third(() => applied.push("third")); // lands before the second
        second(() => applied.push("second")); // older than the third: dropped
        expect(applied).toEqual(["first", "third"]);
    });

    it("keeps `ask` stable across renders", () => {
        const { result, rerender } = renderHook(() => useNewestAnswer());
        const ask = result.current;
        rerender();
        expect(result.current).toBe(ask);
    });

    it("applies nothing once unmounted", () => {
        const { result, unmount } = renderHook(() => useNewestAnswer());
        const apply = result.current();
        unmount();
        let applied = false;
        apply(() => {
            applied = true;
        });
        expect(applied).toBe(false);
    });
});
