import { afterEach, describe, expect, test, vi } from "vitest";
import { freshName, nameBase, uniqueName } from "@/computed/names";
import { distinctRandom } from "./distinctRandom";

afterEach(() => {
    vi.restoreAllMocks();
});

describe("names for new computed nodes and tables", () => {
    test("a fresh name is its base with a random part, one not taken here", () => {
        const seen: string[] = [];
        const name = freshName("cells_patches", (n) => {
            seen.push(n);
            return seen.length < 3;
        });
        expect(seen).toHaveLength(3);
        expect(name).toBe(seen[2]);
        for (const n of seen) expect(n).toMatch(/^cells_patches-\d[a-z0-9]{4}$/);
    });

    test("fresh names made apart differ", () => {
        distinctRandom();
        const names = new Set(Array.from({ length: 200 }, () => freshName("grid", () => false)));
        expect(names.size).toBe(200);
    });

    test("a name's base drops its random part, or an older copy's number", () => {
        expect(nameBase("cells_patches-3kf9q")).toBe("cells_patches");
        expect(nameBase("cells_patches_2")).toBe("cells_patches");
        expect(nameBase("cells_patches")).toBe("cells_patches");
        // a word after a hyphen is not a random part
        expect(nameBase("my-cells")).toBe("my-cells");
    });

    test("a unique name counts up from its base", () => {
        expect(uniqueName("a_grid", (n) => n === "a_grid")).toBe("a_grid_2");
        expect(uniqueName("a_grid", () => false)).toBe("a_grid");
    });
});
