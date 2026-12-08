import { describe, expect, test } from "vitest";
import {
    crossPcfFollowPatch,
    interactionSourcesInto,
    legacyInteractionRow,
    matchCategory,
} from "@/spatial_stats/legacyInteractions";

const types = ["B cells", "Blood vessels", "CD8 T cells", "Neutrophils"];
const regions = ["ROI_1", "ROI_2"];

describe("legacy interactions → cross-PCF", () => {
    test("a row names the pair, anchor first, and its region becomes the domain", () => {
        expect(crossPcfFollowPatch({ a: "CD8 T cells", b: "Neutrophils", pivot: "ROI_2" }, types, regions)).toEqual({
            pairs: [{ a: "CD8 T cells", b: "Neutrophils" }],
            domain_source: { kind: "region", region: "ROI_2" },
        });
    });

    test("a pivot that is not a region (a condition) leaves the domain alone", () => {
        const patch = crossPcfFollowPatch({ a: "B cells", b: "B cells", pivot: "DAD" }, types, regions);
        expect(patch).toEqual({ pairs: [{ a: "B cells", b: "B cells" }] });
        expect(
            crossPcfFollowPatch({ a: "B cells", b: "B cells", pivot: "ROI_1" }, types, undefined),
        ).not.toHaveProperty("domain_source");
    });

    test("labels match the chart's type column ignoring case, and are written as the chart spells them", () => {
        expect(matchCategory(types, "Blood Vessels")).toBe("Blood vessels");
        expect(
            crossPcfFollowPatch({ a: "Blood Vessels", b: "b cells", pivot: "ROI_1" }, types, regions)?.pairs,
        ).toEqual([{ a: "Blood vessels", b: "B cells" }]);
    });

    test("a pair the chart's type column lacks changes nothing", () => {
        expect(crossPcfFollowPatch({ a: "Platelets", b: "B cells", pivot: "ROI_1" }, types, regions)).toBeUndefined();
    });

    test("a numeric pivot names a region by its key", () => {
        expect(crossPcfFollowPatch({ a: "B cells", b: "B cells", pivot: 2 }, types, ["1", "2"])).toEqual({
            pairs: [{ a: "B cells", b: "B cells" }],
            domain_source: { kind: "region", region: "2" },
        });
    });
});

describe("legacy interaction tables linked into a datasource", () => {
    const link = { interaction_columns: ["Cell Type 1", "Cell Type 2", "Cell Type"], pivot_column: "ROI" };
    const interactions = {
        name: "interactions",
        links: { cells: { interactions: { ...link, is_single_region: true } } },
    };
    const other = { name: "summary", links: { genes: { interactions: link } } };
    const unlinked = { name: "cells", links: undefined };
    const broken = { name: "broken", links: { cells: { interactions: { pivot_column: "ROI" } } } };

    test("finds each table whose links name the datasource", () => {
        expect(interactionSourcesInto([interactions, other, unlinked], "cells")).toEqual([
            { dataStore: interactions, link: { ...link, is_single_region: true } },
        ]);
        expect(interactionSourcesInto([interactions, other], "genes").map((s) => s.dataStore)).toEqual([other]);
    });

    test("skips a link without its interaction columns", () => {
        expect(interactionSourcesInto([broken], "cells")).toEqual([]);
    });
});

describe("reading a highlighted legacy row", () => {
    test("types need labels; a number reads as its string", () => {
        expect(legacyInteractionRow("B cells", "Neutrophils", 2)).toEqual({
            a: "B cells",
            b: "Neutrophils",
            pivot: "2",
        });
        // an out-of-range category code reads as undefined
        expect(legacyInteractionRow(undefined, "Neutrophils", "ROI_1")).toBeUndefined();
    });

    test("a pivot without a label names no region, but the pair still follows", () => {
        const row = legacyInteractionRow("B cells", "Neutrophils", undefined);
        expect(row).toEqual({ a: "B cells", b: "Neutrophils", pivot: undefined });
        expect(row && crossPcfFollowPatch(row, types, regions)).toEqual({
            pairs: [{ a: "B cells", b: "Neutrophils" }],
        });
    });
});
