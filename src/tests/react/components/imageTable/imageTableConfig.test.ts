import { describe, expect, test } from "vitest";
import { ImageTableConfigSchema } from "@/charts/schemas/ChartConfigSchema";
import {
    adaptImageTableConfig,
    type SavedImageTableConfig,
} from "../../../../react/components/imageTable/imageTableConfig";

const query = { type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 1 };

function saved(extra: Partial<SavedImageTableConfig> = {}): SavedImageTableConfig {
    return {
        id: "images",
        type: "image_table_chart",
        title: "ROIs",
        legend: "",
        size: [400, 300],
        param: ["roi"],
        ...extra,
    };
}

describe("adaptImageTableConfig", () => {
    test("gives every setting a value, so the observable config tracks it", () => {
        const config = adaptImageTableConfig(saved({ image_set: "rois" }));
        expect(config).toMatchObject({
            margins: { top_bottom: 10, left_right: 10 },
            image_width: null,
            image_aspect_ratio: null,
            image_label: null,
            image_title: null,
            sortBy: null,
            sortOrder: true,
            pixelated: false,
            color_overlay: 0,
        });
        // the chart's copy keeps them: undefined values would be dropped
        const copied = JSON.parse(JSON.stringify(config));
        for (const key of ["image_width", "image_label", "sortBy", "sortOrder", "pixelated"]) {
            expect(Object.hasOwn(copied, key)).toBe(true);
        }
    });

    test("keeps saved settings, and doesn't change the saved config", () => {
        const original = saved({ image_label: "group", sortOrder: false, margins: { top_bottom: 4, left_right: 2 } });
        const before = structuredClone(original);
        const config = adaptImageTableConfig(original);
        expect(config).toMatchObject({
            image_label: "group",
            sortOrder: false,
            margins: { top_bottom: 4, left_right: 2 },
        });
        expect(original).toEqual(before);
    });

    test("moves linked columns saved under `queries` onto the keys their methods set", () => {
        const config = adaptImageTableConfig(
            saved({
                image_label: "gene_a",
                sortBy: "score",
                queries: { setImageLabel: query, setImageTitle: query, sortBy: query },
            }),
        );
        expect(config).toMatchObject({ image_label: query, image_title: query, sortBy: query });
        expect(config).not.toHaveProperty("queries");
    });

    test("drops entries that record no active query", () => {
        const config = adaptImageTableConfig(saved({ sortBy: "score", queries: { sortBy: null } }));
        expect(config.sortBy).toBe("score");
        expect(config).not.toHaveProperty("queries");
    });

    test("leaves other query entries alone", () => {
        const config = adaptImageTableConfig(saved({ queries: { setImageLabel: query, someOtherMethod: query } }));
        expect(config.image_label).toEqual(query);
        expect(config).toHaveProperty("queries", { someOtherMethod: query });
    });
});

describe("ImageTableConfigSchema", () => {
    // the forms configs have been saved in
    const forms: Record<string, Partial<SavedImageTableConfig>> = {
        "mdvtools get_image_plot": { image_set: "rois" },
        "the add-chart dialog": { images: { image_set: "rois" }, sortBy: null, image_title: null },
        "a url in the chart": { images: { base_url: "/images/pcf", type: "png" }, image_width: 300 },
        "a linked label saved by the old decorator": { image_set: "rois", queries: { setImageLabel: query } },
    };

    for (const [name, form] of Object.entries(forms)) {
        test(`accepts ${name}, saved and adapted`, () => {
            const config = saved(form);
            expect(ImageTableConfigSchema.safeParse(config).success).toBe(true);
            expect(ImageTableConfigSchema.safeParse(adaptImageTableConfig(config)).success).toBe(true);
        });
    }
});
