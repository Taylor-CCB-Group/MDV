import { describe, expect, test } from "vitest";
import {
    computeTileLayout,
    DEFAULT_IMAGE_WIDTH,
    firstVisiblePosition,
    imageBaseUrl,
    imageUrl,
    resolveAspectRatio,
    resolveImageSource,
    resolvePreferredWidth,
    scrollTopForPosition,
} from "../../../../react/components/imageTable/imageTableLayout";

describe("resolveAspectRatio", () => {
    test("a configured ratio wins over a measured image", () => {
        expect(resolveAspectRatio(2, { width: 100, height: 100 })).toBe(2);
    });

    test("uses the measured image when none is configured", () => {
        expect(resolveAspectRatio(undefined, { width: 300, height: 150 })).toBe(2);
    });

    test("falls back to square when no image has loaded", () => {
        expect(resolveAspectRatio(undefined, null)).toBe(1);
        expect(resolveAspectRatio(null, { width: 0, height: 0 })).toBe(1);
        expect(resolveAspectRatio(Number.NaN, undefined)).toBe(1);
    });
});

describe("resolvePreferredWidth", () => {
    test("configured, then measured, then the default", () => {
        expect(resolvePreferredWidth(120, { width: 300, height: 300 })).toBe(120);
        expect(resolvePreferredWidth(undefined, { width: 300, height: 300 })).toBe(300);
        expect(resolvePreferredWidth(undefined, null)).toBe(DEFAULT_IMAGE_WIDTH);
        expect(resolvePreferredWidth(0, null)).toBe(DEFAULT_IMAGE_WIDTH);
    });
});

describe("computeTileLayout", () => {
    const margins = { top_bottom: 10, left_right: 10 };

    test("shrinks tiles so a whole number fit the width", () => {
        const layout = computeTileLayout({ containerWidth: 1000, preferredWidth: 200, aspectRatio: 1, margins });
        expect(layout.columns).toBe(5);
        expect(layout.imageWidth).toBe(188);
        // the last tile ends inside the container
        expect(layout.leftMargin + layout.columns * layout.columnPitch).toBeLessThanOrEqual(1000);
        expect(layout.imageHeight).toBe(188);
        expect(layout.rowHeight).toBe(198);
    });

    test("keeps the preferred size when it fits exactly", () => {
        // 10 + 4 * (100 + 10) = 450
        const layout = computeTileLayout({ containerWidth: 450, preferredWidth: 100, aspectRatio: 2, margins });
        expect(layout.columns).toBe(4);
        expect(layout.imageWidth).toBe(100);
        expect(layout.imageHeight).toBe(50);
    });

    test("one tile fills a container narrower than a tile", () => {
        const layout = computeTileLayout({ containerWidth: 150, preferredWidth: 200, aspectRatio: 1, margins });
        expect(layout.columns).toBe(1);
        expect(layout.imageWidth).toBe(130);
    });

    test("draws one tile at the preferred size before the container has a width", () => {
        const layout = computeTileLayout({ containerWidth: 0, preferredWidth: 64, aspectRatio: 1, margins });
        expect(layout.columns).toBe(1);
        expect(layout.imageWidth).toBe(64);
    });

    test("makes room above the image for a label", () => {
        const layout = computeTileLayout({
            containerWidth: 1000,
            preferredWidth: 240,
            aspectRatio: 1,
            margins,
            hasLabel: true,
        });
        expect(layout.labelSize).toBe(Math.round(layout.imageHeight / 12));
        expect(layout.topMargin).toBe(layout.labelSize + 4);
        expect(layout.rowHeight).toBe(layout.imageHeight + layout.topMargin);
    });

    test("labels have a minimum size", () => {
        const layout = computeTileLayout({
            containerWidth: 1000,
            preferredWidth: 40,
            aspectRatio: 1,
            margins,
            hasLabel: true,
        });
        expect(layout.labelSize).toBe(12);
        expect(layout.topMargin).toBe(16);
    });

    test("uses default margins when none are given", () => {
        const layout = computeTileLayout({ containerWidth: 1000, preferredWidth: 200, aspectRatio: 1 });
        expect(layout.leftMargin).toBe(10);
        expect(layout.topMargin).toBe(10);
    });
});

describe("scroll position", () => {
    test("round-trips the first visible tile across a change of columns", () => {
        // 4 per row, rows 100px: scrolled to row 3 shows tile 12 first
        const position = firstVisiblePosition(350, 100, 4);
        expect(position).toBe(12);
        // with 3 per row and 80px rows, tile 12 is at the top of row 4
        expect(scrollTopForPosition(position, 80, 3)).toBe(320);
    });

    test("is 0 for a table without rows yet", () => {
        expect(firstVisiblePosition(100, 0, 3)).toBe(0);
    });
});

describe("image locations", () => {
    const imageSets = { rois: { base_url: "./images/cells/rois/", type: "jpg", key_column: "roi" } };

    test("prefers the datasource image set named at the top level", () => {
        expect(resolveImageSource({ image_set: "rois" }, imageSets)).toEqual({
            baseUrl: "./images/cells/rois/",
            type: "jpg",
        });
    });

    test("reads the image set from `images`, as the add-chart dialog saves it", () => {
        expect(resolveImageSource({ images: { image_set: "rois" } }, imageSets)?.type).toBe("jpg");
    });

    test("falls back to a url in the chart config", () => {
        expect(resolveImageSource({ images: { base_url: "/x/img" } }, imageSets)).toEqual({
            baseUrl: "/x/img",
            type: "png",
        });
    });

    test("is null when there is nowhere to find images", () => {
        expect(resolveImageSource({ image_set: "missing" }, imageSets)).toBeNull();
        expect(resolveImageSource({}, undefined)).toBeNull();
    });

    test("keeps a trailing slash only when the config has one", () => {
        // like getProjectURL: resolved against the project, with a trailing slash
        const toProject = (url: string) => `http://host/project/${url.replace(/^\.\//, "").replace(/\/?$/, "/")}`;
        expect(imageBaseUrl("./images/rois/", toProject)).toBe("http://host/project/images/rois/");
        expect(imageBaseUrl("./images/rois/img", toProject)).toBe("http://host/project/images/rois/img");
    });

    test("joins base, key and type", () => {
        expect(imageUrl("/images/img", 3, "png")).toBe("/images/img3.png");
    });
});
