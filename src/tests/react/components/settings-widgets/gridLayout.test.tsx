import { act, fireEvent, render, screen } from "@testing-library/react";
import { observable, runInAction } from "mobx";
import { describe, expect, test } from "vitest";
import type { ChartGridLayout } from "@/charts/schemas/ChartConfigSchema";
import { filterSettingsByLabel } from "@/react/hooks/useFilteredGroupedSettings";
import {
    arrangeChartArray,
    CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
} from "../../../../react/components/chartArrayLayoutUtils";
import { SettingsGuiList } from "../../../../react/components/SettingsDialogComponent";
import {
    cellShapeFor,
    formatAspectRatio,
    getGridLayoutSetting,
    isCustomGridLayout,
    previewCellRects,
    withGridLayoutOptions,
} from "../../../../react/components/settings-widgets/gridLayout";

describe("withGridLayoutOptions", () => {
    test("leaves out options set to undefined or to their default", () => {
        expect(withGridLayoutOptions({ columns: 3, gap: 4 }, { columns: undefined })).toEqual({ gap: 4 });
        expect(withGridLayoutOptions({ gap: 4 }, { gap: 8, min_size: 260 })).toEqual({});
        expect(withGridLayoutOptions(null, { aspect_ratio: 1, min_size: 200 })).toEqual({
            aspect_ratio: 1,
            min_size: 200,
        });
    });

    test("a layout of defaults is not custom", () => {
        expect(isCustomGridLayout({ gap: 8 })).toBe(false);
        expect(isCustomGridLayout(null)).toBe(false);
        expect(isCustomGridLayout({ columns: 2 })).toBe(true);
    });
});

describe("cell shapes", () => {
    test("an aspect ratio matches an offered shape to a thousandth", () => {
        expect(cellShapeFor(undefined)?.label).toBe("Fill");
        expect(cellShapeFor(1.3333)?.label).toBe("4:3");
        expect(cellShapeFor(1.5)).toBeUndefined();
        expect(formatAspectRatio(1.5)).toBe("1.5:1");
    });
});

describe("previewCellRects", () => {
    test("centres a grid of fixed-shape cells that fits", () => {
        const sizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING;
        const arrangement = arrangeChartArray(2, 1000, 400, 1, sizing, { aspect_ratio: 1, gap: 0 });
        expect(arrangement).toMatchObject({ columns: 2, fillsViewport: true, cellSize: { width: 400, height: 400 } });
        const { rects } = previewCellRects(2, arrangement, 1000, 400, 0);
        expect(rects.map((r) => r.x)).toEqual([100, 500]);
        expect(rects.map((r) => r.y)).toEqual([0, 0]);
    });
});

describe("GridLayoutWidget", () => {
    function setup(initial: ChartGridLayout | null = null) {
        const config = observable({ grid_layout: initial });
        const spec = getGridLayoutSetting(config);
        render(<SettingsGuiList specs={[spec]} />);
        return config;
    }

    test("fixes the columns at what auto chose, then steps them", () => {
        const config = setup();
        // six example cells in a 4:3 panel
        fireEvent.click(screen.getByRole("button", { name: "Auto" }));
        const fixed = config.grid_layout?.columns;
        expect(fixed).toBeGreaterThan(0);
        fireEvent.click(screen.getByRole("button", { name: "Fewer columns" }));
        expect(config.grid_layout?.columns).toBe((fixed ?? 0) - 1);
        fireEvent.click(screen.getByRole("button", { name: "Auto" }));
        expect(config.grid_layout).toBeNull();
    });

    test("sets the cell shape, and resets to null", () => {
        const config = setup({ gap: 2 });
        fireEvent.click(screen.getByRole("button", { name: /16:9/ }));
        expect(config.grid_layout).toEqual({ gap: 2, aspect_ratio: 16 / 9 });
        fireEvent.click(screen.getByRole("button", { name: "Reset" }));
        expect(config.grid_layout).toBeNull();
    });

    test("follows the config when something else changes it", () => {
        const config = setup();
        expect(screen.getByRole("button", { name: "Reset" })).toHaveProperty("disabled", true);
        // as a saved view or another control would set it; React re-renders the observer
        act(() => {
            runInAction(() => {
                config.grid_layout = { columns: 2 };
            });
        });
        expect(screen.getByRole("button", { name: "Reset" })).toHaveProperty("disabled", false);
        expect(screen.getByRole("button", { name: "Auto" }).getAttribute("aria-pressed")).toBe("false");
    });

    test("the settings search finds it by its controls' names", () => {
        const spec = getGridLayoutSetting({ grid_layout: null });
        expect(filterSettingsByLabel([spec], "spacing")).toHaveLength(1);
        expect(filterSettingsByLabel([spec], "smallest")).toHaveLength(1);
        expect(filterSettingsByLabel([spec], "colour")).toHaveLength(0);
    });
});
