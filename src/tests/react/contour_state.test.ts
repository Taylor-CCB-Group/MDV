import { renderHook } from "@testing-library/react";
import { autorun, makeAutoObservable, runInAction } from "mobx";
import { beforeEach, describe, expect, test, vi } from "vitest";
import type { BaseConfig } from "@/charts/BaseChart";
import type { CategoricalDataType } from "@/charts/charts";
import type { CategoryContourProps } from "../../react/contour_state";
import {
    type DualContourLegacyConfig,
    getContourVisualSettings,
    getDensitySettings,
    type HoveredContour,
    useCategoryContour,
    useCategoryContourLegend,
    useFieldContourLegend,
} from "../../react/contour_state";
import { scatterDefaults } from "../../react/scatter_state";

// Mock all the hooks and dependencies
vi.mock("../../react/hooks", () => ({
    useFieldSpec: vi.fn(),
    useFieldSpecs: vi.fn(),
    useCategoryFilterIndices: vi.fn(),
    useParamColumns: vi.fn(),
}));

vi.mock("../../react/context", () => ({
    useDataStore: vi.fn(),
}));

vi.mock("../../react/deck_state", () => ({
    useViewState: vi.fn(),
    getEmptyFeatureCollection: vi.fn(() => ({
        type: "FeatureCollection",
        features: [],
    })),
}));

vi.mock("use-debounce", () => ({
    useDebounce: vi.fn((value) => [value]),
}));

import { useDataStore } from "../../react/context";

/** What the mocked data store reports from `columnVersion`. */
let columnVersions: Record<string, number> = {};

import { useViewState } from "../../react/deck_state";
import { useCategoryFilterIndices, useFieldSpec, useFieldSpecs, useParamColumns } from "../../react/hooks";

describe("useCategoryContour", () => {
    const mockCx = {
        field: "x",
        data: new Float32Array([0, 1, 2, 3, 4]),
    };
    const mockCy = {
        field: "y",
        data: new Float32Array([0, 1, 2, 3, 4]),
    };

    const baseProps: CategoryContourProps = {
        id: "test-contour",
        fill: true,
        bandwidth: 10,
        intensity: 0.5,
        opacity: 0.8,
        fillThreshold: 2,
    };

    beforeEach(() => {
        vi.clearAllMocks();
        (useParamColumns as any).mockReturnValue([mockCx, mockCy]);
        (useViewState as any).mockReturnValue({ zoom: 1 });
        (useDataStore as any).mockReturnValue({
            columnVersion: (field: string) => columnVersions[field] ?? 0,
            getColumnColors: vi.fn(() => [
                [255, 0, 0],
                [0, 255, 0],
                [0, 0, 255],
            ]),
        });
    });

    test("returns undefined when category is not provided", () => {
        const mockContourParameter = {
            field: "test-field",
            values: ["cat1", "cat2", "cat3"],
            data: new Uint8Array([0, 1, 2, 0, 1]),
            datatype: "text" as CategoricalDataType,
        };

        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([0, 1, 2]));

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                category: undefined,
            }),
        );

        expect(result.current).toBeUndefined();
    });

    test("returns undefined when contourParameter is not provided", () => {
        (useFieldSpec as any).mockReturnValue(undefined);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([]));

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                parameter: undefined,
                category: "cat1",
            }),
        );

        expect(result.current).toBeUndefined();
    });

    test("returns undefined when both category and contourParameter are not provided", () => {
        (useFieldSpec as any).mockReturnValue(undefined);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([]));

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                parameter: undefined,
                category: undefined,
            }),
        );

        expect(result.current).toBeUndefined();
    });

    test("returns layer props when both category and contourParameter are provided", () => {
        const mockContourParameter = {
            field: "test-field",
            values: ["cat1", "cat2", "cat3"],
            data: new Uint8Array([0, 1, 2, 0, 1]),
            datatype: "text" as CategoricalDataType,
        };

        const mockData = new Uint32Array([0, 1, 2]);

        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useCategoryFilterIndices as any).mockReturnValue(mockData);

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                parameter: "test-field",
                category: "cat1",
            }),
        );

        expect(result.current).toBeDefined();
        expect(result.current?.id).toBe("test-contour");
        expect(result.current?.data).toBe(mockData);
        expect(result.current?.fillOpacity).toBe(0.5);
        expect(result.current?.contourOpacity).toBe(0.8);
        expect(result.current?.contourFill).toBe(2);
        expect(result.current?.pickable).toBe(false);
        expect(typeof result.current?.getPosition).toBe("function");
    });

    test("changes positionsVersion when a coordinate column is edited in place", () => {
        (useFieldSpec as any).mockReturnValue({
            field: "test-field",
            values: ["cat1"],
            data: new Uint8Array([0]),
            datatype: "text" as CategoricalDataType,
        });
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([0]));
        columnVersions = {};
        const { result, rerender } = renderHook(() =>
            useCategoryContour({ ...baseProps, parameter: "test-field", category: "cat1" }),
        );
        const before = result.current?.positionsVersion;
        columnVersions = { [mockCx.field]: 1 };
        rerender();
        expect(result.current?.positionsVersion).not.toBe(before);
        columnVersions = {};
    });

    test("emphasises the contour hovered in the legend and attenuates it while another is hovered", () => {
        (useFieldSpec as any).mockReturnValue({
            field: "test-field",
            values: ["cat1"],
            data: new Uint8Array([0]),
            datatype: "text" as CategoricalDataType,
        });
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([0]));

        const { result, rerender } = renderHook(
            ({ hoveredContour }) =>
                useCategoryContour({ ...baseProps, parameter: "test-field", category: "cat1", hoveredContour }),
            { initialProps: { hoveredContour: { type: "category", id: "test-contour" } as HoveredContour | null } },
        );
        expect(result.current?.fillOpacity).toBeCloseTo(0.75);
        expect(result.current?.contourOpacity).toBe(1);

        rerender({ hoveredContour: { type: "field", field: "some-field" } });
        expect(result.current?.fillOpacity).toBeCloseTo(0.4);
        expect(result.current?.contourOpacity).toBeCloseTo(0.64);

        rerender({ hoveredContour: null });
        expect(result.current?.fillOpacity).toBe(0.5);
        expect(result.current?.contourOpacity).toBe(0.8);
    });

    test("recomputes contour colors when the active category column gains a new value in place", () => {
        const mockContourParameter = {
            field: "test-field",
            values: ["cat1"],
            data: new Uint8Array([0]),
            datatype: "multitext" as CategoricalDataType,
        };

        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([0]));
        (useDataStore as any).mockReturnValue({
            columnVersion: (field: string) => columnVersions[field] ?? 0,
            getColumnColors: vi.fn(() =>
                mockContourParameter.values.length === 1
                    ? [[255, 0, 0]]
                    : [
                          [255, 0, 0],
                          [0, 255, 0],
                      ],
            ),
        });

        const { result, rerender } = renderHook(
            ({ category }) =>
                useCategoryContour({
                    ...baseProps,
                    parameter: "test-field",
                    category,
                }),
            {
                initialProps: { category: "cat1" as string | string[] | undefined },
            },
        );

        expect(result.current?.colorRange[0]).toEqual([255, 0, 0]);

        mockContourParameter.values.push("cat2");
        rerender({ category: "cat2" });

        expect(result.current?.colorRange[0]).toEqual([0, 255, 0]);
    });

    test("handles empty data array when contourParameter is falsy but category is provided", () => {
        (useFieldSpec as any).mockReturnValue(undefined);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([]));

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                parameter: undefined,
                category: "cat1",
            }),
        );

        // Should return undefined because contourParameter is falsy
        expect(result.current).toBeUndefined();
    });

    test("getPosition function works correctly", () => {
        const mockContourParameter = {
            field: "test-field",
            values: ["cat1", "cat2"],
            data: new Uint8Array([0, 1]),
            datatype: "text" as CategoricalDataType,
        };

        const mockData = new Uint32Array([0, 1]);

        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useCategoryFilterIndices as any).mockReturnValue(mockData);

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                parameter: "test-field",
                category: "cat1",
            }),
        );

        const getPosition = result.current?.getPosition;
        expect(getPosition).toBeDefined();

        if (getPosition) {
            const target = new Float32Array(3);
            const result = getPosition(0, { target });
            expect(result[0]).toBe(0);
            expect(result[1]).toBe(0);
            expect(result[2]).toBe(0);
        }
    });

    test("contourFill is set to large value when fill is disabled", () => {
        const mockContourParameter = {
            field: "test-field",
            values: ["cat1"],
            data: new Uint8Array([0]),
            datatype: "text" as CategoricalDataType,
        };

        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useCategoryFilterIndices as any).mockReturnValue(new Uint32Array([0]));

        const { result } = renderHook(() =>
            useCategoryContour({
                ...baseProps,
                fill: false,
                parameter: "test-field",
                category: "cat1",
            }),
        );

        expect(result.current?.contourFill).toBe(10000);
    });
});

describe("useCategoryContourLegend", () => {
    const mockContourParameter = {
        field: "cell_type",
        name: "Cell type",
        values: ["T cell", "B cell", "NK"],
        datatype: "text" as CategoricalDataType,
    };

    beforeEach(() => {
        vi.clearAllMocks();
        (useFieldSpec as any).mockReturnValue(mockContourParameter);
        (useDataStore as any).mockReturnValue({
            columnVersion: (field: string) => columnVersions[field] ?? 0,
            getColumnColors: vi.fn(() => [
                [255, 0, 0],
                [0, 255, 0],
                [0, 0, 255],
            ]),
        });
    });

    const config = (category1: string[], category2: string[]) =>
        ({ contourParameter: "cell_type", category1, category2 }) as unknown as DualContourLegacyConfig;

    test("lists each non-empty category selection under the contour parameter name", () => {
        const { result } = renderHook(() => useCategoryContourLegend(config(["B cell"], [])));

        expect(result.current.label).toBe("Cell type");
        expect(result.current.items).toEqual([{ id: "contour1", name: "B cell", colors: [[0, 255, 0]] }]);
    });

    test("uses the shared colour range for a contour over several categories", () => {
        const { result } = renderHook(() => useCategoryContourLegend(config(["NK"], ["T cell", "B cell"])));

        const [first, second] = result.current.items;
        expect(first).toEqual({ id: "contour1", name: "NK", colors: [[0, 0, 255]] });
        expect(second.id).toBe("contour2");
        expect(second.name).toBe("T cell, B cell");
        expect(second.colors.length).toBeGreaterThan(1);
    });

    test("returns no items without a contour parameter", () => {
        (useFieldSpec as any).mockReturnValue(undefined);
        const { result } = renderHook(() => useCategoryContourLegend(config(["NK"], [])));

        expect(result.current.items).toEqual([]);
    });
});

describe("useFieldContourLegend", () => {
    // small numpy integers import as int32 (ADR-0024), so density fields can't be double-only
    test("lists every numeric density field and skips the rest", () => {
        (useFieldSpecs as any).mockReturnValue([
            { field: "score", name: "Score", datatype: "double" },
            { field: "count", name: "Count", datatype: "integer" },
            { field: "n_genes", name: "Genes", datatype: "int32" },
            { field: "cell_type", name: "Cell type", datatype: "text" },
        ]);
        const { result } = renderHook(() => useFieldContourLegend(["score", "count", "n_genes", "cell_type"]));

        expect(result.current.map((item) => item.field)).toEqual(["score", "count", "n_genes"]);
    });
});

describe("getDensitySettings category selection wiring", () => {
    test("scatter defaults seed density settings keys so later edits stay observable", () => {
        const config = makeAutoObservable({
            ...scatterDefaults,
            id: "test-chart",
            size: [800, 600] as [number, number],
            title: "Test Chart",
            legend: "",
            type: "scatter",
            param: ["x", "y"] as string[],
        });
        const observed: Array<{ contourParameter: typeof config.contourParameter; category1: string[] }> = [];
        const dispose = autorun(() => {
            observed.push({
                contourParameter: config.contourParameter,
                category1: Array.isArray(config.category1) ? [...config.category1] : [],
            });
        });

        runInAction(() => {
            config.contourParameter = "test-field";
            config.category1 = ["tag-a"];
        });
        dispose();

        expect(observed).toEqual([
            { contourParameter: undefined, category1: [] },
            { contourParameter: "test-field", category1: ["tag-a"] },
        ]);
    });

    test("builds category selection controls that read from live config state", () => {
        const mockConfig: DualContourLegacyConfig & BaseConfig = {
            ...scatterDefaults,
            id: "test-chart",
            size: [800, 600],
            title: "Test Chart",
            legend: "",
            type: "scatter",
            param: ["x", "y", "test-field"],
            contourParameter: "test-field",
            category1: ["cat1"],
            category2: ["cat2"],
        };

        const spec = getDensitySettings(mockConfig);

        expect(spec._disposers).toBeUndefined();
        expect(spec.type).toBe("folder");
        const categoryFolder = spec.current_value[0];
        if (categoryFolder.type !== "folder") {
            throw new Error("expected category selection folder");
        }
        const [contourParameter, category1, category2] = categoryFolder.current_value;
        if (contourParameter.type !== "column") {
            throw new Error("expected contour parameter column selector");
        }
        if (category1.type !== "category_selection" || category2.type !== "category_selection") {
            throw new Error("expected dedicated category selection specs");
        }

        expect(contourParameter.columnType).toEqual(["text", "text16", "multitext"]);
        expect(category1.getCurrentValue?.()).toEqual(["cat1"]);
        expect(category2.getCurrentValue?.()).toEqual(["cat2"]);
        expect(category1.sourceColumn?.()).toBe("test-field");
        expect(category2.sourceColumn?.()).toBe("test-field");
    });

    test("category selection getters follow source column and category changes", () => {
        const mockConfig: DualContourLegacyConfig & BaseConfig = {
            ...scatterDefaults,
            id: "test-chart",
            size: [800, 600],
            title: "Test Chart",
            legend: "",
            type: "scatter",
            param: ["x", "y", "test-field"],
            contourParameter: "test-field",
            category1: ["cat1"],
            category2: ["cat2"],
        };

        const spec = getDensitySettings(mockConfig);
        const categoryFolder = spec.current_value[0];
        if (categoryFolder.type !== "folder") {
            throw new Error("expected category selection folder");
        }
        const [, category1, category2] = categoryFolder.current_value;
        if (category1.type !== "category_selection" || category2.type !== "category_selection") {
            throw new Error("expected dedicated category selection specs");
        }

        mockConfig.contourParameter = "new-field";
        mockConfig.category1 = ["new1"];
        mockConfig.category2 = [];

        expect(category1.sourceColumn?.()).toBe("new-field");
        expect(category2.sourceColumn?.()).toBe("new-field");
        expect(category1.getCurrentValue?.()).toEqual(["new1"]);
        expect(category2.getCurrentValue?.()).toEqual([]);
    });
});

describe("getContourVisualSettings", () => {
    test("maps KDE bandwidth through the slider spec without coupling to UI copy", () => {
        const config = {
            contour_fill: false,
            contour_fillThreshold: 2,
            contour_bandwidth: 0.1,
            contour_intensity: 1,
            contour_opacity: 0.5,
        };

        const [bandwidthSetting] = getContourVisualSettings(config);
        if (bandwidthSetting.type !== "slider") {
            throw new Error("expected first contour setting to be a slider");
        }
        const initialBandwidth = config.contour_bandwidth;

        expect(bandwidthSetting.min).toBeLessThan(bandwidthSetting.current_value);
        expect(bandwidthSetting.max).toBeGreaterThan(bandwidthSetting.current_value);

        bandwidthSetting.func?.(bandwidthSetting.current_value);
        expect(config.contour_bandwidth).toBeCloseTo(initialBandwidth);

        if (bandwidthSetting.min === undefined || bandwidthSetting.max === undefined) {
            throw new Error("bandwidth slider should define min/max");
        }

        bandwidthSetting.func?.(bandwidthSetting.min);
        expect(config.contour_bandwidth).toBeLessThan(initialBandwidth);

        bandwidthSetting.func?.(bandwidthSetting.max);
        expect(config.contour_bandwidth).toBeGreaterThan(initialBandwidth);
    });
});
