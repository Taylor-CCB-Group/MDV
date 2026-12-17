import { beforeAll, describe, expect, test } from "vitest";
import BaseChart from "@/charts/BaseChart";
import { preloadLazyChartTypesForPicker } from "@/charts/lazyChartRegistrations";
import "@/charts/registerChartModules";
import { getChartConfigSchema, getRegisteredChartTypes } from "@/charts/schemas/ChartConfigRegistry";
import { safeValidateChartConfig } from "@/charts/schemas/ChartConfigSchema";
import { createHostOnlyRenderStack } from "@/react/spatialdata/render_stack_defaults";

describe("chart config schema registration", () => {
    test("validates text box configs", () => {
        const config = {
            id: "text-box-runtime",
            title: "Text Box Runtime",
            type: "text_box_chart",
            text: "## Section\nRuntime config",
            param: [],
            size: [420, 240],
        };

        expect(getChartConfigSchema("text_box_chart")).toBeDefined();
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "text_box_chart",
            text: "## Section\nRuntime config",
        });
    });

    test("validates the new deck contour scatter chart config", () => {
        const config = {
            id: "deck-contour-1",
            title: "Contours",
            type: "DeckContourScatter",
            param: ["x", "y"],
            size: [640, 480],
            axis: {
                x: { size: 20, tickfont: 10, rotate_labels: false },
                y: { size: 40, tickfont: 10, rotate_labels: false },
            },
            viewState: {
                target: [0, 0, 0],
                zoom: 0,
                minZoom: -50,
            },
            tooltip: {
                show: true,
                column: ["label"],
            },
            contour_fill: false,
            contour_bandwidth: 2,
            contour_intensity: 0.8,
            contour_opacity: 0.5,
            contour_fillThreshold: 2,
            contourParameter: "cluster",
            category1: ["A"],
            densityFields: ["marker_a", "marker_b"],
            grid: { by: "densityFields" },
            field_legend: {
                display: true,
            },
            category_filters: [
                {
                    column: "sample",
                    category: ["all"],
                },
            ],
            point_shape: "gaussian",
            on_filter: "grey",
            zoom_on_filter: true,
        };

        expect(getChartConfigSchema("DeckContourScatter")).toBeDefined();
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "DeckContourScatter",
            contourParameter: "cluster",
            densityFields: ["marker_a", "marker_b"],
            grid: { by: "densityFields" },
        });
    });

    test("validates a deck scatter plot coloured by several columns, as a grid", () => {
        const config = {
            id: "deck-scatter-colour-grid",
            title: "By marker",
            type: "DeckScatter",
            param: ["x", "y"],
            size: [640, 480],
            tooltip: { show: false },
            color_fields: ["marker_a", "marker_b"],
            grid: { by: "color_fields", split: "columns" },
        };
        const schema = getChartConfigSchema("DeckScatter");
        expect(schema?.safeParse(config).data).toMatchObject({
            color_fields: ["marker_a", "marker_b"],
            grid: { by: "color_fields", split: "columns" },
        });
        const byCategory = { ...config, grid: { by: "color_fields", split: "categories" } };
        expect(schema?.safeParse(byCategory).success).toBe(true);
        expect(schema?.safeParse({ ...config, grid: { by: "color_fields", split: "rows" } }).success).toBe(false);
        expect(schema?.safeParse({ ...config, grid: { by: "colour" } }).success).toBe(false);
    });

    test("validates the legacy DeckDensity alias against the same config family", () => {
        const config = {
            id: "deck-density-1",
            title: "Legacy density",
            type: "DeckDensity",
            param: ["x", "y"],
            size: [320, 240],
            viewState: {
                target: [0, 0, 0],
                zoom: 1,
            },
            tooltip: {
                show: false,
            },
            contour_fill: true,
            contour_bandwidth: 1,
            contour_intensity: 0.5,
            contour_opacity: 0.3,
            contour_fillThreshold: 1.5,
            field_legend: {
                display: false,
            },
        };

        expect(getChartConfigSchema("DeckDensity")).toBeDefined();
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "DeckDensity",
            contour_fill: true,
        });
    });

    test("validates DeckSplatter against the shared contour and density field config sections", () => {
        const config = {
            id: "deck-splatter-1",
            title: "Splatter",
            type: "DeckSplatter",
            param: ["x", "y"],
            size: [500, 400],
            category: "cell_type",
            densityFields: ["marker_a", "marker_b"],
            contour_fill: true,
            contour_bandwidth: 1.5,
            contour_intensity: 0.75,
            contour_opacity: 0.4,
            contour_fillThreshold: 2,
        };

        expect(getChartConfigSchema("DeckSplatter")).toBeDefined();
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "DeckSplatter",
            category: "cell_type",
            densityFields: ["marker_a", "marker_b"],
            contour_bandwidth: 1.5,
        });
    });

    test("validates category heatmap config", () => {
        const config = {
            id: "category-heatmap-1",
            title: "Category Heatmap",
            type: "category_heatmap",
            param: ["cluster", "sample_type"],
            size: [640, 400],
        };

        expect(getChartConfigSchema("category_heatmap")).toBeDefined();
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "category_heatmap",
            param: ["cluster", "sample_type"],
        });
    });
});

describe("chart config schemas agree with chart types", () => {
    beforeAll(() => preloadLazyChartTypesForPicker());

    test.each(getRegisteredChartTypes())("%s is a registered chart type", (type) => {
        expect(BaseChart.types[type]).toBeDefined();
    });

    test.each(getRegisteredChartTypes())("the %s schema accepts its own type", (type) => {
        const schema = getChartConfigSchema(type);
        const result = schema?.safeParse({ id: "a", size: [300, 200], title: "t", param: [], type });
        // other required props may be missing; the type itself must not be what fails
        const typeIssues = result?.error?.issues.filter((issue) => issue.path[0] === "type") ?? [];
        expect(typeIssues).toEqual([]);
    });
});

describe("chart config schemas accept configs as views save them", () => {
    const deck = {
        id: "a",
        title: "t",
        type: "DeckDensity",
        param: ["x", "y"],
        size: [300, 200],
        tooltip: { show: false },
    };

    test("a 2D view target of [x, y]", () => {
        const config = { ...deck, viewState: { target: [1, 2], zoom: 3 } };
        expect(getChartConfigSchema("DeckDensity")?.safeParse(config).success).toBe(true);
    });

    test("a 3D view target needs z", () => {
        const config = { ...deck, type: "DeckScatter3D", viewState: { target: [1, 2], zoom: 3 } };
        expect(getChartConfigSchema("DeckScatter3D")?.safeParse(config).success).toBe(false);
    });

    test("an unset colour of null", () => {
        expect(getChartConfigSchema("DeckDensity")?.safeParse({ ...deck, color_by: null }).success).toBe(true);
    });

    test("axis settings that are left out, and a label", () => {
        const axis = { x: { label: "", size: 40 }, y: { label: "", size: 60 } };
        expect(getChartConfigSchema("DeckScatter")?.safeParse({ ...deck, type: "DeckScatter", axis }).success).toBe(
            true,
        );
    });

    test("a point radius of 0", () => {
        expect(getChartConfigSchema("DeckDensity")?.safeParse({ ...deck, radius: 0 }).success).toBe(true);
    });

    test("a rows-as-columns query of no items", () => {
        const densityFields = [{ type: "RowsAsColsQuery", linkedDsName: "genes", maxItems: 0 }];
        expect(getChartConfigSchema("DeckDensity")?.safeParse({ ...deck, densityFields }).success).toBe(true);
    });

    test("a single field name as param", () => {
        const config = { id: "a", title: "t", type: "row_chart", param: "leiden", size: [300, 200] };
        expect(getChartConfigSchema("row_chart")?.safeParse(config).data).toMatchObject({ param: ["leiden"] });
    });
});

describe("spatial chart config schemas", () => {
    const spatial = {
        id: "a",
        title: "t",
        param: ["x", "y"],
        size: [300, 200],
        tooltip: { show: false },
        region: "sample_1",
    };

    test("validates a Viv chart with its channel settings and view", () => {
        const config = {
            ...spatial,
            type: "VivMdvRegionReact",
            roi: { min_x: 0, min_y: 0, max_x: 1000, max_y: 1000 },
            viv: {
                viewerStore: { viewState: { target: [11782.2, 10117.2], zoom: -3.5 } },
                channelsStore: {
                    channelsVisible: [true, false],
                    colors: [
                        [0, 0, 255],
                        [0, 255, 0],
                    ],
                    contrastLimits: [
                        [15, 252],
                        [7, 238],
                    ],
                    selections: [{ c: 0 }, { c: 1 }],
                },
                imageSettingsStore: {},
            },
        };
        expect(getChartConfigSchema("VivMdvRegionReact")?.safeParse(config).success).toBe(true);
        const noRegion = { ...config, region: undefined };
        expect(getChartConfigSchema("VivMdvRegionReact")?.safeParse(noRegion).success).toBe(false);
    });

    test("validates a SpatialData chart with a render stack and a view per region", () => {
        const config = {
            ...spatial,
            type: "SpatialDataMdvRegionReact",
            renderStack: createHostOnlyRenderStack(),
            viewState: { target: [619.3, 620.9], zoom: -2.4 },
            regionViewStates: { sample_1: { target: [1, 2], zoom: 0 } },
            grid: { by: "region", link_views: true },
        };
        expect(getChartConfigSchema("SpatialDataMdvRegionReact")?.safeParse(config).success).toBe(true);
    });

    test("keeps image channel display presets through schema parse (view save/load)", () => {
        const config = {
            ...spatial,
            type: "SpatialDataMdvRegionReact",
            renderStack: createHostOnlyRenderStack(),
            imageChannelPresets: [
                {
                    name: "nuclear",
                    panelSignature: ["DAPI"],
                    rows: [
                        {
                            marker: "DAPI",
                            color: [0, 0, 255],
                            contrastLimits: [10, 200],
                            visible: true,
                            brightness: 0.5,
                            contrast: 0.5,
                        },
                    ],
                },
            ],
        };
        const parsed = getChartConfigSchema("SpatialDataMdvRegionReact")?.safeParse(config);
        expect(parsed?.success).toBe(true);
        expect(parsed?.data).toMatchObject({
            imageChannelPresets: [{ name: "nuclear", rows: [{ marker: "DAPI" }] }],
        });
        expect(safeValidateChartConfig(config)).toMatchObject({
            type: "SpatialDataMdvRegionReact",
            imageChannelPresets: [{ name: "nuclear" }],
        });
    });

    test("reports an invalid render stack under renderStack", () => {
        const config = { ...spatial, type: "SpatialDataMdvRegionReact", renderStack: { entries: "none" } };
        const result = getChartConfigSchema("SpatialDataMdvRegionReact")?.safeParse(config);
        expect(result?.success).toBe(false);
        expect(result?.error?.issues.every((issue) => issue.path[0] === "renderStack")).toBe(true);
    });
});

describe("interaction matrix config schema", () => {
    const config = {
        id: "a",
        title: "t",
        type: "single_heat_map",
        size: [300, 200],
        param: ["Cell Type 1", "Cell Type 2", "cell_pair_contribution", "sampleID"],
        category: "sample_1",
        color_scale: { log: false, min_max: [0, 0.31] },
        color_legend: { display: true, pos: [40, 10] },
        axis: {
            x: { label: "", size: 25, textSize: 13, tickfont: 10 },
            y: { label: "", size: 40, textSize: 13, tickfont: 10 },
        },
        pivot: "sample_1",
        value: "cell_pair_contribution",
    };

    test("validates a saved interaction matrix", () => {
        expect(getChartConfigSchema("single_heat_map")?.safeParse(config).success).toBe(true);
    });

    test("needs the pivot value and the four columns", () => {
        const schema = getChartConfigSchema("single_heat_map");
        expect(schema?.safeParse({ ...config, category: undefined }).success).toBe(false);
        expect(schema?.safeParse({ ...config, param: config.param.slice(0, 3) }).success).toBe(false);
    });
});

describe("category chart config schemas", () => {
    const base = { id: "a", title: "t", size: [300, 200] };
    const xAxis = { x: { label: "", size: 25, textSize: 13, tickfont: 10 } };

    test("validates a row chart with its settings", () => {
        const config = {
            ...base,
            type: "row_chart",
            param: ["leiden"],
            axis: xAxis,
            sort: "size",
            filter_zeros: true,
            show_limit: 40,
            exclude_categories: ["unassigned"],
            show_tooltip: true,
        };
        const schema = getChartConfigSchema("row_chart");
        expect(schema?.safeParse(config).success).toBe(true);
        expect(schema?.safeParse({ ...config, sort: "composition" }).success).toBe(false);
        expect(schema?.safeParse({ ...config, param: [] }).success).toBe(false);
    });

    test("validates a word cloud, which is a row chart drawn as words", () => {
        const config = { ...base, type: "wordcloud", param: ["tags"], wordcloud: true, wordSize: 20, axis: xAxis };
        expect(getChartConfigSchema("wordcloud")?.safeParse(config).success).toBe(true);
    });

    test("validates a ring chart with the empty axis it saves", () => {
        const config = { ...base, type: "ring_chart", param: ["sample_id"], axis: { x: {} } };
        expect(getChartConfigSchema("ring_chart")?.safeParse(config).success).toBe(true);
    });

    test("validates a stacked row chart, which needs two columns", () => {
        const config = {
            ...base,
            type: "stacked_row_chart",
            param: ["Type", "cell_type"],
            sort: "composition",
            color_legend: { display: true, pos: [15, 8] },
            axis: { ...xAxis, y: { label: "", size: 188 }, ry: { label: "", size: 25 } },
        };
        const schema = getChartConfigSchema("stacked_row_chart");
        expect(schema?.safeParse(config).success).toBe(true);
        expect(schema?.safeParse({ ...config, param: ["Type"] }).success).toBe(false);
    });
});
