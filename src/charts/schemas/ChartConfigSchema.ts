import { renderStackSchema } from "@spatialdata/core";
import { z } from "zod";
import { getAllChartConfigSchemas, registerChartConfigSchema } from "./ChartConfigRegistry";

// Basic data types that can be stored in columns
export const DataTypeSchema = z
    .enum(["integer", "double", "text", "text16", "unique", "multitext", "int32"])
    .describe(
        "Data types for chart columns: integer/double for numbers, text/text16 for categorical data with value limits, unique for unlimited text, multitext for multiple values per item, int32 for large integers",
    );

// Parameter types for chart configuration
export const ParamTypeSchema = z
    .enum(["text", "number", "multitext", "text16", "_multi_column:number", "_multi_column:all"])
    .describe(
        "Parameter types for chart configuration: basic types plus special multi-column selectors for complex data relationships",
    );

// Serialized form of column queries
export const RowsAsColsQuerySerializedSchema = z
    .object({
        type: z.literal("RowsAsColsQuery").describe("Identifies this as a rows-as-columns query"),
        linkedDsName: z.string().describe("Name of the linked datasource that contains the row data"),
        subgroupName: z
            .string()
            .optional()
            .describe(
                "Canonical rows-as-columns subgroup key (see link `subgroups`). New `RowsAsColsQuery.toJSON` output always includes this; omit = first subgroup. Zod: keep optional until legacy configs are migrated, then make required.",
            ),
        maxItems: z
            .number()
            .int()
            .nonnegative()
            .describe("Maximum number of items to retrieve from the linked datasource (saved configs include 0)"),
    })
    .describe("Configuration for queries that treat rows from another datasource as columns in the current chart");

/**
 * Every kind of saved column query, keyed by `type`. Each member has an entry in `fieldQueries.ts`
 * that makes the live query from it.
 */
export const SerialisedFieldQuerySchema = z
    .discriminatedUnion("type", [RowsAsColsQuerySerializedSchema])
    .describe("A saved query that stands in for a column name, identified by its type");
export type SerialisedFieldQuery = z.infer<typeof SerialisedFieldQuerySchema>;

// Field specification can be a string (FieldName) or a serialized query
export const FieldSpecSchema = z
    .union([
        z.string().describe("Direct field name reference"), // FieldName
        SerialisedFieldQuerySchema,
    ])
    .describe("A field specification can be either a direct column name or a complex query to another datasource");

// Field specifications (array of field specs)
export const FieldSpecsSchema = z
    .array(FieldSpecSchema)
    .describe("Array of field specifications defining which data columns to use in the chart");

export const GridStackConfigSchema = z
    .object({
        gssize: z
            .tuple([z.number().int().positive(), z.number().int().positive()])
            .optional()
            .describe("GridStack size as [width, height] in grid units"),
        gsposition: z
            .tuple([z.number().int().nonnegative(), z.number().int().nonnegative()])
            .optional()
            .describe("GridStack position as [x, y] coordinates"),
    })
    .describe("GridStack layout configuration for dashboard positioning");

// Allow `title` to be provided as either a string or a single-element string[]
const TitleSchema = z
    .preprocess((val) => {
        if (Array.isArray(val) && val.length === 1 && typeof val[0] === "string") {
            return val[0];
        }
        return val;
    }, z.string())
    .describe("Display title for the chart");

// Base configuration that all charts extend
export const BaseConfigSchema = GridStackConfigSchema.extend({
    id: z.string().describe("Unique identifier for the chart instance"),
    size: z.tuple([z.number(), z.number()]).describe("Chart dimensions as [width, height] in pixels"),
    //nb: seems like tables in default view have e.g. `title: [\"cells\"]`
    title: TitleSchema,
    legend: z.string().optional().describe("Legend text describing the chart's purpose"),
    type: z.string().describe("Chart type identifier, a key of `BaseChart.types` (e.g., 'DeckScatter', 'bar_chart')"),
    // a single field name is read as one (`addChart` does the same), as older or generated configs have it
    param: z
        .preprocess((val) => (typeof val === "string" ? [val] : val), FieldSpecsSchema)
        .describe("Array of field specifications defining the data columns used by this chart"),
    title_color: z.string().optional().describe("CSS color value for the chart title"),
    version: z
        .string()
        .optional()
        .describe("Schema version for this chart configuration (used for future migration support)"),
    legend_layout: z
        .object({
            position: z
                .enum(["overlay", "top"])
                .optional()
                .describe("'top' puts the legends in a strip above the plot; otherwise they float over it"),
        })
        .optional()
        .describe("Where the chart's legends go"),
}).describe("Base configuration shared by all chart types, including layout, styling, and data mapping");

// todo - this should be a union of all the color config options, not applied to all charts
export const ChartColorConfigSchema = z
    .object({
        color_by: FieldSpecSchema.nullable()
            .optional()
            .describe("Field or column configuration used to determine color mapping; null when unset"),
        color_legend: z
            .object({
                // Keep optional for backwards compatibility with legacy/partially-serialized
                // configs where `color_legend` exists but `display` may be missing/misspelled.
                display: z.boolean().optional().describe("Whether the color legend is visible"),
                pos: z.tuple([z.number(), z.number()]).optional().describe("Legend position in pixels [left, top]"),
                size: z
                    .tuple([z.number(), z.number()])
                    .optional()
                    .describe("Legend size in pixels [width, height], set when the user resizes it"),
                minimized: z.boolean().optional().describe("Shown as a small button with its title"),
                filter: z
                    .discriminatedUnion("kind", [
                        z.object({
                            kind: z.literal("categorical"),
                            column: z.string(),
                            value: z.string(),
                        }),
                        z.object({
                            kind: z.literal("continuous"),
                            column: z.string(),
                            range: z.tuple([z.number(), z.number()]),
                        }),
                    ])
                    .optional()
                    .describe("Active color legend filter"),
            })
            .optional()
            .describe("Color legend display and position"),
        log_color_scale: z.boolean().optional().describe("Whether to use logarithmic scaling for color values"),
        trim_color_scale: z
            .enum(["0.05", "0.01", "0.001", "none"])
            .optional()
            .describe("Quantile trimming for color scale to handle outliers"),
        color_overlay: z.number().optional().describe("Opacity value for color overlay effects"),
        fallbackOnZero: z.boolean().optional().describe("Whether to use fallback colors when values are zero"),
    })
    .describe("Configuration for chart color mapping and scaling");

// Tooltip configuration
export const TooltipConfigSchema = z
    .object({
        tooltip: z.object({
            show: z.boolean().describe("Whether to display tooltips on hover"),
            column: z
                .union([FieldSpecSchema, FieldSpecsSchema])
                .optional()
                .describe("Field(s) to display in tooltip content"),
        }),
    })
    .describe("Configuration for chart tooltip behavior and content");

const CategorySelectionSchema = z
    .union([z.string(), z.array(z.string())])
    .describe("One or more selected categorical values");

const CategoryFilterSchema = z
    .object({
        column: z.string().describe("Categorical column used for filtering"),
        category: CategorySelectionSchema.describe("Selected categorical values"),
    })
    .describe("A categorical filter applied to a scatter plot");

const FieldLegendConfigSchema = z
    .object({
        display: z.boolean().describe("Whether to display the density field legend"),
        pos: z.tuple([z.number(), z.number()]).optional().describe("Legend position in pixels [left, top]"),
        minimized: z.boolean().optional().describe("Shown as a small button with its title"),
    })
    .describe("Configuration for density field legend visibility");

const ContourVisualConfigSchema = z
    .object({
        contour_fill: z.boolean().optional().describe("Whether to render filled contour areas"),
        contour_fillThreshold: z
            .number()
            .optional()
            .describe("Threshold controlling how much of the contour is filled"),
        contour_bandwidth: z
            .number()
            .positive()
            .optional()
            .describe("Kernel density bandwidth used for contour generation"),
        contour_intensity: z.number().min(0).max(1).optional().describe("Opacity/intensity applied to contour fills"),
        contour_opacity: z.number().min(0).max(1).optional().describe("Opacity applied to contour lines"),
    })
    .describe("Visual contour configuration shared by density-style charts");

/**
 * How a chart's grid of small multiples is laid out, whatever makes its cells. Each option left out
 * takes `ChartArrayLayout`'s default. A chart setting rather than part of `grid`, so it outlasts
 * turning the grid off and on, and changing what makes the cells.
 */
export const ChartGridLayoutSchema = z
    .object({
        columns: z
            .number()
            .int()
            .min(1)
            .max(64)
            .optional()
            .describe("A fixed number of columns (fewer when there are fewer cells); left out, as many as suit"),
        aspect_ratio: z
            .number()
            .min(0.1)
            .max(10)
            .optional()
            .describe(
                "Cell width over height, kept whatever the panel's shape; left out, cells fill the panel when they all fit, and are square when they scroll",
            ),
        min_size: z
            .number()
            .min(60)
            .max(2000)
            .optional()
            .describe("The smallest a cell gets, in CSS pixels, before the grid wraps or scrolls (default 260)"),
        gap: z.number().min(0).max(64).optional().describe("Space between cells, in CSS pixels (default 8)"),
    })
    .describe("Layout of a chart's grid of cells: columns, cell shape, smallest cell size and spacing");

export type ChartGridLayout = z.infer<typeof ChartGridLayoutSchema>;

/**
 * Draw a chart as a grid of small multiples, one cell per value of a property of its config. How
 * the cells are laid out is `grid_layout` (`ChartGridLayoutSchema`), beside it.
 */
export function chartGridConfigSchema<const T extends readonly [string, ...string[]]>(props: T) {
    return z
        .object({
            by: z
                .enum(props)
                .describe("The config property whose values make the cells, e.g. one cell per density field"),
        })
        .describe("Show the chart as a grid of cells, one per value of a config property");
}

/** The grid of a chart that draws density fields: a cell per field. Each chart type names its own props. */
export const ChartGridConfigSchema = chartGridConfigSchema(["densityFields"]);

export type ChartGridConfig = z.infer<typeof ChartGridConfigSchema>;

const ColorGridSplitSchema = z
    .enum(["columns", "categories"])
    .optional()
    .describe(
        'With `by: "color_fields"`: a cell per colour column, each colouring every point by its column (`columns`, the default), or a cell per category of the first colour column, each drawing that category\'s points (`categories`; a `text` or `text16` column)',
    );

/** The deck scatter plot's grid: a cell per density field, or cells made from its colour. */
const HideEmptyCellsSchema = z
    .boolean()
    .optional()
    .describe(
        'With a cell per category (`split: "categories"`) or per region (`by: "region"`): false keeps cells with no rows left after filtering, which are otherwise left out',
    );

export const DeckScatterGridConfigSchema = chartGridConfigSchema(["densityFields", "color_fields"]).extend({
    split: ColorGridSplitSchema,
    hide_empty: HideEmptyCellsSchema,
});

/**
 * The SpatialData chart's grid: a cell per density field, cells made from its colour (each drawing
 * its data points over the whole render stack), cells made from a shapes or labels layer's fill
 * colour (each drawing its own copy of the layer), or a cell per region (each region's SpatialData
 * drawn with the chart's layers, and its own rows).
 */
export const SpatialDataGridConfigSchema = chartGridConfigSchema([
    "densityFields",
    "color_fields",
    "layer_fill",
    "region",
]).extend({
    split: ColorGridSplitSchema.describe(
        'With `by: "color_fields"` or `by: "layer_fill"`: a cell per colour column (`columns`, the default), or a cell per category of the first colour column (`categories`; a `text` or `text16` column)',
    ),
    layer: z
        .string()
        .optional()
        .describe(
            'With `by: "layer_fill"`: the render stack entry id of the shapes or labels layer whose fill colour makes the cells; each cell draws its own copy of the layer',
        ),
    hide_empty: HideEmptyCellsSchema,
    link_views: z
        .boolean()
        .optional()
        .describe(
            'With `by: "region"`: panning or zooming one cell moves every cell the same way on screen, each keeping its own framing',
        ),
});

export type SpatialDataGridConfig = z.infer<typeof SpatialDataGridConfigSchema>;

const DensityFieldsConfigSchema = z
    .object({
        densityFields: FieldSpecsSchema.optional().describe("Numeric fields rendered as density overlays"),
        grid: ChartGridConfigSchema.nullable().optional(),
    })
    .describe("Density field selection shared by contour-based charts");

const LegacyContourCategorySelectionConfigSchema = z
    .object({
        contourParameter: FieldSpecSchema.optional().describe("Categorical field used to choose contour categories"),
        category1: CategorySelectionSchema.optional().describe("First contour category selection"),
        category2: CategorySelectionSchema.optional().describe("Second contour category selection"),
    })
    .describe("Legacy contour category selection shared by deck scatter density charts");

const DensityFieldLegendConfigSchema = z
    .object({
        field_legend: FieldLegendConfigSchema.optional().describe("Legend settings for density field overlays"),
    })
    .describe("Legend configuration for density field overlays");

const ContourScatterConfigSchema = z
    .object({
        ...ContourVisualConfigSchema.shape,
        ...LegacyContourCategorySelectionConfigSchema.shape,
        ...DensityFieldsConfigSchema.shape,
        ...DensityFieldLegendConfigSchema.shape,
    })
    .describe("Contour-specific configuration shared by deck scatter charts and spatial viewers");

// each setting falls back to its default when left out, as some saved configs do
const ScatterAxisSchema = z
    .object({
        size: z.number().optional().describe("Reserved size for this axis in pixels"),
        tickfont: z.number().optional().describe("Axis tick font size"),
        rotate_labels: z.boolean().optional().describe("Whether to rotate axis tick labels"),
        label: z.string().optional().describe("Axis label; empty or absent for the column name"),
    })
    .describe("Configuration for a single scatter plot axis");

const ScatterAxis2DSchema = z
    .object({
        x: ScatterAxisSchema.describe("X axis settings"),
        y: ScatterAxisSchema.describe("Y axis settings"),
    })
    .describe("Configuration for 2D scatter plot axes");

const OrthographicViewStateSchema = z
    .object({
        target: z
            .union([z.tuple([z.number(), z.number()]), z.tuple([z.number(), z.number(), z.number()])])
            .describe("Orthographic view target in world coordinates; 2D charts often save [x, y]"),
        zoom: z.number().describe("Current zoom level"),
        zoomX: z.number().optional().describe("Zoom along x, where the axes are scaled separately"),
        zoomY: z.number().optional().describe("Zoom along y, where the axes are scaled separately"),
        minZoom: z.number().optional().describe("Minimum allowed zoom"),
        maxZoom: z.number().optional().describe("Maximum allowed zoom"),
    })
    .passthrough()
    .describe("Serializable orthographic deck.gl view state");

const OrbitViewStateSchema = OrthographicViewStateSchema.extend({
    target: z.tuple([z.number(), z.number(), z.number()]).describe("Orbit view target in world coordinates"),
    rotationOrbit: z.number().optional().describe("Orbit rotation in degrees"),
    rotationX: z.number().optional().describe("X-axis rotation in degrees"),
})
    .passthrough()
    .describe("Serializable orbit deck.gl view state");

const DeckScatterSharedConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    ...TooltipConfigSchema.shape,
    ...ContourScatterConfigSchema.shape,
    color_fields: FieldSpecsSchema.optional().describe(
        'Columns the points are coloured by: one view by the first, or a grid of them (`grid.by: "color_fields"`). Replaces `color_by`, which older configs have instead',
    ),
    grid: DeckScatterGridConfigSchema.nullable().optional(),
    grid_layout: ChartGridLayoutSchema.nullable().optional(),
    course_radius: z.number().positive().optional().describe("Coarse multiplier applied to the scatter point radius"),
    radius: z.number().nonnegative().optional().describe("Scatter point radius"),
    opacity: z.number().min(0).max(1).optional().describe("Scatter point opacity"),
    category_filters: z.array(CategoryFilterSchema).optional().describe("Categorical filters applied before rendering"),
    background_filter: z
        .object({
            column: z.string().nullable().describe("Categorical column used for filtering; null when unset"),
            category: CategorySelectionSchema.optional().describe(
                "Values of the column to keep; rows outside them are hidden from this chart",
            ),
        })
        .nullable()
        .optional()
        .describe("Hides rows outside the selected categories from this chart only"),
    on_filter: z.enum(["hide", "grey"]).optional().describe("How filtered-out points should be rendered"),
    zoom_on_filter: z.boolean().optional().describe("Whether filtering should auto-fit the current view"),
    selection_toolbar_open: z
        .boolean()
        .optional()
        .describe(
            "Whether the selection toolbar shows every tool, or one button for Pan and the last drawing tool (default true)",
        ),
    crosshair: z
        .boolean()
        .nullable()
        .optional()
        .describe(
            "2D only: mark the pointer with a horizontal and a vertical line, in every cell of a grid (not a region grid; default true)",
        ),
    grey_other_categories: z
        .boolean()
        .nullable()
        .optional()
        .describe(
            "In a grid with a cell per category: also draw the other categories, dimmed: points in grey under each cell's own, a layer's shapes or labels faded (default false)",
        ),
    point_shape: z.enum(["circle", "square", "gaussian"]).optional().describe("Scatter point rendering shape"),
    axis_scaling: z
        .enum(["equal", "fit"])
        .optional()
        .describe("2D only: `equal` keeps one scale for both axes (the default), `fit` scales each axis to the chart"),
    selectionFeatureCollection: z.unknown().optional().describe("Serialized selection overlay geometry"),
    region: z.string().optional().describe("Associated region identifier when rendering spatial scatter plots"),
    hideMissing: z.boolean().optional().describe("Whether to hide points with missing numeric color values"),
    render_backend: z
        .enum(["webgl", "webgpu"])
        .nullable()
        .optional()
        .describe("deck.gl rendering backend; absent follows the browser's default"),
}).describe("Shared configuration for deck.gl scatter charts");

/** An axis of a classic `SVGChart`; each setting falls back to its default when left out. */
const SvgChartAxisSchema = z
    .object({
        size: z.number().optional().describe("Reserved size for this axis in pixels"),
        label: z.string().optional().describe("Axis label"),
        textsize: z.number().optional().describe("Axis label font size"),
        textSize: z
            .number()
            .optional()
            .describe("Axis label font size as `SVGChart` writes its default; it reads `textsize`, so this is unused"),
        tickfont: z.number().optional().describe("Axis tick font size"),
        rotate_labels: z.boolean().optional().describe("Whether to rotate axis tick labels"),
    })
    .passthrough()
    .describe("Configuration for an axis of a classic SVG chart");

/** The axes of a classic `SVGChart`: bottom `x`, left `y`, top `tx` and right `ry`, as the chart has them. */
const SvgChartAxesSchema = z
    .object({
        x: SvgChartAxisSchema.optional(),
        y: SvgChartAxisSchema.optional(),
        tx: SvgChartAxisSchema.optional(),
        ry: SvgChartAxisSchema.optional(),
    })
    .describe("Axis settings of a classic SVG chart");

/** `param` of a chart of `n` category columns; a single field name is read as one, as `CategoryChart` does. */
function categoryParamSchema(n: number, description: string) {
    return z
        .preprocess((val) => (typeof val === "string" ? [val] : val), FieldSpecsSchema.min(n))
        .describe(description);
}

/** Settings of `RowChart`, which draws both `row_chart` and `wordcloud`. */
const RowChartSettingsSchema = z.object({
    param: categoryParamSchema(1, "The category column whose values are counted"),
    axis: SvgChartAxesSchema.optional(),
    sort: z.enum(["default", "size", "name"]).optional().describe("Row order: the column's, by count, or by name"),
    filter_zeros: z.boolean().optional().describe("Leave out categories with no rows"),
    show_limit: z.number().int().positive().optional().describe("Show at most this many rows"),
    exclude_categories: z.array(z.string()).optional().describe("Categories left out of the chart"),
    show_tooltip: z.boolean().optional().describe("Show a tooltip on hover"),
    wordcloud: z.boolean().optional().describe("Draw the counts as a word cloud rather than rows"),
    wordSize: z.number().positive().optional().describe("Word cloud font size"),
});

// Chart-specific configuration schemas
export const ScatterPlotConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("wgl_scatter_plot").describe("Classic (WebGL) 2D scatter plot chart type"),
    opacity: z.number().min(0).max(1).optional().describe("Opacity of scatter plot points (0-1)"),
    radius: z.number().positive().optional().describe("Radius of scatter plot points (units should be better defined)"),
    // Additional scatter plot specific properties
}).describe("Configuration for the classic 2D scatter plot, which converts to `DeckContourScatter`");

export const BarChartConfigSchema = BaseConfigSchema.extend({
    type: z.literal("bar_chart").describe("Histogram chart type"),
    bin_number: z.number().int().positive().optional().describe("Number of bins"),
    display_min: z.number().optional().describe("Lower end of the binned range"),
    display_max: z.number().optional().describe("Upper end of the binned range"),
}).describe("Configuration for histograms of a numeric column (`HistogramChart`)");

export const HeatmapConfigSchema = BaseConfigSchema.extend({
    type: z.literal("heat_map").describe("Heatmap chart type"),
    // Additional heatmap specific properties
}).describe("Configuration for heatmap charts displaying matrix data with color intensity");

export const CategoryHeatmapConfigSchema = BaseConfigSchema.extend({
    type: z.literal("category_heatmap").describe("Category heatmap chart type"),
    x_display_categories: z
        .array(z.string())
        .optional()
        .describe("Optional x-axis categories to display in the heatmap"),
    y_display_categories: z
        .array(z.string())
        .optional()
        .describe("Optional y-axis categories to display in the heatmap"),
}).describe("Configuration for category heatmaps showing categorical co-occurrence counts");

export const DotPlotConfigSchema = BaseConfigSchema.extend({
    type: z.literal("dot_plot").describe("Dot plot chart type"),
    // Additional dot plot specific properties
}).describe("Configuration for dot plots showing individual data points");

export const CompoundDotPlotConfigSchema = BaseConfigSchema.extend({
    type: z.literal("compound_dot_plot").describe("Compound dot plot chart type"),
    y_axis_order: z.enum(["data", "alphabetical"]).optional().describe("Order of the y-axis categories"),
    threshold_value: z.number().optional().describe("A value counts as expressed when it is greater than this"),
    split_by: z
        .string()
        .nullable()
        .optional()
        .describe("Category column to split by, one panel per value; null for one panel"),
    split_values: z.array(z.string()).optional().describe("Values of split_by to show, in panel order"),
    color_scale: z
        .object({
            palette: z.enum(["reds", "blue_white_red"]).optional().describe("Colour palette for mean expression"),
            log: z.boolean().optional().describe("Use a log colour scale"),
            mode: z
                .enum(["auto", "manual"])
                .optional()
                .describe("auto: from the data, shared by all panels; manual: from min and max"),
            min: z.number().optional().describe("Colour range minimum when mode is manual"),
            max: z.number().optional().describe("Colour range maximum when mode is manual"),
        })
        .optional()
        .describe("Colour scale for mean expression, shared by all panels"),
    color_legend: z
        .object({
            display: z.boolean(),
            minimized: z.boolean().optional().describe("Shown as a small button with its title"),
        })
        .optional()
        .describe("Show the colour legend"),
    fraction_legend: z
        .object({
            display: z.boolean(),
            minimized: z.boolean().optional().describe("Shown as a small button with its title"),
        })
        .optional()
        .describe("Show the fraction legend"),
}).describe("Configuration for React dot plots, optionally split into panels that share one colour and size scale");

// earlier type name of the compound dot plot, still accepted
export const CompoundDotPlotOldTypeConfigSchema = CompoundDotPlotConfigSchema.extend({
    type: z.literal("split_dot_plot").describe("Earlier type name of the compound dot plot"),
});

export const BoxPlotConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("box_plot").describe("Box plot chart type"),
    // Additional box plot specific properties
}).describe("Configuration for box plots showing data distribution statistics");

export const ViolinPlotConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("violin_plot").describe("Violin plot chart type"),
    // Additional violin plot specific properties
}).describe("Configuration for violin plots showing data density distribution");

export const RingChartConfigSchema = BaseConfigSchema.extend({
    type: z.literal("ring_chart").describe("Ring (pie) chart type"),
    param: categoryParamSchema(1, "The category column whose values are counted"),
    axis: SvgChartAxesSchema.optional().describe("The chart draws no axes; `x.size` still sets its bottom margin"),
}).describe("Configuration for ring charts showing the proportions of a category's values");

export const TableConfigSchema = BaseConfigSchema.extend({
    type: z.literal("table_chart").describe("Classic table chart type"),
    include_index: z.boolean().nullable().optional().describe("Whether to show the row index column"),
    column_widths: z.record(z.string(), z.number()).optional().describe("Column widths in pixels, by field"),
    sort: z
        .object({
            columnId: z.string().describe("Field the table is sorted by"),
            sortAsc: z.boolean().describe("Sort direction"),
        })
        .nullable()
        .optional()
        .describe("Current sort of the table"),
}).describe("Configuration for the classic data table, which converts to `table_chart_react`");

export const TableNumericDisplaySchema = z
    .discriminatedUnion("mode", [
        z.object({ mode: z.literal("number") }),
        z.object({
            mode: z.literal("bar").describe("The number with a bar spanning the column's min to max"),
        }),
        z.object({
            mode: z.literal("diverging").describe("The number with a bar from zero, for signed values"),
            limit: z
                .number()
                .positive()
                .optional()
                .describe("Fixed range of -limit to +limit; without it the range follows the column's data"),
        }),
    ])
    .describe("How the values of a numeric table column are displayed");

export const TableSortSchema = z.object({
    columnId: z.string().describe("Field the table is sorted by"),
    ascending: z.boolean().describe("Sort direction"),
    absolute: z.boolean().optional().describe("Sort a numeric column by absolute value"),
});

export const TableChartReactConfigSchema = BaseConfigSchema.extend({
    type: z.literal("table_chart_react").describe("Table chart type"),
    include_index: z.boolean().nullable().optional().describe("Whether to show the row index column"),
    column_widths: z.record(z.string(), z.number()).optional().describe("Column widths in pixels, by field"),
    order: z.record(z.string(), z.number()).optional().describe("Column positions, by field"),
    sort: TableSortSchema.nullable().optional().describe("Current sort of the table"),
    column_display: z
        .record(z.string(), TableNumericDisplaySchema)
        .optional()
        .describe("Display options of numeric columns, by field; columns not listed show plain numbers"),
}).describe("Configuration for the data table");

export type TableNumericDisplay = z.infer<typeof TableNumericDisplaySchema>;
export type TableSort = z.infer<typeof TableSortSchema>;

export const TextBoxConfigSchema = BaseConfigSchema.extend({
    type: z.literal("text_box_chart").describe("Text box chart type"),
    text: z.string().describe("Text content to display in the text box"),
    // Additional text box specific properties
}).describe("Configuration for text boxes displaying static or dynamic text content");

export const WordcloudConfigSchema = BaseConfigSchema.extend({
    ...RowChartSettingsSchema.shape,
    type: z.literal("wordcloud").describe("Wordcloud chart type"),
}).describe("Configuration for word clouds of a category's counts: a row chart with `wordcloud` set");

export const SankeyConfigSchema = BaseConfigSchema.extend({
    type: z.literal("sankey_chart").describe("Sankey diagram type"),
    // Additional sankey specific properties
}).describe("Configuration for Sankey diagrams showing flow between categories");

const ScaleTrimSchema = z
    .enum(["0.001", "0.01", "0.05"])
    .describe("Trim the x axis to this percentile of the values (a key of the column's quantiles)");

export const MultiLineChartConfigSchema = BaseConfigSchema.extend({
    type: z.literal("multi_line_chart").describe("Multi-line chart type"),
    stacked: z.boolean().optional().describe("One row per category instead of overlaid lines"),
    fill: z.boolean().optional().describe("Fill under each line"),
    band_width: z
        .number()
        .positive()
        .optional()
        .describe("Kernel half-width: in data units, or a fraction of the trimmed range when trimmed"),
    intervals: z.number().int().positive().optional().describe("Roughly how many points each line has"),
    scaletrim: z
        .union([ScaleTrimSchema, z.literal("none")])
        .nullable()
        .optional()
        .describe("Trim the x axis to a percentile; absent, null or 'none' for the full range"),
}).describe("Configuration for multi-line charts: a density curve of `param[0]` per category of `param[1]`");

export const MultiLineReactConfigSchema = BaseConfigSchema.extend({
    type: z.literal("multi_line_chart_react").describe("React multi-line chart type"),
    categories: z.string().nullable().optional().describe("Category column: one line per value of it"),
    values: FieldSpecsSchema.optional().describe("Numeric fields: a cell per field, with a density curve per category"),
    stacked: z.boolean().optional().describe("One row per category instead of overlaid lines"),
    fill: z.boolean().optional().describe("Fill under each line"),
    scaletrim: ScaleTrimSchema.nullable().optional(),
    band_width: z
        .number()
        .positive()
        .nullable()
        .optional()
        .describe(
            "Kernel half-width: in data units, or a fraction of the trimmed range when trimmed; null for the default",
        ),
    intervals: z.number().int().positive().optional().describe("Roughly how many points each line has"),
    fit_labels: z.boolean().optional().describe("Fit the axis margins to the labels; off, the axis sizes are used"),
    grid: chartGridConfigSchema(["values"])
        .nullable()
        .optional()
        .describe("Several values are drawn a cell per value whatever this is; it chooses the layout"),
    grid_layout: ChartGridLayoutSchema.nullable().optional(),
    share_x: z.boolean().optional().describe("One x scale for every cell, for values in comparable units"),
    brush: z
        .record(z.string(), z.tuple([z.number(), z.number()]))
        .optional()
        .describe("The brushed range of each value, in data units, by field; each filters other charts"),
}).describe("Configuration for density curves of numeric values, one per category and value; `param` is unused");

export const CustomBoxPlotConfigSchema = BaseConfigSchema.extend({
    type: z.literal("custom_box_plot").describe("Custom box plot chart type"),
    // Additional custom box plot specific properties
}).describe("Configuration for box plots of precomputed values, as mdvtools' `AbundanceBoxPlot` writes");

export const DensityScatterConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("density_scatter_plot").describe("Density scatter plot chart type"),
    // Additional density scatter specific properties
}).describe("Configuration for density scatter plots showing point density with color intensity");

export const DeckScatterPlotConfigSchema = DeckScatterSharedConfigSchema.extend({
    type: z.literal("DeckScatter").describe("Deck.gl 2D scatter plot chart type"),
    dimension: z.literal("2d").optional().describe("Deck scatter plots default to 2D"),
    axis: ScatterAxis2DSchema.optional().describe("Axis configuration for the 2D scatter view"),
    viewState: OrthographicViewStateSchema.optional().describe("Current deck.gl orthographic view state"),
}).describe("Configuration for the deck.gl 2D scatter plot");

export const DeckContourScatterConfigSchema = DeckScatterSharedConfigSchema.extend({
    type: z.literal("DeckContourScatter").describe("Deck.gl contour-enabled scatter plot chart type"),
    dimension: z.literal("2d").optional().describe("Contour scatter plots render in 2D"),
    axis: ScatterAxis2DSchema.optional().describe("Axis configuration for the contour scatter view"),
    viewState: OrthographicViewStateSchema.optional().describe("Current deck.gl orthographic view state"),
}).describe("Configuration for the deck.gl scatter plot with contour overlays");

export const DeckDensityConfigSchema = DeckScatterSharedConfigSchema.extend({
    type: z.literal("DeckDensity").describe("Legacy alias for the deck.gl contour scatter chart type"),
    dimension: z.literal("2d").optional().describe("Contour scatter plots render in 2D"),
    axis: ScatterAxis2DSchema.optional().describe("Axis configuration for the contour scatter view"),
    viewState: OrthographicViewStateSchema.optional().describe("Current deck.gl orthographic view state"),
}).describe("Configuration for legacy deck.gl density scatter charts");

export const DeckScatter3DConfigSchema = DeckScatterSharedConfigSchema.extend({
    type: z.literal("DeckScatter3D").describe("Deck.gl 3D scatter plot chart type"),
    dimension: z.literal("3d").optional().describe("3D deck scatter plots render in orbit view"),
    viewState: OrbitViewStateSchema.optional().describe("Current deck.gl orbit view state"),
    orbit_axis: z
        .enum(["Y", "Z"])
        .optional()
        .describe("The data axis that points up and that the view orbits round; absent is Z"),
    axis_scales: z
        .tuple([z.number().positive(), z.number().positive(), z.number().positive()])
        .optional()
        .describe("How much to stretch the x, y and z axes; absent is [1, 1, 1]"),
}).describe("Configuration for the deck.gl 3D scatter plot");

// the deck scatter plot under older type names, which saved charts still use
export const DeckScatterPlotDevConfigSchema = DeckScatterPlotConfigSchema.extend({
    type: z.literal("wgl_scatter_plot_dev").describe("Older name for the deck.gl 2D scatter plot"),
});

export const DeckScatter3DDevConfigSchema = DeckScatter3DConfigSchema.extend({
    type: z.literal("wgl_3d_scatter_plot_dev").describe("Older name for the deck.gl 3D scatter plot"),
});

export const DeckSplatterConfigSchema = BaseConfigSchema.extend({
    type: z.literal("DeckSplatter").describe("Splatter plot chart type"),
    category: FieldSpecSchema.optional().describe("Categorical column used for the row layout"),
    ...DensityFieldsConfigSchema.shape,
    ...ContourVisualConfigSchema.shape,
}).describe("Configuration for splatter plots showing density fields across a category-by-field grid");

/** A view position as the Viv and SpatialData charts save it: a 2D target of [x, y], or [x, y, z]. */
const SerializableViewStateSchema = z
    .object({
        target: z.array(z.number()).min(2).max(3).describe("View target in world coordinates"),
        zoom: z.number().optional().describe("Zoom level"),
    })
    .passthrough()
    .describe("Serializable deck.gl view position");

/** Keys the Viv and SpatialData charts share: the region they draw, and keys older configs still carry. */
const SpatialRegionConfigSchema = z.object({
    region: z.string().describe("The region of `dataStore.regions.all_regions` the chart draws"),
    dimension: z.literal("2d").optional().describe("Spatial charts render in 2D"),
    roi: z
        .object({ min_x: z.number(), min_y: z.number(), max_x: z.number(), max_y: z.number() })
        .optional()
        .describe("Unused; older configs have it"),
    json: z.string().optional().describe("Unused; older configs have it"),
    showJson: z.boolean().optional().describe("Unused; older configs have it"),
});

/** The Viv viewer's channel settings, an array per setting with an entry per channel. */
const VivChannelsStoreSchema = z
    .object({
        channelsVisible: z.array(z.boolean()).optional().describe("Whether each channel is shown"),
        colors: z.array(z.array(z.number())).optional().describe("RGB colour of each channel"),
        contrastLimits: z.array(z.array(z.number())).optional().describe("Contrast limits of each channel"),
        brightness: z.array(z.number()).optional().describe("Brightness of each channel"),
        contrast: z.array(z.number()).optional().describe("Contrast of each channel"),
        domains: z.array(z.array(z.number())).optional().describe("Value range of each channel"),
        selections: z
            .array(z.record(z.string(), z.number()))
            .optional()
            .describe("Image plane of each channel, by dimension (e.g. `{ c: 0 }`)"),
    })
    .passthrough()
    .describe("Channel settings of a Viv image");

export const VivMdvRegionReactConfigSchema = DeckScatterSharedConfigSchema.extend({
    ...SpatialRegionConfigSchema.shape,
    type: z.literal("VivMdvRegionReact").describe("Viv image region chart type"),
    viv: z
        .object({
            viewerStore: z
                .object({ viewState: SerializableViewStateSchema.optional() })
                .passthrough()
                .optional()
                .describe("The view position"),
            channelsStore: VivChannelsStoreSchema.optional(),
            imageSettingsStore: z.record(z.string(), z.unknown()).optional().describe("Unused so far"),
        })
        .passthrough()
        .optional()
        .describe("The Viv viewer's state, in the shape of Avivator's stores"),
}).describe("Configuration for the Viv chart: a region's image with the datasource's points over it");

/**
 * The render stack is validated by SpatialData.js's own schema. It is built with another copy of
 * zod, so it is checked in a refinement rather than nested, and its issues are passed on.
 */
const RenderStackSchema = z
    .unknown()
    .superRefine((value, ctx) => {
        const result = renderStackSchema.safeParse(value);
        if (result.success) return;
        for (const issue of result.error.issues) {
            ctx.addIssue({
                code: "custom",
                message: issue.message,
                path: issue.path.map((p) => (typeof p === "symbol" ? String(p) : p)),
            });
        }
    })
    .describe("The layers drawn, as a SpatialData.js render stack (see `renderStackSchema` in @spatialdata/core)");

export const SpatialDataMdvRegionReactConfigSchema = DeckScatterSharedConfigSchema.extend({
    ...SpatialRegionConfigSchema.shape,
    type: z.literal("SpatialDataMdvRegionReact").describe("SpatialData region chart type"),
    grid: SpatialDataGridConfigSchema.nullable().optional(),
    renderStack: RenderStackSchema.optional(),
    viewState: SerializableViewStateSchema.nullable().optional().describe("The view position"),
    regionViewStates: z
        .record(z.string(), SerializableViewStateSchema)
        .optional()
        .describe("Each region's view position in a grid with a cell per region, by region"),
    region_selector: z
        .boolean()
        .optional()
        .describe("Picking regions in the chart filters the datasource to them, as a selection dialog would"),
    selected_regions: z
        .array(z.string())
        .optional()
        .describe("The regions picked in a region selector, by key; the datasource is filtered to them"),
    defaultImageLayer: z
        .object({
            channels: z.record(z.string(), z.unknown()).optional().describe("Channel settings of the image layer"),
            vivLayerProps: z.record(z.string(), z.unknown()).optional().describe("Other image layer props"),
        })
        .optional()
        .describe("Props for the image layer added when the chart has no render stack, as a converted Viv chart has"),
    imageChannelPresets: z
        .array(
            z.object({
                name: z.string().describe("Display name in the Settings dropdown"),
                panelSignature: z
                    .array(z.string())
                    .describe("Sorted unique marker names in the preset, for compatibility checks"),
                rows: z
                    .array(
                        z.object({
                            marker: z.string().describe("Omero / channel label, e.g. DAPI"),
                            color: z.tuple([z.number(), z.number(), z.number()]),
                            contrastLimits: z.tuple([z.number(), z.number()]),
                            visible: z.boolean(),
                            brightness: z.number().optional(),
                            contrast: z.number().optional(),
                        }),
                    )
                    .describe("Active channel rows at save time (capped by Viv MAX_CHANNELS)"),
            }),
        )
        .optional()
        .describe(
            "Named image channel display presets (QuPath-style Settings): markers, colors, contrast, visibility, tone",
        ),
}).describe("Configuration for the SpatialData chart: a region's SpatialData layers with the datasource's points");

export const SingleHeatMapConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("single_heat_map").describe("Interaction matrix chart type"),
    param: FieldSpecsSchema.min(4).describe(
        "The two interacting category columns (rows, columns), the value column, the pivot column, then any group columns",
    ),
    category: z.string().describe("The value of the pivot column whose interactions are shown"),
    color_scale: z
        .object({
            log: z.boolean().optional().describe("Use a log colour scale"),
            min_max: z
                .tuple([z.number(), z.number()])
                .nullable()
                .optional()
                .describe("Colour range; by default the value column's 1% quantiles"),
        })
        .optional()
        .describe("Colour scale for the value column"),
    axis: SvgChartAxesSchema.optional(),
    pivot: z.string().optional().describe("Copied from the Add Chart dialog; `category` is what the chart reads"),
    value: z.string().optional().describe("Copied from the Add Chart dialog; `param[2]` is what the chart reads"),
}).describe(
    "Configuration for the interaction matrix: a value for each pair of categories, for one value of the datasource's pivot column",
);

export const RowChartConfigSchema = BaseConfigSchema.extend({
    ...RowChartSettingsSchema.shape,
    type: z.literal("row_chart").describe("Row chart type"),
}).describe("Configuration for row charts: a bar per category with its count, which filters by category");

export const StackedRowChartConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    type: z.literal("stacked_row_chart").describe("Stacked row chart type"),
    param: categoryParamSchema(
        2,
        "The category column of the rows (y), then the one whose proportions each row is split by (x)",
    ),
    axis: SvgChartAxesSchema.optional(),
    sort: z
        .enum(["default", "size", "name", "composition"])
        .optional()
        .describe("Row order: the column's, by count, by name, or by composition"),
}).describe("Configuration for stacked row charts: a row per category, split by the proportions of another");

/** Settings of the image table chart; its config type is inferred from these (see `imageTableConfig.ts`). */
export const ImageTableSettingsSchema = z.object({
    image_set: z.string().optional().describe("Name of an image set in the datasource's `images`"),
    images: z
        .object({
            image_set: z.string().optional(),
            base_url: z.string().optional(),
            type: z.string().optional(),
        })
        .optional()
        .describe("Older configs: the image set's name, or the images' url prefix and file type"),
    image_width: z
        .number()
        .positive()
        .nullable()
        .optional()
        .describe("Preferred tile width in px; tiles shrink a little so a whole number fit in a row"),
    image_aspect_ratio: z
        .number()
        .positive()
        .nullable()
        .optional()
        .describe("Tile width / height; when unset, the first image that loads sets it (square if none do)"),
    image_label: FieldSpecSchema.nullable().optional().describe("Column shown above each image"),
    image_title: FieldSpecSchema.nullable()
        .optional()
        .describe("Column shown as each tile's tooltip; the image key when unset"),
    margins: z
        .object({ top_bottom: z.number(), left_right: z.number() })
        .optional()
        .describe("Space between tiles in px"),
    sortBy: FieldSpecSchema.nullable().optional().describe("Column the tiles are sorted by"),
    sortOrder: z.boolean().optional().describe("Ascending unless false"),
    pixelated: z.boolean().optional().describe("Draw images without smoothing"),
});

export const ImageTableConfigSchema = BaseConfigSchema.extend({
    ...ChartColorConfigSchema.shape,
    ...ImageTableSettingsSchema.shape,
    type: z.literal("image_table_chart").describe("Image table chart type"),
}).describe("Configuration for the image table: a scrolling grid of one image per row, keyed by `param[0]`");

export const RowSummaryBoxConfigSchema = BaseConfigSchema.extend({
    type: z.literal("row_summary_box").describe("Row summary box chart type"),
    // Additional row summary box specific properties
}).describe("Configuration for row summary boxes displaying aggregated statistics");

export const SelectionDialogConfigSchema = BaseConfigSchema.extend({
    type: z.literal("selection_dialog").describe("Selection dialog chart type"),
    // Additional selection dialog specific properties
}).describe("Configuration for selection dialogs allowing user interaction");

export const GeneInfoSchema = BaseConfigSchema.extend({
    type: z.literal("geneNetwork").describe("Gene or protein information from genenetwork.nl or UniProt"),
    autoScroll: z.boolean().optional().describe("Automatically scroll to highlighted items"),
    source: z.enum(["genenetwork", "uniprot"]).optional().describe("Where card details come from"),
    organism: z.enum(["human", "mouse"]).optional().describe("Species to look identifiers up in (UniProt)"),
    search: z
        .object({
            query: z.string().optional().describe("Substring the identifiers are filtered by"),
            terms: z.array(z.string()).optional().describe("Identifiers the view is limited to"),
        })
        .optional()
        .describe("Search that filters the whole view"),
}).describe(
    "Configuration for chart allowing for selection of genes or proteins with information from genenetwork.nl or UniProt",
);

// Register all chart-specific schemas with the registry, under the chart type (a key of
// `BaseChart.types`) whose configs they describe; `chartConfigSchema.test.ts` checks they agree.
// This establishes the pattern for future co-location of schemas with chart implementations
registerChartConfigSchema("wgl_scatter_plot", ScatterPlotConfigSchema, { version: "1" });
registerChartConfigSchema("bar_chart", BarChartConfigSchema, { version: "1" });
registerChartConfigSchema("heat_map", HeatmapConfigSchema, { version: "1" });
registerChartConfigSchema("category_heatmap", CategoryHeatmapConfigSchema, { version: "1" });
registerChartConfigSchema("dot_plot", DotPlotConfigSchema, { version: "1" });
registerChartConfigSchema("compound_dot_plot", CompoundDotPlotConfigSchema, { version: "1" });
registerChartConfigSchema("split_dot_plot", CompoundDotPlotOldTypeConfigSchema, { version: "1" });
registerChartConfigSchema("box_plot", BoxPlotConfigSchema, { version: "1" });
registerChartConfigSchema("violin_plot", ViolinPlotConfigSchema, { version: "1" });
registerChartConfigSchema("ring_chart", RingChartConfigSchema, { version: "1" });
registerChartConfigSchema("table_chart", TableConfigSchema, { version: "1" });
registerChartConfigSchema("table_chart_react", TableChartReactConfigSchema, { version: "1" });
registerChartConfigSchema("text_box_chart", TextBoxConfigSchema, { version: "1" });
registerChartConfigSchema("wordcloud", WordcloudConfigSchema, { version: "1" });
registerChartConfigSchema("sankey_chart", SankeyConfigSchema, { version: "1" });
registerChartConfigSchema("multi_line_chart", MultiLineChartConfigSchema, { version: "1" });
registerChartConfigSchema("multi_line_chart_react", MultiLineReactConfigSchema, { version: "1" });
registerChartConfigSchema("custom_box_plot", CustomBoxPlotConfigSchema, { version: "1" });
registerChartConfigSchema("density_scatter_plot", DensityScatterConfigSchema, { version: "1" });
registerChartConfigSchema("DeckScatter", DeckScatterPlotConfigSchema, { version: "1" });
registerChartConfigSchema("DeckContourScatter", DeckContourScatterConfigSchema, { version: "1" });
registerChartConfigSchema("DeckDensity", DeckDensityConfigSchema, { version: "1" });
registerChartConfigSchema("DeckScatter3D", DeckScatter3DConfigSchema, { version: "1" });
registerChartConfigSchema("wgl_scatter_plot_dev", DeckScatterPlotDevConfigSchema, { version: "1" });
registerChartConfigSchema("wgl_3d_scatter_plot_dev", DeckScatter3DDevConfigSchema, { version: "1" });
registerChartConfigSchema("DeckSplatter", DeckSplatterConfigSchema, { version: "1" });
registerChartConfigSchema("VivMdvRegionReact", VivMdvRegionReactConfigSchema, { version: "1" });
registerChartConfigSchema("SpatialDataMdvRegionReact", SpatialDataMdvRegionReactConfigSchema, { version: "1" });
registerChartConfigSchema("single_heat_map", SingleHeatMapConfigSchema, { version: "1" });
registerChartConfigSchema("row_chart", RowChartConfigSchema, { version: "1" });
registerChartConfigSchema("stacked_row_chart", StackedRowChartConfigSchema, { version: "1" });
registerChartConfigSchema("image_table_chart", ImageTableConfigSchema, { version: "1" });
registerChartConfigSchema("row_summary_box", RowSummaryBoxConfigSchema, { version: "1" });
registerChartConfigSchema("selection_dialog", SelectionDialogConfigSchema, { version: "1" });
registerChartConfigSchema("geneNetwork", GeneInfoSchema, { version: "1" });

// Build union of all chart configuration types from the registry
// This ensures the union is derived from registered schemas, establishing the pattern
// for future co-location where schemas register themselves as side-effects
const registeredSchemas = getAllChartConfigSchemas();
const allSchemas = registeredSchemas.length > 0 ? [...registeredSchemas, BaseConfigSchema] : [BaseConfigSchema];
export const ChartConfigSchema = z
    .union(allSchemas as [z.ZodTypeAny, z.ZodTypeAny, ...z.ZodTypeAny[]])
    .describe("Union of all possible chart configuration types, allowing for type-safe chart creation");

// Schema for view configuration
export const ViewConfigSchema = z
    .object({
        dataSources: z
            .record(
                z.string(),
                z.object({
                    layout: z
                        .enum(["absolute", "gridstack"])
                        .optional()
                        .describe(
                            "Layout system for positioning charts: absolute for fixed positioning, gridstack for responsive grid",
                        ),
                    panelWidth: z
                        .number()
                        .min(0)
                        .max(100)
                        .optional()
                        .describe("Panel width as percentage of viewport (0-100)"),
                }),
            )
            .describe("Configuration for each datasource in the view"),
        initialCharts: z
            .record(z.string(), z.array(ChartConfigSchema))
            .describe("Initial charts to display for each datasource"),
    })
    .describe("Configuration for a complete view containing multiple datasources and their charts");

// Schema for chart manager configuration
export const ChartManagerConfigSchema = z
    .object({
        initialCharts: z
            .array(ChartConfigSchema)
            .optional()
            .describe("Initial charts to create when the manager starts"),
        all_views: z.array(z.string()).optional().describe("List of all available view names"),
        current_view: z.string().optional().describe("Currently active view name"),
        permission: z.string().optional().describe("Permission level for chart operations"),
        gridstack: z.boolean().optional().describe("Whether to use GridStack for chart layout"),
        chat_enabled: z.boolean().optional().describe("Whether chat functionality is enabled"),
        mdv_api_root: z.string().optional().describe("Root URL for MDV API endpoints"),
        onlyView: ViewConfigSchema.optional().describe("Single view configuration when only one view is needed"),
        show_gallery_on_open: z
            .boolean()
            .optional()
            .describe("Whether to show the gallery view by default when the project is opened"),
    })
    .describe("Top-level configuration for the chart manager controlling the entire dashboard");

// Export types
export type DataType = z.infer<typeof DataTypeSchema>;
export type ParamType = z.infer<typeof ParamTypeSchema>;
export type FieldSpec = z.infer<typeof FieldSpecSchema>;
export type FieldSpecs = z.infer<typeof FieldSpecsSchema>;
export type TooltipConfig = z.infer<typeof TooltipConfigSchema>;
export type BaseConfig = z.infer<typeof BaseConfigSchema>;
export type ChartConfig = z.infer<typeof ChartConfigSchema>;
// export type AddChartDialogConfig = z.infer<typeof AddChartDialogConfigSchema>;
export type ViewConfig = z.infer<typeof ViewConfigSchema>;
export type ChartManagerConfig = z.infer<typeof ChartManagerConfigSchema>;

// Utility function to validate a chart config
export function validateChartConfig(config: unknown): ChartConfig {
    return ChartConfigSchema.parse(config);
}

// Utility function to safely validate a chart config (returns null if invalid)
export function safeValidateChartConfig(config: unknown): ChartConfig | null {
    const result = ChartConfigSchema.safeParse(config);
    return result.success ? result.data : null;
}
