/**
 * A workspace view as it is saved (ADR 0028): the charts, each with its own data binding and config,
 * the layout, highlights by row key, and the links between charts. It is saved in `views_v2.json`,
 * keyed by view name, which older MDV versions never read.
 *
 * zod is canonical. `pnpm build:schemas` writes it as JSON Schema into
 * `python/mdvtools/schemas/workspace-view.schema.json`, which the server validates saved views
 * against; CI fails if that copy is out of date. Only `zod` is imported, so the generator can load
 * this file outside the browser.
 */
import * as z from "zod";

/** The format's version. A reader refuses a view with a newer one, instead of misreading it. */
export const WORKSPACE_VIEW_VERSION = 2;

/** What a chart, or a highlight, shows: a datasource today, a table instance later. */
export const DataBindingSchema = z
    .object({
        dataSource: z.string().min(1),
    })
    .describe("What a chart or highlight shows. Never only a name in a later version: see ADR 0028.")
    .meta({ id: "DataBinding" });

/**
 * A chart's config, as the chart saves it. Only its type is checked here: each chart type's own
 * schema is still checked in the browser, and only logged, as saved configs don't all conform yet.
 */
export const WorkspaceChartConfigSchema = z
    .looseObject({
        type: z.string().min(1),
    })
    .meta({ id: "ChartConfig" });

export const WorkspaceChartSchema = z
    .object({
        id: z.string().min(1),
        data: DataBindingSchema,
        config: WorkspaceChartConfigSchema,
    })
    .meta({ id: "Chart" });

/** A place on the 12-column grid, in grid units. */
export const GridRectSchema = z
    .object({
        x: z.number().int().nonnegative(),
        y: z.number().int().nonnegative(),
        w: z.number().int().positive(),
        h: z.number().int().positive(),
    })
    .meta({ id: "GridRect" });

/** A tile of a tiling: a chart, tabs of charts, or a split into tiles. */
export type TileValue = string | { tabs: string[]; active: string } | TileSplitValue;
type TileSplitValue = { split: "row" | "column"; sizes: number[]; children: TileValue[] };

export const TileSchema: z.ZodType<TileValue> = z
    .lazy(() =>
        z.union([
            z.string(),
            z.object({ tabs: z.array(z.string()), active: z.string() }),
            z.object({
                split: z.enum(["row", "column"]),
                sizes: z.array(z.number().nonnegative()),
                children: z.array(TileSchema),
            }),
        ]),
    )
    .meta({ id: "Tile" });

export const TilingSchema = z
    .object({
        root: TileSchema,
        height: z.number().nonnegative(),
    })
    .meta({ id: "Tiling" });

export const WorkspaceLayoutSchema = z
    .object({
        mode: z.enum(["grid", "tiling"]),
        /** each chart's place on the grid, hidden charts aside */
        grid: z.record(z.string(), GridRectSchema),
        /** the view's tiling, kept while the grid is shown; null until it is first tiled */
        tiling: TilingSchema.nullable(),
        /** charts taken off the grid but still in the view, and the place each goes back to */
        hidden: z.record(z.string(), GridRectSchema),
        /** charts that keep their place; others flow around them */
        locked: z.array(z.string()),
    })
    .meta({ id: "Layout" });

/** One row's key: a value, or the values of several columns, such as a spatial table's region and instance. */
export const RowKeySchema = z
    .union([z.string(), z.number(), z.array(z.union([z.string(), z.number()])).min(1)])
    .meta({ id: "RowKey" });

export const HighlightSchema = z
    .object({
        data: DataBindingSchema,
        keys: z.array(RowKeySchema),
    })
    .meta({ id: "Highlight" });

/** A link between charts, as the view saved it: each kind has its own fields. */
export const WorkspaceLinkSchema = z
    .looseObject({
        type: z.string().min(1),
    })
    .meta({ id: "Link" });

export const WorkspaceViewSchema = z
    .object({
        version: z.literal(WORKSPACE_VIEW_VERSION),
        charts: z.array(WorkspaceChartSchema),
        layout: WorkspaceLayoutSchema,
        highlights: z.array(HighlightSchema),
        links: z.array(WorkspaceLinkSchema),
        /** the gallery's thumbnail, as a data URL */
        viewImage: z.string().optional(),
    })
    .describe("A workspace view, as saved in views_v2.json (ADR 0028)");

export type WorkspaceView = z.infer<typeof WorkspaceViewSchema>;
export type WorkspaceLayout = z.infer<typeof WorkspaceLayoutSchema>;
