/**
 * A view in the format the project saves today (`get_view`): a pane per datasource, and each
 * datasource's charts. The workspace runtime reads it with `parsePaneView`, so what reaches the
 * runtime is checked once, here, instead of being trusted wherever it is used. The workspace
 * converts its layout as it opens (`convertPaneView`).
 *
 * Unknown keys are kept: the view is saved again in this format until `views_v2.json`, and what
 * this runtime doesn't read must not be lost.
 */
import { z } from "zod";

/**
 * A chart's config as a view saves it. Only what the runtime reads is checked; the chart reads the
 * rest. The title is not checked: older views saved some as a list (`["genes"]`), which the old
 * runtime shows as text, so the chart is given it as saved (`savedTitle` reads it).
 */
export const savedChartConfigSchema = z.looseObject({
    id: z.string().optional(),
    type: z.string(),
});
export type SavedChartConfig = z.infer<typeof savedChartConfigSchema>;

/** A datasource's pane: its layout and width, and the rows highlighted when the view was saved. */
const paneDataSourceSchema = z.looseObject({
    layout: z.string().optional().catch(undefined),
    panelWidth: z.number().optional().catch(undefined),
    highlight: z.array(z.number()).optional().catch(undefined),
});
export type PaneDataSource = z.infer<typeof paneDataSourceSchema>;

const rawPaneViewSchema = z.looseObject({
    dataSources: z.record(z.string(), paneDataSourceSchema.catch({})).optional(),
    initialCharts: z.record(z.string(), z.array(z.unknown())).optional(),
    links: z.array(z.unknown()).optional(),
});

export type PaneView = {
    /** the view's datasources, each with its pane */
    dataSources: Record<string, PaneDataSource>;
    /** each datasource's charts */
    initialCharts: Record<string, SavedChartConfig[]>;
    /** the links between the view's charts, as saved */
    links: unknown[];
};

export type ParsedPaneView = {
    view: PaneView;
    /** charts left out because their config is not a chart's (no type) */
    rejectedCharts: number;
};

/**
 * Reads a view as the server gives it. Undefined if there is none (a project without views gives
 * null), or if it is not a view at all. A chart whose config is not a chart's is left out and
 * counted, rather than failing the whole view. A view from before `dataSources` was saved shows
 * the datasources its charts use, as the old runtime did.
 */
export function parsePaneView(raw: unknown): ParsedPaneView | undefined {
    const parsed = rawPaneViewSchema.safeParse(raw);
    if (!parsed.success) return undefined;
    const { dataSources, initialCharts = {}, links = [] } = parsed.data;
    let rejectedCharts = 0;
    const charts: Record<string, SavedChartConfig[]> = {};
    for (const [name, list] of Object.entries(initialCharts)) {
        charts[name] = list.flatMap((config) => {
            const chart = savedChartConfigSchema.safeParse(config);
            if (chart.success) return [chart.data];
            rejectedCharts++;
            return [];
        });
    }
    const panes = dataSources ?? Object.fromEntries(Object.keys(charts).map((name) => [name, {}]));
    return { view: { dataSources: panes, initialCharts: charts, links }, rejectedCharts };
}

/** A new view showing these datasources, with no charts. */
export function emptyPaneView(dataSources: readonly string[]): PaneView {
    return {
        dataSources: Object.fromEntries(dataSources.map((name) => [name, {}])),
        initialCharts: Object.fromEntries(dataSources.map((name) => [name, []])),
        links: [],
    };
}

/** The size a chart was saved with, in pixels, if it has a usable one. */
export function savedSize(config: { readonly [key: string]: unknown }): [number, number] | undefined {
    const parsed = z.tuple([z.number().positive(), z.number().positive()]).rest(z.unknown()).safeParse(config.size);
    return parsed.success ? [parsed.data[0], parsed.data[1]] : undefined;
}

/**
 * A saved chart's title as text, as the old runtime shows it: a list's items joined by commas (as
 * a list saved as `["genes"]` shows "genes"), a number as written, anything else none.
 */
export function savedTitle(config: { readonly [key: string]: unknown }): string {
    const title = config.title;
    if (typeof title === "string") return title;
    if (typeof title === "number" || Array.isArray(title)) return String(title);
    return "";
}

const placementSchema = z.object({
    position: z.array(z.number()).optional().catch(undefined),
    size: z.array(z.number()).optional().catch(undefined),
    gsposition: z.array(z.number()).optional().catch(undefined),
    gssize: z.array(z.number()).optional().catch(undefined),
});

/** Where a saved chart was in its pane, so its card can be placed before the chart is built. */
export function savedPlacement(config: { readonly [key: string]: unknown }): z.infer<typeof placementSchema> {
    return placementSchema.parse(config);
}
