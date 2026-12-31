/**
 * PROTOTYPE — the saved links by which clicking one chart sets another's colour, title, tooltip or
 * a param to the value clicked (`chart_columnval_link`, and the older `color_by_column`). A copy of
 * `addChartLink` (`src/links/link_utils.ts`), which the old runtime sets up once a view's charts are
 * built, for charts this runtime built: it finds them through the registry, not `ChartManager`.
 */
import { runInAction } from "mobx";
import { z } from "zod";
import type { AnyChart } from "@/charts/chartHost";
import { isColumnLoaded } from "@/lib/columnTypeHelpers";

const chartColumnLinkSchema = z.looseObject({
    type: z.enum(["chart_columnval_link", "color_by_column"]),
    id: z.string().optional(),
    source_chart: z.string(),
    column: z.string(),
    target_charts: z.array(z.string()),
    set_color: z.boolean().optional(),
    set_title: z.boolean().optional(),
    set_tooltip: z.boolean().optional(),
    set_param: z.boolean().optional(),
    param_index: z.number().optional(),
});

type ChartColumnLink = z.infer<typeof chartColumnLinkSchema>;

/** What setting up a link needs: the charts it joins, and loading its column. */
export type ChartLinkHost = {
    chart(chartId: string): AnyChart | undefined;
    ensure(dataSource: string, fields: string[]): Promise<unknown>;
};

/** The chart a saved link listens to, if it is a link set up here. */
export function chartColumnLinkSource(saved: unknown): string | undefined {
    const parsed = chartColumnLinkSchema.safeParse(saved);
    return parsed.success ? parsed.data.source_chart : undefined;
}

/**
 * Sets up a saved link on its source chart, if it is one of the kinds set up here, as the old
 * runtime does. `listenerId` names the source chart's listener, so setting the link up again on a
 * rebuilt chart replaces it. The saved link is not changed: the old runtime gives a link without
 * an id one, and marks a `color_by_column` link as setting the colour, which is read here instead.
 */
export function setUpChartColumnLink(saved: unknown, listenerId: string, host: ChartLinkHost) {
    const parsed = chartColumnLinkSchema.safeParse(saved);
    if (!parsed.success) return;
    const link = parsed.data;
    const source = host.chart(link.source_chart);
    if (!source) {
        console.error(`Chart ${link.source_chart} not found`);
        return;
    }
    const ds = source.dataStore;
    const srcCol = ds.columnIndex[link.column];
    if (!srcCol) {
        console.error(`"${link.type}" link column "${link.column}" not found in dataStore "${ds.name}"`);
        return;
    }
    if (!isColumnLoaded(srcCol)) {
        console.error(`${link.column} not loaded`);
        return;
    }
    const setColor = link.type === "color_by_column" || !!link.set_color;
    if (link.type === "color_by_column") {
        console.warn("legacy color_by_column link type - use chart_columnval_link with set_color=true instead");
    }

    const updateValue = async (newValue: string) => {
        await host.ensure(ds.name, [link.column]);
        for (const chartId of link.target_charts) {
            const target = host.chart(chartId);
            if (!target) continue;
            setTargetValue(target, link, setColor, newValue);
        }
    };

    source.addListener(listenerId, (type, data) => {
        if (type === "cell_clicked") {
            // this is specific to HeatMap cells...
            void updateValue(data.row);
        }
        if (type === "data_highlighted") {
            void updateValue(srcCol.values[srcCol.data[data.indexes[0]]]);
        }
    });
}

/** Sets what the link sets on one of its targets, as `addChartLink` does. */
function setTargetValue(target: AnyChart, link: ChartColumnLink, setColor: boolean, newValue: string) {
    if (setColor) target.colorByColumn?.(newValue);
    if (link.set_title) target.setTitle(newValue);
    if (link.set_tooltip) {
        if (target.setToolTipColumn) target.setToolTipColumn(link.column);
        else if (target.config.tooltip) {
            runInAction(() => {
                target.config.tooltip.column = newValue;
            });
        }
    }
    if (link.set_param) {
        runInAction(() => {
            if (link.param_index === undefined) return;
            if (target.setParamAt) {
                target.setParamAt(link.param_index, newValue);
                return;
            }
            target.config.param[link.param_index] = newValue;
        });
    }
}
