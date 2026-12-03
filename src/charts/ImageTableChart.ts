import { action, makeObservable, observable } from "mobx";
import type DataStore from "@/datastore/DataStore";
import { g } from "@/lib/utils";
import { BaseReactChart } from "@/react/components/BaseReactChart";
import { ImageTableComponent } from "@/react/components/imageTable/ImageTableComponent";
import {
    adaptImageTableConfig,
    type ImageTableChartState,
    type ImageTableConfig,
    type SavedImageTableConfig,
} from "@/react/components/imageTable/imageTableConfig";
import BaseChart from "./BaseChart";
import type { ColumnName } from "./charts";

const ASPECT_RATIOS = [
    { name: "From the images", value: "auto" },
    { name: "Square (1:1)", value: "1" },
    { name: "Landscape (4:3)", value: String(4 / 3) },
    { name: "Portrait (3:4)", value: String(3 / 4) },
    { name: "Wide (16:9)", value: String(16 / 9) },
];

/** A scrolling grid with one image per row, such as ROI thumbnails. */
class ImageTableChart extends BaseReactChart<ImageTableConfig> implements ImageTableChartState {
    colorBy?: ImageTableChartState["colorBy"];
    naturalSize?: ImageTableChartState["naturalSize"];

    constructor(dataStore: DataStore, div: HTMLDivElement, config: SavedImageTableConfig) {
        super(dataStore, div, adaptImageTableConfig(config), ImageTableComponent);
        if (this.config.color_by) {
            //@ts-expect-error color_by legacy options
            this.colorByColumn(this.config.color_by);
        }
        makeObservable(this, {
            colorBy: observable.ref,
            colorByColumn: action,
            colorByDefault: action,
        });
    }

    colorByColumn(column?: ColumnName) {
        if (!column) return this.colorByDefault();
        this.colorBy = this.getColorFunction(column, true);
    }

    colorByDefault() {
        this.config.color_by = undefined;
        this.colorBy = undefined;
    }

    getColorOptions() {
        return { colorby: "all" as const, color_overlay: 0 };
    }

    getSettings() {
        const c = this.config;
        const cols = this.dataStore.getColumnList("all", true);
        const naturalWidth = this.naturalSize?.width;
        return [
            ...super.getSettings(),
            g({
                type: "slider",
                label: "Image Size",
                min: 10,
                max: Math.max(512, (naturalWidth ?? 0) * 4, c.image_width ?? 0),
                current_value: c.image_width ?? naturalWidth ?? 200,
                func: (x) => {
                    c.image_width = Math.round(x);
                },
            }),
            g({
                type: "dropdown",
                label: "Tile Shape",
                values: [ASPECT_RATIOS, "name", "value"],
                current_value: c.image_aspect_ratio ? String(c.image_aspect_ratio) : "auto",
                func: (x) => {
                    const ratio = Number(x);
                    c.image_aspect_ratio = x === "auto" || !(ratio > 0) ? null : ratio;
                },
            }),
            g({
                label: "Pixelated?",
                type: "check",
                current_value: c.pixelated ?? false,
                func: (x) => {
                    c.pixelated = x;
                },
            }),
            g({
                label: "Label",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.image_label === "string" ? c.image_label : "__none__",
                func: (x) => {
                    c.image_label = x === "__none__" ? null : x;
                },
            }),
            g({
                label: "Tooltip",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.image_title === "string" ? c.image_title : "__none__",
                func: (x) => {
                    c.image_title = x === "__none__" ? null : x;
                },
            }),
            g({
                label: "Sort By",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.sortBy === "string" ? c.sortBy : "__none__",
                func: (x) => {
                    c.sortBy = x === "__none__" ? null : x;
                },
            }),
            g({
                label: "Sort Ascending?",
                type: "check",
                current_value: c.sortOrder ?? true,
                func: (x) => {
                    c.sortOrder = x;
                },
            }),
        ];
    }
}

BaseChart.types["image_table_chart"] = {
    class: ImageTableChart,
    name: "Image Table",
    required: ["images"],
    // still needed: columns are preloaded before the chart is made (the view counts as loaded once
    // they are), and column removal checks these keys. See `ChartType.configEntriesUsingColumns`.
    configEntriesUsingColumns: ["image_label", "sortBy", "image_title"],

    init: (config, dataSource, extraControls) => {
        const imageSet = dataSource.images[extraControls.image_set];
        config.param = [imageSet.key_column];
        config.image_set = extraControls.image_set;
        config.sortBy = extraControls.sort_by === "__none__" ? null : extraControls.sort_by;
        config.image_title = extraControls.image_title === "__none__" ? null : extraControls.image_title;
    },
    extra_controls: (dataSource) => {
        const imageSets = Object.keys(dataSource.images ?? {}).map((name) => ({ name, value: name }));
        const columns = dataSource.getColumnList().map((c) => ({ name: c.name, value: c.field }));
        columns.unshift({ name: "None", value: "__none__" });
        return [
            { type: "dropdown", name: "image_set", label: "Image Set", values: imageSets },
            { type: "dropdown", name: "image_title", label: "Tooltip", values: columns },
            { type: "dropdown", name: "sort_by", label: "Sort By", values: columns },
        ];
    },
};

export default ImageTableChart;
