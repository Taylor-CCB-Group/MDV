import { action, extendObservable, makeObservable, observable } from "mobx";
import type DataStore from "@/datastore/DataStore";
import type { FieldSpec } from "@/lib/columnTypeHelpers";
import { g } from "@/lib/utils";
import { BaseReactChart } from "@/react/components/BaseReactChart";
import { ImageTableComponent } from "@/react/components/imageTable/ImageTableComponent";
import {
    DEFAULT_MARGINS,
    type ImageSize,
    type ImageTableMargins,
} from "@/react/components/imageTable/imageTableLayout";
import BaseChart, { type BaseConfig } from "./BaseChart";
import type { ColumnName } from "./charts";

export type ImageTableConfig = BaseConfig & {
    /** Name of an image set in the datasource's `images`. */
    image_set?: string;
    /** Older configs name the image set here, or give the url and file type themselves. */
    images?: { image_set?: string; base_url?: string; type?: string };
    /** Preferred tile width in px; tiles shrink a little so a whole number fit. */
    image_width?: number;
    /** Tile width / height. Unset, it comes from the first image that loads (square if none do). */
    image_aspect_ratio?: number;
    image_label?: FieldSpec | null;
    /** Column shown as each tile's tooltip; the image key when unset. */
    image_title?: FieldSpec | null;
    margins?: ImageTableMargins;
    sortBy?: FieldSpec | null;
    /** Ascending unless false. */
    sortOrder?: boolean;
    pixelated?: boolean;
};

const OBSERVED_OPTIONAL_KEYS = [
    "image_width",
    "image_aspect_ratio",
    "image_label",
    "image_title",
    "sortBy",
    "sortOrder",
    "pixelated",
    "color_overlay",
] satisfies (keyof ImageTableConfig)[];

const ASPECT_RATIOS = [
    { name: "From the images", value: "auto" },
    { name: "Square (1:1)", value: "1" },
    { name: "Landscape (4:3)", value: String(4 / 3) },
    { name: "Portrait (3:4)", value: String(3 / 4) },
    { name: "Wide (16:9)", value: String(16 / 9) },
];

/** A scrolling grid with one image per row, such as ROI thumbnails. */
class ImageTableChart extends BaseReactChart<ImageTableConfig> {
    /** Row index to colour when coloured by a column. */
    colorBy?: (row: number) => [r: number, g: number, b: number];
    /** Size of the first image that loaded, for the size setting's range. */
    naturalSize?: ImageSize;

    constructor(dataStore: DataStore, div: HTMLDivElement, config: ImageTableConfig) {
        config.margins = config.margins ?? { ...DEFAULT_MARGINS };
        super(dataStore, div, config, ImageTableComponent);
        // the config is only observable in the keys it was created with: add the settings it
        // lacks so that setting them later is seen. Undefined values are not saved with the view.
        const missing: Record<string, undefined> = {};
        for (const key of OBSERVED_OPTIONAL_KEYS) {
            if (!Object.hasOwn(this.config, key)) missing[key] = undefined;
        }
        extendObservable(this.config, missing);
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

    // These only write the config: the component loads the columns it names, and follows linked
    // ones. They are kept for links and for older views that saved them under `queries`.
    setImageLabel(column: FieldSpec | null) {
        this.config.image_label = column;
    }

    setImageTitle(column: FieldSpec | null) {
        this.config.image_title = column;
    }

    sortBy(column: FieldSpec | null, ascending = this.config.sortOrder ?? true) {
        this.config.sortBy = column;
        this.config.sortOrder = ascending;
    }

    setPixelated(pixelated: boolean) {
        this.config.pixelated = pixelated;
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
                    c.image_aspect_ratio = x === "auto" || !(ratio > 0) ? undefined : ratio;
                },
            }),
            g({
                label: "Pixelated?",
                type: "check",
                current_value: c.pixelated ?? false,
                func: (x) => this.setPixelated(x),
            }),
            g({
                label: "Label",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.image_label === "string" ? c.image_label : "__none__",
                func: (x) => this.setImageLabel(x === "__none__" ? null : x),
            }),
            g({
                label: "Tooltip",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.image_title === "string" ? c.image_title : "__none__",
                func: (x) => this.setImageTitle(x === "__none__" ? null : x),
            }),
            g({
                label: "Sort By",
                type: "dropdown",
                values: [cols, "name", "field"],
                current_value: typeof c.sortBy === "string" ? c.sortBy : "__none__",
                func: (x) => this.sortBy(x === "__none__" ? null : x),
            }),
            g({
                label: "Sort Ascending?",
                type: "check",
                current_value: c.sortOrder ?? true,
                func: (x) => this.sortBy(c.sortBy ?? null, x),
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
