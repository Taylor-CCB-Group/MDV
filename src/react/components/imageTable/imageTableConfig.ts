import type { z } from "zod/v4";
import type { BaseConfig } from "@/charts/BaseChart";
import type { ImageTableSettingsSchema } from "@/charts/schemas/ChartConfigSchema";
import type { FieldSpec } from "@/lib/columnTypeHelpers";
import { DEFAULT_MARGINS, type ImageSize } from "./imageTableLayout";

type SavedImageTableSettings = z.infer<typeof ImageTableSettingsSchema>;

/**
 * The settings that name columns. The schema has their saved form (a column name or a serialised
 * query); once the config is deserialised they hold live queries, which `FieldSpec` describes.
 */
type ImageTableColumnSettings = {
    image_label?: FieldSpec | null;
    image_title?: FieldSpec | null;
    sortBy?: FieldSpec | null;
};

/** The image table's config, as the chart holds it: inferred from `ImageTableSettingsSchema`. */
export type ImageTableConfig = BaseConfig &
    Omit<SavedImageTableSettings, keyof ImageTableColumnSettings> &
    ImageTableColumnSettings;

/** A saved config, which may still have linked columns under `queries` (see {@link adaptImageTableConfig}). */
export type SavedImageTableConfig = ImageTableConfig & { queries?: Record<string, unknown> };

/** What the component reads from the chart besides its config. */
export type ImageTableChartState = {
    /** Row index to colour when coloured by a column. */
    colorBy?: (row: number) => [r: number, g: number, b: number];
    /** Size of the first image that loaded, for the size setting's range. */
    naturalSize?: ImageSize;
};

/**
 * Config keys that older views saved under `queries`, by the method that set them. The image
 * table used to declare these methods in `methodsUsingColumns`; the decorator kept a linked column
 * (such as a RowsAsColsQuery) in `queries[method]` and only the field it resolved to in the key.
 */
const LEGACY_QUERY_KEYS = {
    setImageLabel: "image_label",
    setImageTitle: "image_title",
    sortBy: "sortBy",
} as const;

/**
 * Adapts a saved config before the chart is made from it, which copies it and makes it observable.
 * Doesn't change `saved`.
 *
 * - Linked columns that older views saved under `queries` are moved onto the keys they set, so they
 *   stay linked: the chart has no methods to replay them through.
 * - Every setting gets a value. The config is only observable in the keys it has when it is made,
 *   and the copy drops undefined values, so unset settings are null (or their default) instead.
 */
export function adaptImageTableConfig(saved: SavedImageTableConfig): ImageTableConfig {
    const config: SavedImageTableConfig = { ...saved };
    if (saved.queries) {
        const queries = { ...saved.queries };
        for (const [method, key] of Object.entries(LEGACY_QUERY_KEYS)) {
            if (!(method in queries)) continue;
            // a null entry only records that no query was active
            if (queries[method] != null) Reflect.set(config, key, queries[method]);
            delete queries[method];
        }
        if (Object.keys(queries).length > 0) config.queries = queries;
        else delete config.queries;
    }
    config.margins ??= { ...DEFAULT_MARGINS };
    config.image_width ??= null;
    config.image_aspect_ratio ??= null;
    config.image_label ??= null;
    config.image_title ??= null;
    config.sortBy ??= null;
    config.sortOrder ??= true;
    config.pixelated ??= false;
    config.color_overlay ??= 0;
    return config;
}
