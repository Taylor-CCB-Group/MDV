/**
 * Pure layout for the image table: how many tiles fit in a row, how big each one is, and where
 * the image files are. Kept free of React and the DOM so it can be tested directly.
 */

export type ImageTableMargins = { top_bottom: number; left_right: number };

export const DEFAULT_MARGINS: ImageTableMargins = { top_bottom: 10, left_right: 10 };

/** Width used before any image has loaded, when the config gives none. */
export const DEFAULT_IMAGE_WIDTH = 200;

/** Labels are never smaller than this, in px. */
const MIN_LABEL_SIZE = 12;

export type ImageSize = { width: number; height: number };

export type TileLayout = {
    /** Tiles per row (at least 1). */
    columns: number;
    /** Drawn size of each image. */
    imageWidth: number;
    imageHeight: number;
    /** Horizontal distance between the left edges of neighbouring tiles. */
    columnPitch: number;
    /** Height of one row: the space above the image (margin or label) plus the image. */
    rowHeight: number;
    /** Space above each image, which holds the label when there is one. */
    topMargin: number;
    /** Label font size in px; 0 when there is no label. */
    labelSize: number;
    leftMargin: number;
};

function isPositiveFinite(x: unknown): x is number {
    return typeof x === "number" && Number.isFinite(x) && x > 0;
}

/**
 * Width / height of the tiles. A configured ratio wins, so the layout need not depend on any one
 * image; otherwise the first image that loaded; otherwise square, so the table still draws when
 * no image loads.
 */
export function resolveAspectRatio(configured: number | null | undefined, measured: ImageSize | null | undefined) {
    if (isPositiveFinite(configured)) return configured;
    if (measured && isPositiveFinite(measured.width) && isPositiveFinite(measured.height)) {
        return measured.width / measured.height;
    }
    return 1;
}

/** The width a tile would like to be, before it is fitted to the chart. */
export function resolvePreferredWidth(configured: number | null | undefined, measured: ImageSize | null | undefined) {
    if (isPositiveFinite(configured)) return configured;
    if (measured && isPositiveFinite(measured.width)) return measured.width;
    return DEFAULT_IMAGE_WIDTH;
}

/**
 * Fits tiles of about `preferredWidth` into `containerWidth`. Tiles shrink (never grow) so that a
 * whole number fit; when not even one fits it fills the width. This follows the legacy
 * ImageTable, so saved views keep their column count.
 */
export function computeTileLayout(opts: {
    containerWidth: number;
    preferredWidth: number;
    aspectRatio: number;
    margins?: Partial<ImageTableMargins> | null;
    hasLabel?: boolean;
}): TileLayout {
    const lrm = Math.max(0, opts.margins?.left_right ?? DEFAULT_MARGINS.left_right);
    const tbm = Math.max(0, opts.margins?.top_bottom ?? DEFAULT_MARGINS.top_bottom);
    const preferred = Math.max(1, opts.preferredWidth);
    const width = opts.containerWidth;
    let columns: number;
    let imageWidth: number;
    if (!(width > 0)) {
        // not laid out yet: draw one column at the preferred size rather than nothing
        columns = 1;
        imageWidth = preferred;
    } else if (width < preferred + lrm * 2) {
        columns = 1;
        imageWidth = width - lrm * 2;
    } else {
        columns = Math.max(1, Math.ceil((width - lrm) / (preferred + lrm)));
        imageWidth = Math.floor((width - lrm) / columns) - lrm;
    }
    imageWidth = Math.max(1, Math.floor(imageWidth));
    const imageHeight = Math.max(1, Math.round(imageWidth / opts.aspectRatio));
    const labelSize = opts.hasLabel ? Math.max(MIN_LABEL_SIZE, Math.round(imageHeight / 12)) : 0;
    const topMargin = opts.hasLabel ? Math.max(tbm, labelSize + 4) : tbm;
    return {
        columns,
        imageWidth,
        imageHeight,
        columnPitch: imageWidth + lrm,
        rowHeight: imageHeight + topMargin,
        topMargin,
        labelSize,
        leftMargin: lrm,
    };
}

/** Position (in display order) of the first tile in the row at `scrollTop`. */
export function firstVisiblePosition(scrollTop: number, rowHeight: number, columns: number) {
    if (!(rowHeight > 0)) return 0;
    return Math.max(0, Math.floor(scrollTop / rowHeight)) * columns;
}

/** `scrollTop` that puts the row holding `position` at the top. */
export function scrollTopForPosition(position: number, rowHeight: number, columns: number) {
    return Math.floor(position / Math.max(1, columns)) * rowHeight;
}

// ---- image locations -------------------------------------------------------------------------

export type ImageSetMetadata = { base_url: string; type: string; key_column?: string };

export type ImageSourceConfig = {
    param?: unknown;
    image_set?: string;
    images?: { image_set?: string; base_url?: string; type?: string } | null;
};

/**
 * Where the images are. The datasource's image set is preferred, so the url lives in one place;
 * the chart's own `images.base_url` is the fallback for configs without one. `image_set` may be at
 * the top level (Python's `get_image_plot`) or inside `images` (the add-chart dialog).
 */
export function resolveImageSource(
    config: ImageSourceConfig,
    imageSets: Record<string, ImageSetMetadata> | null | undefined,
): { baseUrl: string; type: string } | null {
    const setName = config.image_set ?? config.images?.image_set;
    const set = setName ? imageSets?.[setName] : undefined;
    if (set) return { baseUrl: set.base_url, type: set.type };
    if (config.images?.base_url) {
        return { baseUrl: config.images.base_url, type: config.images.type ?? "png" };
    }
    return null;
}

/**
 * Resolves `base_url` against the project. A base url is a prefix rather than a folder (images
 * `/images/img` with keys `1`, `2` become `/images/img1.png`, ...), so a trailing slash is kept only
 * when the config has one.
 */
export function imageBaseUrl(rawBaseUrl: string, toProjectUrl: (url: string) => string) {
    const url = toProjectUrl(rawBaseUrl);
    return rawBaseUrl.endsWith("/") ? url : url.replace(/\/+$/, "");
}

export function imageUrl(baseUrl: string, key: unknown, type: string) {
    return `${baseUrl}${key}.${type}`;
}
