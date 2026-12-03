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
 * Moves linked columns that older views saved under `queries` onto the keys they set, so they stay
 * linked now that the chart has no methods to replay them through. Runs on the saved config, before
 * it is deserialised. Mutates and returns `config`.
 */
export function migrateLegacyQueries<T extends { queries?: Record<string, unknown> }>(config: T): T {
    const queries = config.queries;
    if (!queries) return config;
    for (const [method, key] of Object.entries(LEGACY_QUERY_KEYS)) {
        if (!(method in queries)) continue;
        const query = queries[method];
        // a null entry only records that no query was active
        if (query != null) Reflect.set(config, key, query);
        delete queries[method];
    }
    if (Object.keys(queries).length === 0) delete config.queries;
    return config;
}
