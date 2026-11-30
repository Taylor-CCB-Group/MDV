/**
 * Datasource schema versions, so a runtime does not misread an entry written by a newer MDV.
 * See `docs/design/computed-columns.md`, "Schema versions, so older runtimes are not confused".
 *
 * An entry with no `schemaVersion` is version 1: every entry written before the field existed.
 * A runtime leaves out any entry newer than it reads, and a view that names one shows it as
 * unavailable rather than failing somewhere unrelated.
 */

/** Newest datasource schema this runtime reads. Bump when an entry's shape changes. */
export const DATASOURCE_SCHEMA_VERSION = 1;

export type UnavailableDataSource = { name: string; schemaVersion: number };

/** The schema version an entry declares; 1 when it has none. */
export function dataSourceSchemaVersion(config: { schemaVersion?: unknown }): number {
    const v = config.schemaVersion;
    return typeof v === "number" && Number.isInteger(v) && v > 0 ? v : 1;
}

/** Splits datasource entries into those this runtime reads and those a newer MDV wrote. */
export function partitionBySchemaVersion<T extends { name: string; schemaVersion?: unknown }>(
    configs: readonly T[],
    readsUpTo = DATASOURCE_SCHEMA_VERSION,
): { readable: T[]; unavailable: UnavailableDataSource[] } {
    const readable: T[] = [];
    const unavailable: UnavailableDataSource[] = [];
    for (const config of configs) {
        const schemaVersion = dataSourceSchemaVersion(config);
        if (schemaVersion > readsUpTo) unavailable.push({ name: config.name, schemaVersion });
        else readable.push(config);
    }
    return { readable, unavailable };
}

export function unavailableMessage({ name, schemaVersion }: UnavailableDataSource) {
    return `"${name}" was made by a newer version of MDV (datasource schema ${schemaVersion}; this one reads up to ${DATASOURCE_SCHEMA_VERSION}), so it can't be shown here`;
}

type ViewData = {
    dataSources: Record<string, unknown>;
    initialCharts?: Record<string, unknown[]>;
};

/**
 * Which of a view's datasources can be shown, and the charts to build for them. A datasource the
 * runtime does not have (unavailable, or simply missing) is withheld with its charts: the view
 * still loads, and `keepWithheldCharts` puts the charts back when the view is saved, so opening a
 * newer project in an older runtime does not lose them.
 */
export function splitViewByAvailability(view: ViewData, has: (name: string) => boolean) {
    const shown: string[] = [];
    const withheld: string[] = [];
    for (const name of Object.keys(view.dataSources)) (has(name) ? shown : withheld).push(name);
    const charts: Record<string, unknown[]> = {};
    for (const [name, list] of Object.entries(view.initialCharts ?? {})) {
        if (has(name)) charts[name] = list;
        else if (!withheld.includes(name)) withheld.push(name);
    }
    return { shown, withheld, charts };
}

/** Adds the withheld datasources' charts, as the view was loaded with them, to a view being saved. */
export function keepWithheldCharts(
    initialCharts: Record<string, unknown[]>,
    loaded: ViewData,
    withheld: readonly string[],
) {
    for (const name of withheld) {
        const charts = loaded.initialCharts?.[name];
        if (charts && !initialCharts[name]) initialCharts[name] = charts;
    }
    return initialCharts;
}
