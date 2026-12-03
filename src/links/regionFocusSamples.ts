import { comparer, reaction } from "mobx";
import { type RegionFocusStore, type RegionKey, type RegionsLike, regionFocusStore } from "./regionFocus";

/**
 * A samples table for region focus: a datasource with a row per region, linked to the cells. Its
 * highlighted rows set the focus, and the focus highlights its rows.
 */

/** Marks a highlight made by the focus, so that it is not read back as a new focus. */
export const REGION_FOCUS_HIGHLIGHT_SOURCE = Object.freeze({ regionFocus: true });

type CategoryColumn = { datatype: string; values?: readonly string[]; data?: ArrayLike<number> };
type SamplesStore = {
    name: string;
    links?: Record<string, unknown>;
    columnIndex: Record<string, CategoryColumn | undefined>;
    regions?: RegionsLike | null;
};

const CATEGORY_TYPES = new Set(["text", "text16"]);

/**
 * The samples table for `cells`: a datasource linked to it, in either direction, with a
 * categorical column named like the cells' region column. Undefined when there is none or more
 * than one could be.
 */
export function findSamplesTable<T extends SamplesStore>(cells: SamplesStore, dataStores: readonly T[]) {
    const regionField = cells.regions?.region_field;
    if (!regionField) return undefined;
    const candidates = dataStores.filter((other) => {
        if (other.name === cells.name) return false;
        const linked = !!cells.links?.[other.name] || !!other.links?.[cells.name];
        const column = other.columnIndex[regionField];
        return linked && !!column && CATEGORY_TYPES.has(column.datatype);
    });
    return candidates.length === 1 ? { dataStore: candidates[0], column: regionField } : undefined;
}

/** The rows of a loaded category column whose labels are `regions`, in row order. */
export function rowsForRegions(column: CategoryColumn, regions: readonly RegionKey[]): number[] {
    const { values, data } = column;
    if (!values || !data) return [];
    const codes = new Set(regions.map((region) => values.indexOf(region)).filter((code) => code !== -1));
    const rows: number[] = [];
    for (let row = 0; row < data.length; row++) {
        if (codes.has(data[row])) rows.push(row);
    }
    return rows;
}

/** The regions of `rows` in a loaded category column, in row order, without repeats or unknown regions. */
export function regionsForRows(
    column: CategoryColumn,
    rows: readonly number[],
    regionKeys: readonly RegionKey[],
): RegionKey[] {
    const { values, data } = column;
    if (!values || !data) return [];
    const known = new Set(regionKeys);
    const regions: RegionKey[] = [];
    for (const row of rows) {
        const region = values[data[row]];
        if (region !== undefined && known.has(region) && !regions.includes(region)) regions.push(region);
    }
    return regions;
}

type HighlightingStore = SamplesStore & {
    addListener(id: string, listener: (type: string, data: { indexes?: number[]; source?: unknown }) => void): void;
    removeListener(id: string): void;
    dataHighlighted(indexes: number[], source: unknown): void;
    getHighlightedData?(): number[] | undefined;
};

let nextListenerId = 0;

function sameMembers(a: readonly string[], b: readonly string[]) {
    return a.length === b.length && a.every((item) => b.includes(item));
}

/**
 * Links each datasource with regions to its samples table, if it has one, for as long as the
 * returned function isn't called. `loadColumn` loads a column of a datasource before it is read.
 */
export function linkRegionFocusToSamples<T extends HighlightingStore>(
    dataStores: readonly T[],
    loadColumn: (dataStore: T, column: string) => Promise<unknown>,
    store: RegionFocusStore = regionFocusStore(),
) {
    const disposers: (() => void)[] = [];
    for (const cells of dataStores) {
        const regionKeys = Object.keys(cells.regions?.all_regions ?? {});
        if (regionKeys.length === 0) continue;
        const samples = findSamplesTable(cells, dataStores);
        if (!samples) continue;
        const { dataStore: samplesStore, column } = samples;
        const readColumn = async () => {
            await loadColumn(samplesStore, column);
            return samplesStore.columnIndex[column];
        };

        const listenerId = `region-focus-samples-${nextListenerId++}`;
        samplesStore.addListener(listenerId, (type, data) => {
            if (type !== "data_highlighted" || data.source === REGION_FOCUS_HIGHLIGHT_SOURCE) return;
            const rows = data.indexes ?? [];
            void readColumn().then((loaded) => {
                if (!loaded) return;
                const regions = regionsForRows(loaded, rows, regionKeys);
                // the same regions keep their slots: a highlight lists them in row order
                if (regions.length === 0 || sameMembers(regions, store.get(cells.name))) return;
                store.set(cells.name, regions);
            });
        });
        disposers.push(() => samplesStore.removeListener(listenerId));

        disposers.push(
            reaction(
                () => store.get(cells.name),
                (focus) => {
                    if (focus.length === 0) return;
                    void readColumn().then((loaded) => {
                        if (!loaded || !comparer.shallow(store.get(cells.name), focus)) return;
                        const rows = rowsForRegions(loaded, focus);
                        const current = samplesStore.getHighlightedData?.() ?? [];
                        if (
                            comparer.shallow(
                                [...current].sort((a, b) => a - b),
                                rows,
                            )
                        )
                            return;
                        samplesStore.dataHighlighted(rows, REGION_FOCUS_HIGHLIGHT_SOURCE);
                    });
                },
                { fireImmediately: true },
            ),
        );
    }
    return () => {
        for (const dispose of disposers) dispose();
    };
}
