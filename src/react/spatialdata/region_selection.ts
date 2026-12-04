/**
 * A SpatialData chart as a region selector: picking regions in it filters its datasource to their
 * rows, as a selection dialog on the region column does, so every other chart on the datasource
 * narrows to them. See `docs/design/region-selector.md`.
 */
import { comparer, reaction, runInAction } from "mobx";
import type { StoredFilters } from "@/charts/viewFilterReadiness";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import {
    moveTilePosition,
    selectByKeyboard,
    selectTile,
    type TileModifiers,
} from "@/react/components/imageTable/imageTableSelection";

/** The key the selector's filter is declared under in the chart's `storedFilters`. */
export const REGION_SELECTION_FILTER = "region_selection";

export type RegionSelectorConfig = {
    id: string;
    /** Picking regions in the chart filters the datasource to them. */
    region_selector?: boolean;
    /** The regions picked, by key, while `region_selector` is on. */
    selected_regions?: string[] | null;
};

/**
 * The regions picked after a click on the region at `position` of `regionKeys`, by the image
 * table's rules: a plain click picks that region alone, Ctrl/Cmd adds or removes it, and Shift
 * picks the range from the anchor (the last region clicked without Shift). The regions come back
 * in the order of `regionKeys`.
 */
export function regionsAfterClick(opts: {
    regionKeys: readonly string[];
    selected: readonly string[];
    anchor: string | null;
    position: number;
    modifiers?: TileModifiers;
}): { regions: string[]; anchor: string } | null {
    const { regionKeys, selected, anchor, position, modifiers } = opts;
    // regions as positions, which is what the image table's rules work in
    const order = regionKeys.map((_, index) => index);
    const current = selected.map((region) => regionKeys.indexOf(region)).filter((index) => index !== -1);
    const anchorIndex = anchor === null ? null : regionKeys.indexOf(anchor);
    const next = selectTile({ order, position, anchor: anchorIndex, current, modifiers });
    if (!next) return null;
    const picked = new Set(next.rows);
    return { regions: regionKeys.filter((_, index) => picked.has(index)), anchor: regionKeys[next.anchor] };
}

/**
 * The regions picked after an arrow key (or Home/End) in a grid of regions with `columns` columns,
 * by the image table's rules: the active region moves one cell, or one row for Up/Down, and is
 * picked alone; with Shift, the range from the anchor to it is picked. Null for any other key.
 */
export function regionsAfterKey(opts: {
    regionKeys: readonly string[];
    /** The region the keys move from: the last one clicked or moved to, if any. */
    active: string | null;
    anchor: string | null;
    key: string;
    shiftKey?: boolean;
    columns: number;
}): { regions: string[]; active: string; anchor: string } | null {
    const { regionKeys, key, shiftKey, columns } = opts;
    const order = regionKeys.map((_, index) => index);
    const found = opts.active === null ? -1 : regionKeys.indexOf(opts.active);
    const from = found === -1 ? null : found;
    const position = moveTilePosition(from, key, columns, regionKeys.length);
    if (position === null) return null;
    const anchorIndex = opts.anchor === null ? null : regionKeys.indexOf(opts.anchor);
    const next = selectByKeyboard({ order, position, anchor: anchorIndex, from, shiftKey });
    const picked = new Set(next.rows);
    return {
        regions: regionKeys.filter((_, index) => picked.has(index)),
        active: regionKeys[position],
        anchor: regionKeys[next.anchor],
    };
}

/** How far an arrow key steps a single view's region: back for Left and Up, on for Right and Down. */
export function stepForKey(key: string) {
    if (key === "ArrowLeft" || key === "ArrowUp") return -1;
    if (key === "ArrowRight" || key === "ArrowDown") return 1;
    return 0;
}

/** The region `delta` steps from `current` in `regionKeys`, wrapping round; the first if `current` isn't there. */
export function stepRegion(regionKeys: readonly string[], current: string | undefined, delta: number) {
    if (regionKeys.length === 0) return undefined;
    const index = current === undefined ? -1 : regionKeys.indexOf(current);
    if (index === -1) return regionKeys[0];
    return regionKeys[(((index + delta) % regionKeys.length) + regionKeys.length) % regionKeys.length];
}

/** The regions a selector filters to: none while it isn't a selector. */
export function selectedRegions(config: RegionSelectorConfig): readonly string[] {
    return config.region_selector ? (config.selected_regions ?? []) : [];
}

type RegionDimension = {
    filter(method: "filterCategories", columns: string[], args: string[]): Promise<boolean>;
    removeFilter(): void;
    destroy(): void;
};

/** What the filter needs of the chart. */
export type RegionSelectorChart = {
    config: RegionSelectorConfig;
    dataStore: {
        name: string;
        regions?: { region_field?: string } | null;
        getDimension(type: "category_dimension"): RegionDimension;
        addListener(id: string, listener: (type: string, data: unknown) => void): void;
        removeListener(id: string): void;
    };
    storedFilters: Pick<StoredFilters, "expect" | "applied">;
    resetButton: HTMLElement;
    updateResetButtonVisibility(): void;
};

/**
 * Keeps the datasource filtered to a selector chart's picked regions, with a dimension of its own:
 * while the chart is a selector and has picked regions, rows outside them are filtered out.
 * "Reset all filters" and the chart's reset button clear the picked regions. Returns a function
 * that removes the filter, for when the chart is removed.
 */
export function filterToSelectedRegions(chart: RegionSelectorChart): () => void {
    const { dataStore, config } = chart;
    const regionField = dataStore.regions?.region_field;
    if (!regionField) return () => {};
    let dimension: RegionDimension | undefined;
    // a later selection supersedes one whose column is still loading
    let latest = 0;
    const clear = () => {
        if ((config.selected_regions ?? []).length > 0) runInAction(() => (config.selected_regions = []));
    };

    // a view that is loading waits for a saved selection to be applied (see `viewFilterReadiness.ts`)
    if (selectedRegions(config).length > 0) chart.storedFilters.expect(REGION_SELECTION_FILTER);
    const apply = async (regions: readonly string[]) => {
        const request = ++latest;
        if (regions.length === 0) {
            dimension?.removeFilter();
            chart.storedFilters.applied(REGION_SELECTION_FILTER);
            chart.updateResetButtonVisibility();
            return;
        }
        try {
            await loadColumn(dataStore.name, regionField);
        } catch (error) {
            console.error(`Region selector: couldn't load the region column "${regionField}"`, error);
            // a loading view needn't wait for a filter that isn't coming
            if (request === latest) chart.storedFilters.applied(REGION_SELECTION_FILTER);
            return;
        }
        if (request !== latest) return;
        dimension ??= dataStore.getDimension("category_dimension");
        const landed = dimension.filter("filterCategories", [regionField], [...regions]);
        chart.storedFilters.applied(REGION_SELECTION_FILTER, landed);
        chart.resetButton.style.display = "inline";
    };
    const stopReacting = reaction(
        () => selectedRegions(config),
        (regions) => void apply(regions),
        { fireImmediately: true, equals: comparer.structural },
    );

    // "Reset all filters" clears the dimension itself; the picked regions go with it
    const listenerId = `${config.id}_region_selection`;
    dataStore.addListener(listenerId, (type, data) => {
        if (type === "filtered" && data === "all_removed") clear();
    });
    // the chart's own reset button also clears any selection drawn on it (`spatial_context.tsx`)
    chart.resetButton.addEventListener("click", clear);

    return () => {
        latest++;
        stopReacting();
        dataStore.removeListener(listenerId);
        chart.resetButton.removeEventListener("click", clear);
        dimension?.destroy();
        dimension = undefined;
    };
}
