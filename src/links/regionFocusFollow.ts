import { comparer, reaction, runInAction, set } from "mobx";
import type DataStore from "@/datastore/DataStore";
import { g } from "@/lib/utils";
import {
    followedRegions,
    parseRegionFollow,
    type RegionFollow,
    type RegionKey,
    type RegionsLike,
    readRegionFollow,
    regionCategories,
    regionFocusStore,
    setFocusSlot,
} from "./regionFocus";

/**
 * How a chart follows the view's region focus:
 * - `spatial`: it shows one region, by `config.region` (`setRegion`);
 * - `spatial-grid`: a SpatialData chart with a cell per region, which shows a cell per focused
 *   region when following every one (`SpatialRegionGrid`);
 * - `table`: a chart on the cells, narrowed to the focused regions' rows.
 */
export type RegionFollowKind = "spatial" | "spatial-grid" | "table";

type RegionsConfig = { region_field: string; all_regions: Record<string, unknown> };
type FollowConfig = {
    type: string;
    region?: string;
    grid?: { by?: string } | null;
    category_filters?: unknown;
    follow_region_focus?: RegionFollow | null;
};
/** The parts of a chart this module uses. */
type FollowingChart = {
    config: FollowConfig;
    dataStore: Pick<DataStore, "name"> & { regions?: RegionsLike | null };
    setRegion?(region: RegionKey): void;
    setBackgroundFilter?(column?: string): unknown;
};

const SPATIAL_TYPES = new Set(["SpatialDataMdvRegionReact", "VivMdvRegionReact"]);
/** Chart types that a new chart on a datasource with regions follows every focused region in. */
const TABLE_TYPES_FOLLOWING_BY_DEFAULT = new Set([
    "dot_plot",
    "wgl_scatter_plot",
    "stacked_row_chart",
    "DeckScatter",
    "DeckDensity",
]);

function regionsOf(chart: FollowingChart): RegionsConfig | undefined {
    const regions = chart.dataStore.regions;
    const { region_field, all_regions } = regions ?? {};
    return region_field && all_regions ? { region_field, all_regions } : undefined;
}

/** How `chart` can follow the focus, or null if it can't (its datasource has no regions, say). */
export function regionFollowKind(chart: FollowingChart): RegionFollowKind | null {
    if (!regionsOf(chart)) return null;
    const { config } = chart;
    if (SPATIAL_TYPES.has(config.type)) {
        return config.type === "SpatialDataMdvRegionReact" && config.grid?.by === "region" ? "spatial-grid" : "spatial";
    }
    // the legacy charts that narrow their dimension to a region, and React charts with chart-scope
    // filters (`getActiveChartScopeFilters`)
    if (typeof chart.setBackgroundFilter === "function" || Array.isArray(config.category_filters)) return "table";
    return null;
}

/** What a new chart of `type` follows on `dataStore`: set by Add chart, absent for every other chart. */
export function defaultRegionFollow(type: string, dataStore: { regions?: unknown }): RegionFollow | undefined {
    if (!dataStore.regions) return undefined;
    if (SPATIAL_TYPES.has(type)) return 0;
    if (TABLE_TYPES_FOLLOWING_BY_DEFAULT.has(type)) return "all";
    return undefined;
}

/**
 * The region filter that replaces a following chart's own `background_filter`, or null when it
 * keeps its own. With one merged table of cells, following is narrowing to the focused regions'
 * categories of the region column; it is never written into the chart's config, so saved views
 * don't depend on the tables being merged.
 */
export function followedRegionFilter(
    dataStore: FollowingChart["dataStore"],
    config: object,
): { column: string; categories: string[] } | null {
    const regions = dataStore.regions;
    if (!regions?.region_field) return null;
    const followed = followedRegions(regionFocusStore().get(dataStore.name), readRegionFollow(config));
    return followed ? { column: regions.region_field, categories: regionCategories(followed) } : null;
}

/**
 * Keeps `chart` following the focus while its `follow_region_focus` says so: counts it as a
 * follower, gives the focus a first region if it has none, and moves the chart when the focus
 * changes. Returns the function that stops it.
 */
export function followRegionFocus(chart: FollowingChart) {
    const regions = regionsOf(chart);
    if (!regions) return () => {};
    const store = regionFocusStore();
    const dataSource = chart.dataStore.name;
    let releaseFollower: (() => void) | undefined;
    let first = true;
    const dispose = reaction(
        () => ({
            follow: readRegionFollow(chart.config),
            focus: store.get(dataSource),
            kind: regionFollowKind(chart),
        }),
        ({ follow, focus, kind }) => {
            const isFirst = first;
            first = false;
            if (follow !== null && !releaseFollower) releaseFollower = store.addFollower(dataSource);
            if (follow === null && releaseFollower) {
                releaseFollower();
                releaseFollower = undefined;
            }
            // a chart showing one region gives an empty focus its region, so a view starts where it was
            if (follow !== null && focus.length === 0 && kind === "spatial") {
                const region = chart.config.region;
                if (region && region in regions.all_regions) {
                    store.set(dataSource, [region]);
                    return; // this reaction runs again with the new focus
                }
            }
            if (kind === "spatial") {
                const region = followedRegions(focus, follow)?.[0];
                if (region && region !== chart.config.region) chart.setRegion?.(region);
            } else if (kind === "table" && !isFirst) {
                // reads its filter through `followedRegionFilter`; at construction it already has
                void chart.setBackgroundFilter?.();
            }
        },
        { fireImmediately: true, equals: comparer.structural },
    );
    return () => {
        dispose();
        releaseFollower?.();
    };
}

/** Sets a chart's `follow_region_focus`, observably even when its config never had the key. */
export function setRegionFollow(chart: FollowingChart, follow: RegionFollow | null) {
    runInAction(() => set(chart.config, "follow_region_focus", follow ?? undefined));
}

/**
 * Picking a region in a chart's own region dropdown: while it follows a slot, that slot of the
 * view's focus (so the chart and every other follower of the slot move); otherwise only the chart.
 */
export function pickChartRegion(chart: FollowingChart, region: RegionKey) {
    const follow = readRegionFollow(chart.config);
    if (follow !== null && regionFollowKind(chart) === "spatial") {
        const store = regionFocusStore();
        const slot = follow === "all" ? 0 : follow;
        store.set(chart.dataStore.name, setFocusSlot(store.get(chart.dataStore.name), slot, region));
        return;
    }
    chart.setRegion?.(region);
}

const NOT_FOLLOWING = "none";

function followLabel(follow: RegionFollow) {
    return follow === "all" ? "Every focused region" : `Focused region ${follow + 1}`;
}

/** "Follow the view's region": off, every focused region, or one slot. Null for charts that can't follow. */
export function getRegionFollowSetting(chart: FollowingChart) {
    const kind = regionFollowKind(chart);
    if (!kind) return null;
    const current = readRegionFollow(chart.config);
    const slots = Math.max(
        regionFocusStore().get(chart.dataStore.name).length,
        (typeof current === "number" ? current : 0) + 1,
        2,
    );
    const options = [
        { name: "Don't follow", value: NOT_FOLLOWING },
        { name: followLabel("all"), value: "all" },
        ...Array.from({ length: slots }, (_, slot) => ({ name: followLabel(slot), value: String(slot) })),
    ];
    return g({
        type: "dropdown",
        label: "Follow the view's region",
        current_value: current === null ? NOT_FOLLOWING : String(current),
        values: [options, "name", "value"],
        func: (value: string) => {
            setRegionFollow(chart, value === "all" ? "all" : parseRegionFollow(Number(value)));
        },
    });
}
