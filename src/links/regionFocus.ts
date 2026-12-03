import { action, comparer, get, isObservableObject, makeObservable, observable } from "mobx";

/**
 * Region focus: the view's current regions, as an ordered list of region keys, for each datasource
 * that has regions. Charts opt in to following it with `follow_region_focus`. See
 * `docs/design/region-focus.md`.
 *
 * The value is held here, above any one runtime or `DataStore`, keyed by datasource name, so that
 * replacing a datasource's store (or, later, the runtime) doesn't lose it. `ChartManager` restores
 * it from the view when a view loads and writes it back with the view.
 */

/** How a chart follows the focus: one slot (a position in the list) or every focused region. */
export type RegionFollow = number | "all";

/** A key of `regions.all_regions`. Today it is also the region's label in the region column. */
export type RegionKey = string;

const NO_REGIONS: readonly RegionKey[] = Object.freeze([]);

/** `follow_region_focus` read from a config: null when absent or not a value it can have. */
export function parseRegionFollow(value: unknown): RegionFollow | null {
    if (value === "all") return "all";
    if (typeof value === "number" && Number.isInteger(value) && value >= 0) return value;
    return null;
}

/** A chart's `follow_region_focus`, read so that a chart that starts following later is noticed. */
export function readRegionFollow(config: object): RegionFollow | null {
    const value = isObservableObject(config)
        ? get(config, "follow_region_focus")
        : Reflect.get(config, "follow_region_focus");
    return parseRegionFollow(value);
}

/**
 * The regions a chart following `follow` shows, or null when it keeps its own: it isn't following,
 * its slot is empty, or nothing is focused.
 */
export function followedRegions(focus: readonly RegionKey[], follow: RegionFollow | null): RegionKey[] | null {
    if (follow === null) return null;
    if (follow === "all") return focus.length > 0 ? [...focus] : null;
    const region = focus[follow];
    return region === undefined ? null : [region];
}

/** The region `delta` steps from `current` in `regionKeys`, wrapping round; the first if `current` isn't one. */
export function stepRegion(regionKeys: readonly RegionKey[], current: RegionKey | undefined, delta: number) {
    if (regionKeys.length === 0) return undefined;
    const index = current === undefined ? -1 : regionKeys.indexOf(current);
    if (index === -1) return regionKeys[0];
    const n = regionKeys.length;
    return regionKeys[(((index + delta) % n) + n) % n];
}

/** The focus with `slot` set to `region`; a region already in another slot swaps places with it. */
export function setFocusSlot(focus: readonly RegionKey[], slot: number, region: RegionKey): RegionKey[] {
    const next = [...focus];
    const existing = next.indexOf(region);
    if (slot >= next.length) {
        if (existing !== -1) return next;
        next.push(region);
        return next;
    }
    if (existing !== -1 && existing !== slot) next[existing] = next[slot];
    next[slot] = region;
    return next;
}

/** The focus without `slot`; later slots move up. */
export function removeFocusSlot(focus: readonly RegionKey[], slot: number): RegionKey[] {
    return focus.filter((_, index) => index !== slot);
}

/** The focus with `region` added at the end, or taken out if it is already there (shift-click). */
export function toggleFocusRegion(focus: readonly RegionKey[], region: RegionKey): RegionKey[] {
    return focus.includes(region) ? focus.filter((r) => r !== region) : [...focus, region];
}

/**
 * The cells a grid with a cell per region shows: a cell per focused region, in focus order, while it
 * follows every focused region and some are focused; otherwise every cell.
 */
export function focusedCells<C extends { key: RegionKey }>(
    cells: C[],
    focus: readonly RegionKey[],
    follow: RegionFollow | null,
): C[] {
    if (follow !== "all" || focus.length === 0) return cells;
    const byKey = new Map(cells.map((cell) => [cell.key, cell]));
    return focus.flatMap((region) => byKey.get(region) ?? []);
}

/** A saved focus, kept to the regions the datasource has, without repeats; [] for anything else. */
export function cleanFocus(saved: unknown, regionKeys: readonly RegionKey[]): RegionKey[] {
    if (!Array.isArray(saved)) return [];
    const known = new Set(regionKeys);
    const focus: RegionKey[] = [];
    for (const region of saved) {
        if (typeof region === "string" && known.has(region) && !focus.includes(region)) focus.push(region);
    }
    return focus;
}

/**
 * The categories of the region column that `regions` are. With one merged table of cells, a region
 * is a category of its region column, with the region's key as its label. This, and
 * `followedRegionFilter`, are the only places that rely on that; once a region's cells are a table
 * of their own, a follower switches table instead.
 */
export function regionCategories(regions: readonly RegionKey[]): string[] {
    return [...regions];
}

export class RegionFocusStore {
    /** By datasource name. */
    private readonly focus = observable.map<string, readonly RegionKey[]>({}, { deep: false });
    /** How many charts follow each datasource's focus. */
    private readonly followers = observable.map<string, number>();

    constructor() {
        makeObservable(this, {
            set: action,
            addFollower: action,
            clear: action,
        });
    }

    get(dataSource: string): readonly RegionKey[] {
        return this.focus.get(dataSource) ?? NO_REGIONS;
    }

    set(dataSource: string, regions: readonly RegionKey[]) {
        if (comparer.shallow(this.get(dataSource), regions)) return;
        if (regions.length === 0) this.focus.delete(dataSource);
        else this.focus.set(dataSource, Object.freeze([...regions]));
    }

    hasFollowers(dataSource: string) {
        return (this.followers.get(dataSource) ?? 0) > 0;
    }

    /** Counts a chart as following `dataSource`'s focus until the returned function is called. */
    addFollower(dataSource: string) {
        this.followers.set(dataSource, (this.followers.get(dataSource) ?? 0) + 1);
        let released = false;
        return action(() => {
            if (released) return;
            released = true;
            const count = (this.followers.get(dataSource) ?? 1) - 1;
            if (count > 0) this.followers.set(dataSource, count);
            else this.followers.delete(dataSource);
        });
    }

    /** Forgets every datasource's focus (followers stay counted). */
    clear() {
        this.focus.clear();
    }
}

let pageStore: RegionFocusStore | undefined;

/** The page's region focus: one store, whichever view or runtime is showing. */
export function regionFocusStore(): RegionFocusStore {
    pageStore ??= new RegionFocusStore();
    return pageStore;
}

/**
 * A datasource's `regions` as this module reads it: `DataStore.regions` is untyped, so both fields
 * are checked where they are used.
 */
export type RegionsLike = { region_field?: string; all_regions?: Record<string, unknown> };

type RegionsHolder = { name: string; regions?: RegionsLike | null };
type ViewDataSources = Record<string, { region_focus?: unknown } | undefined>;

/** Sets each datasource's focus to the one saved with the view, or none. */
export function restoreRegionFocus(
    store: RegionFocusStore,
    viewDataSources: ViewDataSources | undefined,
    dataStores: readonly RegionsHolder[],
) {
    action(() => {
        store.clear();
        for (const dataStore of dataStores) {
            const regionKeys = Object.keys(dataStore.regions?.all_regions ?? {});
            if (regionKeys.length === 0) continue;
            store.set(dataStore.name, cleanFocus(viewDataSources?.[dataStore.name]?.region_focus, regionKeys));
        }
    })();
}

/** Writes each datasource's focus into a view's `dataSources` being saved, leaving out empty ones. */
export function writeRegionFocus(store: RegionFocusStore, viewDataSources: ViewDataSources) {
    for (const [name, entry] of Object.entries(viewDataSources)) {
        if (!entry) continue;
        const focus = store.get(name);
        if (focus.length > 0) entry.region_focus = [...focus];
        else entry.region_focus = undefined;
    }
}
