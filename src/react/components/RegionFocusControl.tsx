import { observer } from "mobx-react-lite";
import {
    type RegionKey,
    type RegionsLike,
    regionFocusStore,
    removeFocusSlot,
    setFocusSlot,
    stepRegion,
} from "@/links/regionFocus";

/** What the control needs to know about a datasource with regions. */
export type RegionFocusSource = {
    /** The datasource's name, which keys its focus. */
    dataSource: string;
    /** What a region is called: the region column's name. */
    label: string;
    regionKeys: readonly RegionKey[];
};

/** A datasource's regions for the control, or undefined if it has none. */
export function regionFocusSource(dataStore: {
    name: string;
    regions?: RegionsLike | null;
    getColumnName(field: string): string | null | undefined;
}): RegionFocusSource | undefined {
    const regionField = dataStore.regions?.region_field;
    const regionKeys = Object.keys(dataStore.regions?.all_regions ?? {});
    if (!regionField || regionKeys.length === 0) return undefined;
    return {
        dataSource: dataStore.name,
        label: dataStore.getColumnName(regionField) ?? regionField,
        regionKeys,
    };
}

const BUTTON = "rounded-sm px-1 leading-none hover:bg-black/10 disabled:opacity-40 dark:hover:bg-white/10";

/**
 * The view's region focus for one datasource: `‹ region ▾ ›` per slot, with previous and next,
 * `+` to add a slot for a comparison and `×` to remove one. Shown while some chart follows the
 * focus. See `docs/design/region-focus.md`.
 */
const RegionFocusControl = observer(function RegionFocusControl({ source }: { source: RegionFocusSource }) {
    const store = regionFocusStore();
    const { dataSource, label, regionKeys } = source;
    if (!store.hasFollowers(dataSource)) return null;
    const focus = store.get(dataSource);
    // an empty focus still offers its first slot, to choose a region
    const slots: (RegionKey | undefined)[] = focus.length > 0 ? [...focus] : [undefined];
    const setSlot = (slot: number, region: RegionKey | undefined) => {
        if (region) store.set(dataSource, setFocusSlot(store.get(dataSource), slot, region));
    };
    const unused = regionKeys.find((region) => !focus.includes(region));
    // with a comparison, each slot's controls say which slot they are
    const slotName = (slot: number) => (slots.length > 1 ? `${label} ${slot + 1}` : label);

    return (
        <fieldset
            className="m-0 inline-flex min-w-0 items-center gap-2 border-0 p-0 text-xs"
            aria-label={`Focused ${label}`}
        >
            <span className="opacity-70">{label}</span>
            {slots.map((region, slot) => (
                <span
                    // a slot is its position
                    // biome-ignore lint/suspicious/noArrayIndexKey: slots are positions
                    key={slot}
                    className="inline-flex items-center gap-0.5"
                >
                    {slots.length > 1 && <span className="opacity-70">{slot + 1}</span>}
                    <button
                        type="button"
                        className={BUTTON}
                        aria-label={`Previous ${slotName(slot)}`}
                        title={`Previous ${label}`}
                        onClick={() => setSlot(slot, stepRegion(regionKeys, region, -1))}
                    >
                        ‹
                    </button>
                    <select
                        className="max-w-40 rounded-sm border bg-transparent px-1 py-0.5 text-xs"
                        aria-label={`Focused ${slotName(slot)}`}
                        value={region ?? ""}
                        onChange={(event) => setSlot(slot, event.target.value || undefined)}
                    >
                        {region === undefined && <option value="">Choose…</option>}
                        {regionKeys.map((key) => (
                            <option key={key} value={key}>
                                {key}
                            </option>
                        ))}
                    </select>
                    <button
                        type="button"
                        className={BUTTON}
                        aria-label={`Next ${slotName(slot)}`}
                        title={`Next ${label}`}
                        onClick={() => setSlot(slot, stepRegion(regionKeys, region, 1))}
                    >
                        ›
                    </button>
                    {slots.length > 1 && (
                        <button
                            type="button"
                            className={BUTTON}
                            aria-label={`Stop focusing ${slotName(slot)}`}
                            title="Remove"
                            onClick={() => store.set(dataSource, removeFocusSlot(store.get(dataSource), slot))}
                        >
                            ×
                        </button>
                    )}
                </span>
            ))}
            {focus.length > 0 && unused && (
                <button
                    type="button"
                    className={BUTTON}
                    aria-label={`Compare another ${label}`}
                    title={`Compare another ${label}`}
                    onClick={() => setSlot(focus.length, unused)}
                >
                    +
                </button>
            )}
        </fieldset>
    );
});

export default RegionFocusControl;
