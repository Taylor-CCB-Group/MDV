import { observer } from "mobx-react-lite";
import { stepRegion } from "@/react/spatialdata/region_selection";

const BUTTON = "rounded-sm px-1.5 leading-none hover:bg-white/15 disabled:opacity-40";

/**
 * Previous, a menu of every region and next, over a region selector's single view: choosing a
 * region shows it and filters the datasource to it. See `docs/design/region-selector.md`.
 */
const RegionStepper = observer(function RegionStepper({
    label,
    regionKeys,
    region,
    onRegion,
}: {
    /** What a region is called: the region column's name. */
    label: string;
    regionKeys: readonly string[];
    region: string;
    onRegion: (region: string) => void;
}) {
    const go = (delta: number) => {
        const next = stepRegion(regionKeys, region, delta);
        if (next) onRegion(next);
    };
    const single = regionKeys.length < 2;
    return (
        <fieldset
            className="absolute bottom-3 left-1/2 z-10 m-0 inline-flex -translate-x-1/2 items-center gap-1 rounded-md border-0 px-2 py-1 text-sm text-white"
            style={{ backgroundColor: "rgba(15, 23, 42, 0.76)" }}
            aria-label={`Choose ${label}`}
        >
            <button
                type="button"
                className={BUTTON}
                aria-label={`Previous ${label}`}
                title={`Previous ${label}`}
                disabled={single}
                onClick={() => go(-1)}
            >
                ‹
            </button>
            <select
                className="max-w-56 rounded-sm border-0 bg-transparent px-1 py-0.5 text-sm"
                aria-label={label}
                value={region}
                onChange={(event) => onRegion(event.target.value)}
            >
                {regionKeys.map((key) => (
                    <option key={key} value={key} className="text-black">
                        {key}
                    </option>
                ))}
            </select>
            <button
                type="button"
                className={BUTTON}
                aria-label={`Next ${label}`}
                title={`Next ${label}`}
                disabled={single}
                onClick={() => go(1)}
            >
                ›
            </button>
        </fieldset>
    );
});

export default RegionStepper;
