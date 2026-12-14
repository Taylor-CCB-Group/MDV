import { ANCHOR_SKIP, anchorScreen } from "intraspatial/spatial/anchorScreen";

/** What the compute worker is sent: the regions already selected, as plain arrays. */
export type AnchorScreenRequest = {
    anchor: Float64Array;
    features: { name: string; values: Float64Array }[];
    /** Each region's sample; absent: one sample. */
    samples?: string[];
    permutations: number;
    minFinite: number;
    seed: number;
};

/** The screen's long table, one row per (sample, feature), column by column (a `DerivedTable`). */
export type AnchorScreenResponse = {
    size: number;
    columns: {
        row: string[];
        sample: string[];
        feature: string[];
        rho: Float64Array;
        abs_rho: Float64Array;
        p: Float64Array;
        n_finite: Float64Array;
        skip: string[];
    };
};

const SKIP_NAMES = new Map<number, string>(Object.entries(ANCHOR_SKIP).map(([name, code]) => [code, name]));

const escapeKeyPart = (s: string) => s.replace(/[\\|]/g, "\\$&");
/** A screen row's key, `<sample>|<feature>`, each with `|` and `\` escaped so no two pairs share one. */
export const screenRowKey = (sample: string, feature: string) => `${escapeKeyPart(sample)}|${escapeKeyPart(feature)}`;

/**
 * SIMBA's continuous-anchor screen (intraspatial `anchorScreen`, CPU, f64): per sample, Spearman ρ
 * of the anchor against each feature over the regions where both are finite, with p from shuffling
 * the anchor within the sample. Each sample's shuffles are seeded from `seed` and the sample's own
 * name, so its p does not depend on which other samples ran.
 */
export function anchorScreenCompute(req: AnchorScreenRequest): AnchorScreenResponse {
    const r = anchorScreen(
        {
            anchor: req.anchor,
            features: new Map(req.features.map((f) => [f.name, f.values])),
            samples: req.samples,
        },
        { permutations: req.permutations, minFinite: req.minFinite, seed: req.seed },
    );
    const n = r.feature.length;
    const sample = r.sample.map(String);
    return {
        size: n,
        columns: {
            row: sample.map((s, i) => screenRowKey(s, r.feature[i])),
            sample,
            feature: r.feature,
            rho: r.rho,
            abs_rho: r.rho.map(Math.abs),
            p: r.p,
            n_finite: Float64Array.from(r.nFinite),
            skip: Array.from(r.skip, (code) => SKIP_NAMES.get(code) ?? String(code)),
        },
    };
}
