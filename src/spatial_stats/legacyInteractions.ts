import { z } from "zod/v4";
import type { DomainSourceRef } from "./domainSourceRef";
import type { LabelPair } from "./pairSelection";

/**
 * Adapter from a legacy `interactions` datasource (precomputed per-pair stats, one row per
 * cell-type pair and pivot value) to the live cross-PCF chart: highlighting a row points the chart
 * at that pair and, when the pivot is a region, that region. See `docs/design/cell-interactions.md`
 * § Legacy interop. Interim: when interaction sets land, a row highlight becomes a focus instead.
 *
 * The chart follows rows itself (`useFollowLegacyInteractions`): `ChartManager` only filters cells
 * and opens the region, as it always has.
 */

/** The part of an `interactions` link (`InteractionsConfigSchema`) a follower reads. */
const InteractionLinkSchema = z.object({
    interaction_columns: z.array(z.string()).min(2),
    pivot_column: z.string(),
    is_single_region: z.boolean().optional(),
});
export type InteractionLink = z.infer<typeof InteractionLinkSchema>;

/** A legacy interactions table and its link into the datasource named `target`. */
export type InteractionSource<T> = { dataStore: T; link: InteractionLink };

/**
 * Every datasource whose `links` declare legacy interactions into `target`: `links[target].interactions`
 * in its config. A link that doesn't parse is skipped.
 */
export function interactionSourcesInto<T extends { links?: unknown }>(
    dataStores: readonly T[],
    target: string,
): InteractionSource<T>[] {
    return dataStores.flatMap((dataStore) => {
        const parsed = z
            .record(z.string(), z.object({ interactions: InteractionLinkSchema }).partial())
            .safeParse(dataStore.links);
        const link = parsed.success ? parsed.data[target]?.interactions : undefined;
        return link ? [{ dataStore, link }] : [];
    });
}

/** A highlighted legacy row, read through the link's `interaction_columns` and `pivot_column`. */
export type LegacyInteractionRow = { a: string; b: string; pivot?: string | number };

/** A row value as a label: a string, or a number as one; anything else (an out-of-range category
 *  code reads as `undefined`) is none. */
function labelOf(value: unknown): string | undefined {
    if (typeof value === "string") return value;
    if (typeof value === "number" && Number.isFinite(value)) return String(value);
    return undefined;
}

/** The row a highlight names, or undefined when either type has no label. A pivot without one only
 *  means the row names no region. */
export function legacyInteractionRow(a: unknown, b: unknown, pivot: unknown): LegacyInteractionRow | undefined {
    const typeA = labelOf(a);
    const typeB = labelOf(b);
    if (typeA === undefined || typeB === undefined) return undefined;
    return { a: typeA, b: typeB, pivot: labelOf(pivot) };
}

/** What a cross-PCF chart following legacy rows changes. */
export type CrossPcfFollowPatch = { pairs: LabelPair[]; domain_source?: DomainSourceRef };

/** `label` as it appears in `categories`: exactly, else ignoring case (legacy tables were written by
 *  separate pipelines that disagree on capitalisation). */
export function matchCategory(categories: readonly string[], label: string): string | undefined {
    if (categories.includes(label)) return label;
    const lower = label.toLowerCase();
    return categories.find((c) => c.toLowerCase() === lower);
}

/**
 * The patch for a cross-PCF chart when a legacy row is highlighted, or undefined when the row's pair
 * isn't in the chart's cell types. The domain changes only when the pivot names a region (a pivot such
 * as a disease state is a group of regions, which has no domain yet), so a chart following a
 * condition-level table keeps its window.
 */
export function crossPcfFollowPatch(
    row: LegacyInteractionRow,
    typeCategories: readonly string[],
    regions: readonly string[] | undefined,
): CrossPcfFollowPatch | undefined {
    const a = matchCategory(typeCategories, row.a);
    const b = matchCategory(typeCategories, row.b);
    if (!a || !b) return undefined;
    const patch: CrossPcfFollowPatch = { pairs: [{ a, b }] };
    // region keys are strings; a numeric pivot names one all the same
    const pivot = row.pivot === undefined ? undefined : String(row.pivot);
    if (pivot !== undefined && regions?.includes(pivot)) patch.domain_source = { kind: "region", region: pivot };
    return patch;
}
