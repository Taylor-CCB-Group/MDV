import type { ChannelRef } from "../ops/zonalStats";

/**
 * What the image-read pickers choose from and offer, as plain functions of a store's description:
 * the patch-statistics panel uses them now, and the inspector (V4) will. Nothing here reads the
 * graph.
 */

/** A store's images and labels elements, as the pickers list them. */
export type StoreImages = {
    /** Each image with its channels' OME labels (undefined where one has none) and its level count. */
    images: { name: string; channels: (string | undefined)[]; levels: number; grid?: ElementGrid }[];
    labels: { name: string; levels: number; grid?: ElementGrid }[];
};

/**
 * PROTOTYPE: where an element's level-0 pixels sit: its array → analysis-frame matrix and its
 * level-0 size, as the store declares them. Enough to tell whether two elements share a grid.
 */
export type ElementGrid = { toAnalysis: number[]; dims: [number, number] };

/** PROTOTYPE: how a mask's grid relates to the image's. */
export type GridRelation = { same: true } | { same: false; ratio: number; why: string };

const pixelSide = (m: readonly number[]) => Math.sqrt(Math.abs(m[0] * m[5] - m[1] * m[4]));

/** PROTOTYPE: whether `mask` lies on `image`'s grid at level 0, and if not, how its pixels compare. */
export function gridRelation(image: ElementGrid, mask: ElementGrid): GridRelation {
    const close = (a: number, b: number) => Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(a));
    const sameM = image.toAnalysis.every((v, i) => close(v, mask.toAnalysis[i]));
    const sameD = image.dims[0] === mask.dims[0] && image.dims[1] === mask.dims[1];
    if (sameM && sameD) return { same: true };
    const ratio = pixelSide(mask.toAnalysis) / pixelSide(image.toAnalysis);
    const why = !close(ratio, 1)
        ? `pixels ${+ratio.toFixed(3)}× the image's`
        : !sameM
          ? "placed differently"
          : `${mask.dims[0]}×${mask.dims[1]} pixels, not ${image.dims[0]}×${image.dims[1]}`;
    return { same: false, ratio, why };
}

/** A channel as a picker option: `ref` is what a node's params hold for it. */
export type ChannelOption = { index: number; label: string; ref: ChannelRef };

/**
 * An image's channels as picker options. A channel is named by its OME label where that is
 * unique, else by its index, so two channels with one label stay apart.
 */
export function channelOptions(labels: readonly (string | undefined)[]): ChannelOption[] {
    return labels.map((label, index) => {
        if (label !== undefined && labels.indexOf(label) === labels.lastIndexOf(label)) {
            return { index, label, ref: label };
        }
        return { index, label: label === undefined ? `Channel ${index}` : `${label} (${index})`, ref: index };
    });
}

/** The most pyramid levels the resolution picker offers. */
const MAX_LEVELS = 5;

/**
 * The levels a node can read: those every image it reads (the image, and its mask) has, at most
 * five, and always `current`, so a node made elsewhere shows what it reads.
 */
export function levelOptions(levelCounts: readonly number[], current = 0): number[] {
    const n = Math.min(MAX_LEVELS, ...levelCounts.map((c) => Math.max(1, c)));
    return Array.from({ length: Math.max(n, current + 1) }, (_, l) => l);
}

/** A level as the resolution picker names it: above 0, a coarse preview. */
export const levelLabel = (level: number) =>
    level === 0 ? "Full resolution" : `1/${2 ** level} (pyramid level ${level}): coarse preview`;
