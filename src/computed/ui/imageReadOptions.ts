import type { ChannelRef } from "../ops/zonalStats";

/**
 * What the image-read pickers choose from and offer, as plain functions of a store's description:
 * the patch-statistics panel uses them now, and the inspector (V4) will. Nothing here reads the
 * graph.
 */

/** A store's images and labels elements, as the pickers list them. */
export type StoreImages = {
    /** Each image with its channels' OME labels (undefined where one has none) and its level count. */
    images: { name: string; channels: (string | undefined)[]; levels: number }[];
    labels: { name: string; levels: number }[];
};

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
