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
 * Where an element's level-0 pixels sit, as the store declares it: its array → analysis-frame
 * matrix (column-major 4×4) and its level-0 size. Enough to tell whether two share pixels.
 */
export type ElementGrid = { toAnalysis: readonly number[]; dims: readonly [number, number] };

/** Whether two elements have the same level-0 pixels, placed alike. */
export function samePixels(a: ElementGrid, b: ElementGrid): boolean {
    const close = (x: number, y: number) => Math.abs(x - y) <= 1e-9 * Math.max(1, Math.abs(x));
    return (
        a.dims[0] === b.dims[0] &&
        a.dims[1] === b.dims[1] &&
        a.toAnalysis.length === b.toAnalysis.length &&
        a.toAnalysis.every((v, i) => close(v, b.toAnalysis[i]))
    );
}

/**
 * A mask as the picker offers it. `placed` when it is not on the image's pixels, so the node
 * places it by its transformation; undefined where the store's description can't say.
 */
export type MaskOption = { name: string; kind: "labels" | "images"; placed?: boolean };

/**
 * The masks for a node reading `image`: the store's labels elements, then its other images (by
 * their acquired area). Any of them is placed by its transformation when not on the image's pixels.
 */
export function maskOptions(store: StoreImages, image: string): MaskOption[] {
    const own = store.images.find((i) => i.name === image)?.grid;
    const option = (kind: MaskOption["kind"], e: { name: string; grid?: ElementGrid }): MaskOption => ({
        name: e.name,
        kind,
        ...(own && e.grid ? { placed: !samePixels(own, e.grid) } : {}),
    });
    return [
        ...store.labels.map((l) => option("labels", l)),
        ...store.images.filter((i) => i.name !== image).map((i) => option("images", i)),
    ];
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
 * The levels a node can read: those every image it reads has (a mask is placed at any level, so
 * it is not among them), at most five, and always `current`, so a node made elsewhere shows
 * what it reads.
 */
export function levelOptions(levelCounts: readonly number[], current = 0): number[] {
    const n = Math.min(MAX_LEVELS, ...levelCounts.map((c) => Math.max(1, c)));
    const readable = Array.from({ length: n }, (_, l) => l);
    return current < n ? readable : [...readable, current];
}

/**
 * A level as the resolution picker names it: above 0, a coarse preview. Named by level, not by a
 * factor: how much coarser a level is, is the store's transformation to declare.
 */
export const levelLabel = (level: number) =>
    level === 0 ? "Full resolution" : `Pyramid level ${level}: coarse preview`;
