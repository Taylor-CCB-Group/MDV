import type { RSelection } from "./CrossPcfMatrix";

/** One r the chart shows a matrix for: a bin index, or the mean over all bins. */
export type RBin = number | "mean";

/** Band / matrix accent colours, distinct from the pair (curve) colours. */
export const R_COLOURS = ["#ffc800", "#5fd3ff", "#ff7ad9", "#a8ff5f", "#ffffff"];
export const rColour = (index: number) => R_COLOURS[index % R_COLOURS.length];

/** The configured r's, migrating a chart saved with the single `r_bin` of earlier versions. */
export function rBinsFrom(c: { r_bins?: readonly RBin[]; r_bin?: RBin }): RBin[] {
    if (c.r_bins && c.r_bins.length > 0) return [...c.r_bins];
    return c.r_bin !== undefined ? [c.r_bin] : ["mean"];
}

/** Decimals that show multiples of `width` exactly, or two past its first significant digit when
 *  none does (a third of a unit), so neighbouring bin edges always read differently. */
function decimalsFor(width: number) {
    const most = Math.max(0, Math.ceil(-Math.log10(width))) + 2;
    for (let d = 0; d < most; d++) {
        if (Math.abs(Number(width.toFixed(d)) - width) <= width * 1e-9) return d;
    }
    return most;
}

/**
 * Bin `k` by the range it covers, `[k·dr, (k+1)·dr)`, e.g. "20–30 µm": the way precomputed tables
 * name it (`gr20` is the 20–30 µm bin), where its centre (25) would match nothing.
 */
export function binRangeText(k: number, dr: number, unit: string) {
    const d = decimalsFor(dr);
    const brief = (v: number) => String(Number(v.toFixed(d)));
    return `${brief(k * dr)}–${brief((k + 1) * dr)} ${unit}`;
}

export function toSelection(b: RBin, nBins: number): RSelection {
    return b === "mean" ? { kind: "mean" } : { kind: "bin", k: Math.min(Math.max(0, b), nBins - 1) };
}

/** Index of the numeric r closest to bin `k`, or -1 when there is none. */
export function nearestBin(bins: readonly RBin[], k: number): number {
    let best = -1;
    let dist = Number.POSITIVE_INFINITY;
    bins.forEach((b, i) => {
        if (b === "mean") return;
        const d = Math.abs(b - k);
        if (d < dist) {
            dist = d;
            best = i;
        }
    });
    return best;
}

/** Move r `index` to bin `k` — unless another r is already there, so indices into `bins` (bands,
 *  matrices) stay one-to-one with distinct r's. */
export function moveBin(bins: readonly RBin[], index: number, k: number): RBin[] {
    if (bins.some((b, i) => b === k && i !== index)) return [...bins];
    return bins.map((b, i) => (i === index ? k : b));
}

/** `bins` plus `b`, unless it is already there. */
export function addBin(bins: readonly RBin[], b: RBin): RBin[] {
    return bins.includes(b) ? [...bins] : [...bins, b];
}

/** `bins` without entry `index`; the last one stays, so there is always a matrix. */
export function removeBin(bins: readonly RBin[], index: number): RBin[] {
    return bins.length <= 1 ? [...bins] : bins.filter((_, i) => i !== index);
}

/** Clamp numeric r's to a (possibly reduced) bin count, dropping duplicates that creates. */
export function clampBins(bins: readonly RBin[], nBins: number): RBin[] {
    const out: RBin[] = [];
    for (const b of bins) {
        const c = b === "mean" ? b : Math.min(b, nBins - 1);
        if (!out.includes(c)) out.push(c);
    }
    return out;
}

/** Bins of about `width` up to `rMax`: at least one, at most 200. */
export function binCount(rMax: number, width: number) {
    if (!(width > 0) || !(rMax > 0)) return 1;
    return Math.min(200, Math.max(1, Math.round(rMax / width)));
}

/**
 * New r max and bin count: each chosen r moves to the bin holding its centre (the lower one on a
 * tie), so 20–25 µm becomes 20–30 µm when the bins widen to 10 µm, rather than whatever bin has its
 * old index. By centre, not start: a small change of width (r max stepped with the spinner) leaves
 * every r where it is, where starts would round down a bin at a time.
 */
export function setBins(c: BinsConfig, rMax: number, n: number) {
    const was = c.r_max / c.n_bins;
    const width = rMax / n;
    const moved = c.r_bins.map((b) =>
        b === "mean" ? b : Math.max(0, Math.ceil(((b + 0.5) * was) / width - 1e-9) - 1),
    );
    c.r_max = rMax;
    c.n_bins = n;
    c.r_bins = clampBins(moved, n);
}

/** `n` bins of `width`, without float dust (3 × 0.1 is 0.30000000000000004). */
function wholeBins(width: number, n: number) {
    return Number((width * n).toPrecision(12));
}

type BinsConfig = { r_max: number; n_bins: number; r_bins: RBin[] };

/**
 * A new r max at the current bin width. r max moves to a whole number of bins, rounded in the
 * direction of the change: stepping up from 100 at 5 µm gives 105 rather than staying at 100.
 * The width never changes, so each r keeps its range over any number of edits.
 */
export function setRMax(c: BinsConfig, rMax: number) {
    const width = c.r_max / c.n_bins;
    if (!(width > 0) || !(rMax > 0)) return;
    const bins = rMax / width;
    const n = rMax >= c.r_max ? Math.ceil(bins - 1e-9) : Math.floor(bins + 1e-9);
    const clamped = Math.min(200, Math.max(1, n));
    setBins(c, wholeBins(width, clamped), clamped);
}

/**
 * A new bin width, exactly: r max moves to the nearest whole number of the new bins. Past the bin
 * limit (more than 200 bins) r max stays and the width is as close as the limit allows.
 */
export function setBinWidth(c: BinsConfig, width: number) {
    if (!(width > 0)) return;
    const n = binCount(c.r_max, width);
    if (Math.round(c.r_max / width) > n) setBins(c, c.r_max, n);
    else setBins(c, wholeBins(width, n), n);
}

/** Columns × rows for `m` square matrices in a `width × height` area, maximising each one's side. */
export function matrixGrid(m: number, width: number, height: number): { cols: number; rows: number; side: number } {
    let best = { cols: 1, rows: Math.max(m, 1), side: 0 };
    for (let cols = 1; cols <= Math.max(m, 1); cols++) {
        const rows = Math.ceil(m / cols);
        const side = Math.min(width / cols, height / rows);
        if (side > best.side) best = { cols, rows, side };
    }
    return best;
}
