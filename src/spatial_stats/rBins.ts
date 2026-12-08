import type { RSelection } from "./CrossPcfMatrix";

/** One r the chart shows a matrix for: a bin index, or the mean over all bins. */
export type RBin = number | "mean";

/** Band / matrix accent colours, distinct from the pair (curve) colours. */
export const R_COLOURS = ["#ffc800", "#5fd3ff", "#ff7ad9", "#a8ff5f", "#ffffff"];
export const rColour = (index: number) => R_COLOURS[index % R_COLOURS.length];

/**
 * One r the chart shows, as configured: a distance in the analysis frame's unit (the centre of the
 * bin it was picked as), or the mean over all bins. Distances, not bin indices, so changing the bins
 * (their width, r max) never moves an r: it shows in whichever bin now holds it, and over any
 * sequence of edits it comes back to the bin it was picked as.
 */
export type RAt = number | "mean";

/** The most bins a chart computes. */
export const MAX_BINS = 200;

/** The bins a computation uses: count, outer edge and width. */
export type BinGrid = { nBins: number; rMax: number; width: number };

/** `n` bins of `width`, without float dust (3 × 0.1 is 0.30000000000000004). */
function wholeBins(width: number, n: number) {
    return Number((width * n).toPrecision(12));
}

/**
 * The bins a config asks for: whole bins of `r_bin_width`, as many as reach nearest `r_max`. Both
 * stay as set, so stepping either never changes the other. Past `MAX_BINS` the width gives way: that
 * many bins up to `r_max`.
 */
export function binGrid(c: { r_max: number; r_bin_width: number }): BinGrid {
    const wanted = c.r_max > 0 && c.r_bin_width > 0 ? Math.max(1, Math.round(c.r_max / c.r_bin_width)) : 1;
    if (wanted > MAX_BINS) return { nBins: MAX_BINS, rMax: c.r_max, width: c.r_max / MAX_BINS };
    return { nBins: wanted, rMax: wholeBins(c.r_bin_width, wanted), width: c.r_bin_width };
}

/** The bin holding distance `r` (the lower one on an edge), within `nBins`. */
export function binOf(r: number, width: number, nBins: number) {
    return Math.min(nBins - 1, Math.max(0, Math.ceil(r / width - 1e-9) - 1));
}

/** The distance an r picked as bin `k` is stored as: the bin's centre. */
export function binCentre(k: number, width: number) {
    return Number(((k + 0.5) * width).toPrecision(12));
}

/**
 * The configured r's as bins of a grid, one entry per bin, with the config entries each stands
 * for: after a widening, two r's can share a bin, and show (and are removed) as one.
 */
export function shownBins(rAt: readonly RAt[], width: number, nBins: number): { bins: RBin[]; entries: number[][] } {
    const bins: RBin[] = [];
    const entries: number[][] = [];
    rAt.forEach((r, i) => {
        const b: RBin = r === "mean" ? "mean" : binOf(r, width, nBins);
        const j = bins.indexOf(b);
        if (j < 0) {
            bins.push(b);
            entries.push([i]);
        } else entries[j].push(i);
    });
    return { bins, entries };
}

type Shown = ReturnType<typeof shownBins>;

/** Move shown r `index` to bin `k`, unless another r shows there (so bands and matrices stay one
 *  per r). Only that r's config entries change. */
export function moveRAt(rAt: readonly RAt[], shown: Shown, index: number, k: number, width: number): RAt[] {
    const entries = shown.entries[index];
    if (!entries || shown.bins.some((b, i) => b === k && i !== index)) return [...rAt];
    const [first] = entries;
    return rAt.flatMap((r, i) => (i === first ? [binCentre(k, width)] : entries.includes(i) ? [] : [r]));
}

/** The configured r's plus bin `b`, unless an r already shows there. */
export function addRAt(rAt: readonly RAt[], shown: Shown, b: RBin, width: number): RAt[] {
    if (shown.bins.includes(b)) return [...rAt];
    return [...rAt, b === "mean" ? "mean" : binCentre(b, width)];
}

/** Without shown r `index` (every config entry it stands for); the last one stays, so there is
 *  always a matrix. */
export function removeRAt(rAt: readonly RAt[], shown: Shown, index: number): RAt[] {
    const entries = shown.entries[index];
    if (shown.bins.length <= 1 || !entries) return [...rAt];
    return rAt.filter((_, i) => !entries.includes(i));
}

/**
 * The configured r's, migrating earlier versions: bin indices (`r_bins`, before that one `r_bin`)
 * become the centres of those bins, at the width they were saved with.
 */
export function rAtFrom(c: { r_at?: readonly RAt[]; r_bins?: readonly RBin[]; r_bin?: RBin }, width: number): RAt[] {
    if (c.r_at && c.r_at.length > 0) return [...c.r_at];
    const bins: readonly RBin[] =
        c.r_bins && c.r_bins.length > 0 ? c.r_bins : c.r_bin !== undefined ? [c.r_bin] : ["mean"];
    return bins.map((b) => (b === "mean" ? b : binCentre(b, width)));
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
