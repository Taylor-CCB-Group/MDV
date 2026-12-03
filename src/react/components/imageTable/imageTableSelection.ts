/**
 * Selection in the image table, in terms of data row indices (what `dataStore.dataHighlighted`
 * takes) and positions in the current display order (filtered and sorted).
 */

export type TileModifiers = { shiftKey?: boolean; ctrlKey?: boolean; metaKey?: boolean };

export type TileSelection = {
    /** Rows to highlight. */
    rows: number[];
    /** Row that a later shift-click or shift-arrow extends from. */
    anchor: number;
};

/** Position of `row` in display order, or -1. */
export function positionOfRow(order: ArrayLike<number>, row: number | null | undefined) {
    if (row === null || row === undefined) return -1;
    for (let i = 0; i < order.length; i++) {
        if (order[i] === row) return i;
    }
    return -1;
}

/** Rows between two positions in display order, inclusive, in display order. */
function rowsBetween(order: ArrayLike<number>, a: number, b: number) {
    const [start, end] = a <= b ? [a, b] : [b, a];
    const rows: number[] = [];
    for (let i = start; i <= end; i++) rows.push(order[i]);
    return rows;
}

/**
 * The selection after clicking the tile at `position`:
 * - a plain click selects that tile alone;
 * - Ctrl/Cmd toggles it in the selection;
 * - Shift selects the range from the anchor (the last tile clicked without Shift) to it,
 *   added to the selection when Ctrl/Cmd is also held.
 *
 * When the anchor is no longer shown (filtered out), Shift acts as a plain click.
 */
export function selectTile(opts: {
    order: ArrayLike<number>;
    position: number;
    anchor: number | null;
    current: ArrayLike<number>;
    modifiers?: TileModifiers;
}): TileSelection | null {
    const { order, position, anchor, modifiers } = opts;
    if (position < 0 || position >= order.length) return null;
    const row = order[position];
    const toggle = !!(modifiers?.ctrlKey || modifiers?.metaKey);
    const current = Array.from(opts.current);
    const anchorPosition = positionOfRow(order, anchor);
    if (modifiers?.shiftKey && anchor !== null && anchorPosition !== -1) {
        const range = rowsBetween(order, anchorPosition, position);
        const rows = toggle ? Array.from(new Set([...current, ...range])) : range;
        return { rows, anchor };
    }
    if (toggle) {
        const rows = current.includes(row) ? current.filter((r) => r !== row) : [...current, row];
        return { rows, anchor: row };
    }
    return { rows: [row], anchor: row };
}

/**
 * Where an arrow (or Home/End) key moves the active tile, or null if the key does nothing here.
 * Left/Right step one tile; Up/Down step one row of the grid. With no active tile, any of them
 * starts at the first tile.
 */
export function moveTilePosition(position: number | null, key: string, columns: number, count: number) {
    if (count <= 0) return null;
    const step: Record<string, number> = {
        ArrowLeft: -1,
        ArrowRight: 1,
        ArrowUp: -Math.max(1, columns),
        ArrowDown: Math.max(1, columns),
    };
    if (key === "Home") return 0;
    if (key === "End") return count - 1;
    if (!(key in step)) return null;
    if (position === null || position < 0 || position >= count) return 0;
    return Math.min(count - 1, Math.max(0, position + step[key]));
}

/**
 * The selection after moving the active tile to `position` with the keyboard: that tile alone, or
 * with Shift the range from the anchor to it. Without an anchor shown, the range starts at the tile
 * the move started `from` (such as a row highlighted before the chart opened).
 */
export function selectByKeyboard(opts: {
    order: ArrayLike<number>;
    position: number;
    anchor: number | null;
    /** Position the move started from, if any. */
    from?: number | null;
    shiftKey?: boolean;
}): TileSelection {
    const { order, position, from, shiftKey } = opts;
    const row = order[position];
    let anchorPosition = positionOfRow(order, opts.anchor);
    if (anchorPosition === -1 && from != null && from >= 0 && from < order.length) anchorPosition = from;
    if (shiftKey && anchorPosition !== -1) {
        return { rows: rowsBetween(order, anchorPosition, position), anchor: order[anchorPosition] };
    }
    return { rows: [row], anchor: row };
}
