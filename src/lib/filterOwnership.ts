export type FilterArrayLike = ArrayLike<number>;
export type RowScopePredicate = (rowIndex: number) => boolean;

type OwnerVisibleRowsInput = {
    aggregateRows: Uint32Array;
    globalFilter: FilterArrayLike;
    localFilter?: FilterArrayLike | null;
    localFilterIsActive?: boolean;
    scopePredicate?: RowScopePredicate | null;
};

export function isRowInOwnedFilterScope(
    rowIndex: number,
    localFilter?: FilterArrayLike | null,
    scopePredicate?: RowScopePredicate | null,
) {
    if (localFilter?.[rowIndex] === 2) {
        return false;
    }
    return scopePredicate ? scopePredicate(rowIndex) : true;
}

export function isRowVisibleToFilterOwner(
    rowIndex: number,
    globalFilter: FilterArrayLike,
    localFilter?: FilterArrayLike | null,
    scopePredicate?: RowScopePredicate | null,
) {
    if (!isRowInOwnedFilterScope(rowIndex, localFilter, scopePredicate)) {
        return false;
    }

    const globalValue = globalFilter[rowIndex] ?? 0;
    if (globalValue === 0) {
        return true;
    }

    return localFilter != null && globalValue === localFilter[rowIndex];
}

export function isRowFilteredByOtherOwner(
    rowIndex: number,
    globalFilter: FilterArrayLike,
    localFilter?: FilterArrayLike | null,
    scopePredicate?: RowScopePredicate | null,
) {
    if (!isRowInOwnedFilterScope(rowIndex, localFilter, scopePredicate)) {
        return false;
    }

    const globalValue = globalFilter[rowIndex] ?? 0;
    if (globalValue === 0) {
        return false;
    }

    return localFilter == null || globalValue !== localFilter[rowIndex];
}

/**
 * Rows the owning chart should draw, scanned from the current global filter (the
 * worker-computed `aggregateRows` can lag behind it). Runs over every row on each filter
 * change, so the per-row test is inlined with the cheap checks first.
 */
export function getOwnerVisibleRows({
    globalFilter,
    localFilter,
    localFilterIsActive = false,
    scopePredicate,
}: OwnerVisibleRowsInput) {
    const local = localFilterIsActive ? (localFilter ?? null) : null;
    const size = globalFilter.length;
    const rows = new Uint32Array(size);
    let count = 0;
    for (let rowIndex = 0; rowIndex < size; rowIndex++) {
        const globalValue = globalFilter[rowIndex] ?? 0;
        if (local) {
            // see isRowVisibleToFilterOwner
            const localValue = local[rowIndex];
            if (localValue === 2) continue;
            if (globalValue !== 0 && globalValue !== localValue) continue;
        } else if (globalValue !== 0) {
            continue;
        }
        if (scopePredicate && !scopePredicate(rowIndex)) continue;
        rows[count++] = rowIndex;
    }
    return rows.slice(0, count);
}

/**
 * Evaluates a chart-scope predicate once over every row, so per-filter work can test a byte
 * instead of calling it: the scope does not change while the filter is being brushed.
 */
export function scopeMaskOf(scopePredicate: RowScopePredicate, size: number) {
    const mask = new Uint8Array(size);
    for (let rowIndex = 0; rowIndex < size; rowIndex++) {
        if (scopePredicate(rowIndex)) mask[rowIndex] = 1;
    }
    return mask;
}

/** The entries of `rows` whose `mask` byte is set, in order. */
export function rowsInMask(rows: Uint32Array, mask: Uint8Array) {
    const out = new Uint32Array(rows.length);
    let count = 0;
    for (let i = 0; i < rows.length; i++) {
        const row = rows[i];
        if (mask[row] === 1) out[count++] = row;
    }
    return out.slice(0, count);
}

type OwnerVisibilityInput = {
    globalFilter: FilterArrayLike;
    localFilter?: FilterArrayLike | null;
    localFilterIsActive?: boolean;
    /** 1 for rows in the chart's scope; see {@link scopeMaskOf}. */
    scopeMask?: Uint8Array | null;
    /** 1 for rows to leave out whatever the filter, e.g. no value in the colour column. */
    hiddenMask?: Uint8Array | null;
};

/**
 * Writes 1 for each row the owning chart should draw and 0 for the rest: the rows
 * {@link getOwnerVisibleRows} lists, as a per-row value for deck.gl's DataFilterExtension, so a
 * points layer can draw every row and only this attribute changes when the filter does.
 */
export function writeOwnerVisibility(
    out: Float32Array,
    { globalFilter, localFilter, localFilterIsActive = false, scopeMask, hiddenMask }: OwnerVisibilityInput,
) {
    const local = localFilterIsActive ? (localFilter ?? null) : null;
    const size = out.length;
    // one simple loop per case and per mask, rather than one loop testing each case per row:
    // this runs over every row on every filter change
    if (local) {
        for (let i = 0; i < size; i++) {
            // see isRowVisibleToFilterOwner
            const g = globalFilter[i];
            const l = local[i];
            out[i] = l !== 2 && (g === 0 || g === l) ? 1 : 0;
        }
    } else {
        for (let i = 0; i < size; i++) out[i] = globalFilter[i] === 0 ? 1 : 0;
    }
    if (scopeMask) {
        for (let i = 0; i < size; i++) if (scopeMask[i] !== 1) out[i] = 0;
    }
    if (hiddenMask) {
        for (let i = 0; i < size; i++) if (hiddenMask[i] === 1) out[i] = 0;
    }
    return out;
}
