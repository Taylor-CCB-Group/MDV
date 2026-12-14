import Dimension from "./Dimension.js";
import { GpuRangeFilterClient, gpuCanEvaluate, gpuFilteringEnabled } from "./gpuRangeFilter";
import { RangeFilterClient } from "./rangeFilterClient";
import { evaluateFilterSpec } from "./rangeFilterEval";

class RangeDimension extends Dimension {
    /**
     * @param {DataStore} parent
     */
    constructor(parent) {
        super(parent);
        this.worker = new Worker(new URL("./binWorker.js?v=1", import.meta.url));
        /** Counts filter requests, cancels and destroy, so a late GPU fallback can tell it is out of date. */
        this._requestSeq = 0;
        /** Arrays passed in place of column names while building the current spec. */
        this._transient = new Set();
        this._destroyed = false;
    }

    filterSquare(args, columns) {
        return this._commitSpec({
            kind: "square",
            data1: this._columnData(columns[0]),
            data2: this._columnData(columns[1]),
            // plain copies: args may be observable proxies, which can't be posted to a worker
            range1: [args.range1[0], args.range1[1]],
            range2: [args.range2[0], args.range2[1]],
        });
    }

    /**
     * Polygon containment filter on x/y columns.
     *
     * args can be either:
     *   - an array of polygon vertices
     *   - { points, regionField, regionValue } to additionally restrict rows to a
     *     specific region value.
     *
     * @param {Array<[number, number]> | { points: Array<[number, number]>, regionField: string, regionValue: string }} args
     *
     */
    filterPoly(args, columns) {
        const points = Array.isArray(args) ? args : args.points;
        const regionField = Array.isArray(args) ? undefined : args.regionField;
        const regionValue = Array.isArray(args) ? undefined : args.regionValue;
        /** @type {import("./rangeFilterEval").PolyFilterSpec} */
        const spec = {
            kind: "poly",
            data1: this._columnData(columns[0]),
            data2: this._columnData(columns[1]),
            points: points.map((pt) => [pt[0], pt[1]]),
        };
        // for region-scoped gates, resolve the wanted region value's index once, up front
        if (regionField && regionValue != null) {
            const regionCol = this.parent.columnIndex[regionField];
            spec.region = {
                data: regionCol?.data ?? null,
                index: regionCol?.values ? regionCol.values.indexOf(regionValue) : -1,
            };
        }
        return this._commitSpec(spec);
    }

    /**
     * Polygon containment on screen, for a 3D chart: the x, y and z columns are projected with
     * `args.matrix` (column-major 4x4, data to pixels) and tested against `args.points` (pixels).
     * @param {{ matrix: ArrayLike<number>, points: Array<[number, number]> }} args
     */
    filterScreenPoly(args, columns) {
        return this._commitSpec(
            {
                kind: "screenPoly",
                data1: this._columnData(columns[0]),
                data2: this._columnData(columns[1]),
                data3: this._columnData(columns[2]),
                matrix: Array.from(args.matrix),
                points: args.points.map((pt) => [pt[0], pt[1]]),
            },
            RangeDimension.asyncScreenFilterMinRows,
        );
    }

    filterRange(args, columns) {
        return this._commitSpec({
            kind: "range",
            data: this.parent.columnIndex[columns[0]].data,
            min: args.min,
            max: args.max,
        });
    }

    /** filterSquare and filterPoly accept typed arrays in place of column names (e.g. screen positions) */
    _columnData(column) {
        if (typeof column === "string") return this.parent.columnIndex[column].data;
        // not a store column: its owner may rewrite it without dataChanged, so the GPU must not reuse a copy
        this._transient.add(column);
        return column;
    }

    /**
     * Evaluates a filter spec on this dimension's filter worker, or synchronously below
     * {@link RangeDimension.asyncFilterMinRows}.
     * @param {import("./rangeFilterEval").FilterSpec} spec
     * @param {number} [asyncMinRows] the row count from which to use the worker
     */
    _commitSpec(spec, asyncMinRows = RangeDimension.asyncFilterMinRows) {
        const transient = this._transient;
        this._transient = new Set();
        const seq = ++this._requestSeq;
        const size = this.parent.size;
        if (size < asyncMinRows) {
            const mask = new Uint8Array(size);
            evaluateFilterSpec(spec, size, mask);
            return this.commitFilter(mask);
        }
        if (gpuFilteringEnabled() && gpuCanEvaluate(spec)) {
            return this.commitFilter(this._evaluateOnGpu(spec, size, transient, seq));
        }
        return this.commitFilter(this._evaluateOnWorker(spec, size));
    }

    _evaluateOnWorker(spec, size) {
        this._filterClient ??= new RangeFilterClient(
            () => new Worker(new URL("./rangeFilterWorker.ts", import.meta.url), { type: "module" }),
        );
        return this._filterClient.evaluate(spec, size);
    }

    /**
     * The GPU path (see `gpuFilteringEnabled` in gpuRangeFilter.ts); falls back to the worker, unless
     * a newer request, a cancel or `destroy` came since (request `seq`): a stale request sent to the
     * worker then could displace the newer one queued there, or start a worker after cleanup.
     */
    async _evaluateOnGpu(spec, size, transient, seq) {
        this._gpuClient ??= GpuRangeFilterClient.create().catch(() => null);
        const gpu = await this._gpuClient;
        // destroyed while the device was being acquired: its client is being destroyed too
        if (this._destroyed) return null;
        const fallBack = () => (seq === this._requestSeq ? this._evaluateOnWorker(spec, size) : null);
        if (!gpu) return fallBack();
        try {
            return await gpu.evaluate(spec, size, transient);
        } catch (e) {
            console.warn("GPU range filter failed; filtering on the worker instead", e);
            return fallBack();
        }
    }

    cancelPendingFilter() {
        this._requestSeq++;
        super.cancelPendingFilter();
        this._filterClient?.cancelQueued();
        this._gpuClient?.then((gpu) => gpu?.cancelQueued());
    }

    getBins(callback, column, config = {}) {
        const col = this.parent.columnIndex[column];
        config.bins = config.bins === undefined ? 10 : config.bins;
        const [min, max] = this.parent.getMinMaxForColumn(column);
        config.min = config.min === undefined ? min : config.min;
        config.max = config.max === undefined ? max : config.max;

        const t = performance.now();
        const action = (e) => {
            console.log(`calculate bins ${col.name} : ${performance.now() - t}`);
            callback(e.data);
        };
        this.worker.onmessage = action;

        this.worker.postMessage([this.filterBuffer, this.parent.filterBuffer, [col.buffer, col.datatype], config]);
    }
    getBinsAsync(column, config = {}) {
        // wasted hours on this, gave up and made a simpler version for unfiltered histogram.
        return new Promise((resolve) => {
            this.getBins(resolve, column, config);
        });
    }

    destroy() {
        this._destroyed = true;
        this._requestSeq++;
        super.destroy();
        this.worker.terminate();
        this._filterClient?.terminate();
        this._gpuClient?.then((gpu) => gpu?.destroy());
    }
}

/**
 * Datasets with fewer rows than this filter synchronously, so the result is visible before
 * `filter()` returns. Larger ones evaluate on the dimension's filter worker; the main thread then
 * only commits the mask.
 *
 * The worker round trip itself is cheap (~0.1ms main thread, ~0.3ms extra latency), so this is
 * about keeping small datasets synchronous rather than about overhead: at 100k rows a sync range
 * filter takes <1ms and a 24-vertex polygon ~7ms; at 1M those are ~5ms and ~60ms. Set to 0 to
 * always use the worker (tests), or Infinity to never use it.
 */
RangeDimension.asyncFilterMinRows = 100_000;

/**
 * As {@link RangeDimension.asyncFilterMinRows}, for `filterScreenPoly`, which projects every row
 * before testing it, so moves to the worker much sooner.
 */
RangeDimension.asyncScreenFilterMinRows = 10_000;

Dimension.types["range_dimension"] = RangeDimension;

export default RangeDimension;
