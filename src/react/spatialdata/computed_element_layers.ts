import type { Layer } from "@deck.gl/core";
import { Matrix4 } from "@math.gl/core";
import type { RenderStack, RenderStackHostEntry } from "@spatialdata/layers";
import { walkRenderStackEntries } from "@spatialdata/layers";
import { PolygonLayer } from "deck.gl";
import { useEffect, useMemo, useRef, useState } from "react";
import { outputTable } from "@/computed/computedSpec";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import { SamplePulls, type WantedSamples } from "@/computed/samplePulls";
import type DataStore from "@/datastore/DataStore";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { nodeIdFromComputedHostLayerId } from "./host_overlay_ids";

/** The column a computed layer colours by when none is chosen. */
export const DEFAULT_COMPUTED_COLOR_BY = "n_cells";
/** Overlapping patches (half-size stride) cover each other; partly transparent shows that. */
export const DEFAULT_COMPUTED_OPACITY = 0.6;

/**
 * How a computed layer draws its features: `"tiles"`, the non-overlapping footprint the op
 * gives for display (a patch's stride-sized centre square), else `"shapes"`, the features as
 * they are (overlapping patches, at half-size stride).
 */
export type ComputedLayerDraw = "tiles" | "shapes";

/** An element's geometry: four corners per feature, `[x, y] × 4` (see `PatchGridResponse`). */
export function quadGeometry(result: unknown, draw: ComputedLayerDraw = "shapes"): Float32Array | undefined {
    if (typeof result !== "object" || result === null) return undefined;
    if (draw === "tiles" && "tiles" in result && result.tiles instanceof Float32Array) return result.tiles;
    return "geometry" in result && result.geometry instanceof Float32Array ? result.geometry : undefined;
}

/**
 * The analysis frame of a chart's region → the chart's world: the frame's inverse (to the
 * chart datasource's position columns), then `dataToWorld` (the scatter's model matrix).
 * Computed elements are in an analysis frame, so a chart on any datasource in the same frame
 * places them.
 */
export function frameToChartMatrix(chartFrame: { toAnalysis: readonly number[] }, dataToWorld: Matrix4): Matrix4 {
    return dataToWorld.clone().multiplyRight(new Matrix4(chartFrame.toAnalysis).invert());
}

/** {@link frameToChartMatrix} for a chart's datastore and region, once its frame is resolved. */
export function useFrameToChartMatrix(
    dataStore: DataStore,
    region: string | undefined,
    dataToWorld: Matrix4,
): Matrix4 | undefined {
    // kept with what it was resolved for, so a frame for another store or region is never used
    const [resolved, setResolved] = useState<{
        dataStore: DataStore;
        region: string | undefined;
        frame: { toAnalysis: readonly number[] };
    }>();
    useEffect(() => {
        let current = true;
        resolveAnalysisFrame(dataStore, region).then(
            (frame) => current && setResolved({ dataStore, region, frame }),
            (e) => console.error("Computed layers: no analysis frame for this chart", e),
        );
        return () => {
            current = false;
        };
    }, [dataStore, region]);
    const frame = resolved?.dataStore === dataStore && resolved.region === region ? resolved.frame : undefined;
    return useMemo(() => frame && frameToChartMatrix(frame, dataToWorld), [frame, dataToWorld]);
}

/** Rows that pass the store's filters, in `[from, to)`. */
function passingRows(store: ComputedLayerStore, from = 0, to = store.size): Uint32Array {
    const out = new Uint32Array(Math.min(store.filterSize, to - from));
    let n = 0;
    for (let i = from; i < to && n < out.length; i++) if (store.filterArray[i] === 0) out[n++] = i;
    return n === out.length ? out : out.slice(0, n);
}

type ComputedEntry = { entry: RenderStackHostEntry; nodeId: string };

function computedEntries(stack: RenderStack | undefined): ComputedEntry[] {
    if (!stack) return [];
    const out: ComputedEntry[] = [];
    for (const entry of walkRenderStackEntries(stack.entries)) {
        if (entry.kind !== "host") continue;
        const nodeId = nodeIdFromComputedHostLayerId(entry.source.hostLayerId);
        if (nodeId) out.push({ entry, nodeId });
    }
    return out;
}

type DataStoreHost = { dsIndex: Record<string, { dataStore: DataStore } | undefined> };

/** What a computed layer reads of its table's store. */
export type ComputedLayerStore = Pick<
    DataStore,
    "size" | "filterSize" | "filterArray" | "columnIndex" | "getColorFunction"
>;

/** What one computed layer draws, read from its render stack entry, node and table. */
export type ComputedLayerInput = {
    /** The entry's host layer id, as `createMdvHostLayerResolver` looks it up. */
    id: string;
    /** The element's table, once its rows match the geometry. */
    store: ComputedLayerStore | undefined;
    geometry: Float32Array | undefined;
    /** For one sample of a partitioned table: where its rows are in the store. */
    rows?: { offset: number; size: number };
    /** The rows are from before an edit, kept on screen until they recompute. */
    stale?: boolean;
    opacity: number;
    colorBy: string;
};

/** A computed entry of the stack, with its table and whether that table runs per sample. */
type EntryTable = {
    entry: RenderStackHostEntry;
    /** The table the node writes, if it writes one. */
    table: string | undefined;
    /** For a partitioned node: the datasource whose regions are its samples. */
    partition: string | undefined;
};

function entryTables(stack: RenderStack | undefined, computed: ProjectComputed | undefined): EntryTable[] {
    return computedEntries(stack).map(({ entry, nodeId }) => {
        const spec = computed?.runtime.spec(nodeId);
        return { entry, table: spec ? outputTable(spec)?.name : undefined, partition: spec?.partition?.datasource };
    });
}

/**
 * Hold each table while a layer draws it: the new set is acquired before the old is released,
 * so a table in both keeps its binding (and the result it has applied) across the change.
 */
function useHeldTables(computed: ProjectComputed | undefined, tables: readonly (string | undefined)[]) {
    const tablesKey = [...new Set(tables.filter((t) => t !== undefined))].sort().join("\0");
    const held = useRef<(() => void)[]>([]);
    useEffect(() => {
        const previous = held.current;
        held.current = computed && tablesKey ? tablesKey.split("\0").map((name) => computed.acquire(name).release) : [];
        for (const release of previous) release();
    }, [computed, tablesKey]);
    useEffect(
        () => () => {
            for (const release of held.current) release();
            held.current = [];
        },
        [],
    );
}

const layerStyle = (entry: RenderStackHostEntry) => {
    const { opacity, colorBy, draw } = entry.props;
    return {
        opacity: typeof opacity === "number" ? opacity : DEFAULT_COMPUTED_OPACITY,
        colorBy: typeof colorBy === "string" ? colorBy : DEFAULT_COMPUTED_COLOR_BY,
        draw: draw === "shapes" ? ("shapes" as const) : ("tiles" as const),
    };
};

/**
 * One layer's input: the whole table of a node that runs once, or one sample's rows of a
 * partitioned table (`sample`), drawn from that sample's own result.
 */
function layerInput(
    { entry, table, partition }: EntryTable,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
    sample: string | undefined,
): ComputedLayerInput {
    const store = table ? host.dsIndex[table]?.dataStore : undefined;
    const binding = table ? computed?.binding(table) : undefined;
    const { opacity, colorBy, draw } = layerStyle(entry);
    const id = entry.source.hostLayerId;
    if (partition === undefined) {
        const geometry = quadGeometry(binding?.applied, draw);
        return {
            id,
            store: store && geometry && geometry.length === store.size * 8 ? store : undefined,
            geometry,
            opacity,
            colorBy,
        };
    }
    const applied = sample === undefined ? undefined : binding?.appliedSamples.get(sample);
    const geometry = quadGeometry(applied?.result, draw);
    const fits = applied && geometry && store && geometry.length === applied.size * 8;
    const rows = applied && { offset: applied.offset, size: applied.size };
    return {
        id,
        store: fits && applied.offset + applied.size <= store.size ? store : undefined,
        geometry,
        rows,
        stale: sample !== undefined && binding?.staleSamples.has(sample),
        opacity,
        colorBy,
    };
}

/** By value, with the stores and geometry by identity: a replaced store or a new result redraws. */
const inputKey = (i: ComputedLayerInput) =>
    `${i.id}:${i.opacity}:${i.colorBy}:${identity(i.store)}:${identity(i.geometry)}:${i.rows?.offset}:${i.rows?.size}:${i.stale}`;

/**
 * Deck layers for the computed elements in a render stack, by host layer id: the host-layer
 * route of `docs/design/computed-columns.md` (Computed spatial elements and layers).
 *
 * - Each layer **holds its element's table** while it is in the stack (`ProjectComputed.acquire`),
 *   so the node is computed for it without the table being in the view.
 * - It reads the table's store **by name** on every render, so it follows a store replaced by a
 *   recompute without being rebuilt; and the geometry from the result that store holds, so the
 *   two never disagree. Call from an observer.
 * - Rows are drawn **as the table filters them**, coloured by one of its columns through the
 *   store's colour function, as the scatter colours cells. For a partitioned table that spans
 *   every sample computed so far, so samples are coloured on one scale.
 * - A **partitioned** node draws the sample `sampleFor` gives for its partition's datasource
 *   (the chart's region, as that datasource names it); pulling it is `useSamplePulls`'s.
 */
export function useComputedElementLayers(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
    /** Frame → chart world (`useFrameToChartMatrix`); nothing is drawn until it is known. */
    modelMatrix: Matrix4 | undefined,
    sampleFor: (datasource: string) => string | undefined = () => undefined,
): Record<string, Layer | null> {
    const entries = entryTables(stack, computed);
    useHeldTables(
        computed,
        entries.map((e) => e.table),
    );
    const stores = entries.map((e) => (e.table ? host.dsIndex[e.table]?.dataStore : undefined));
    const filterVersion = useFilterVersion(stores);
    const inputs = entries.map((e) =>
        layerInput(e, computed, host, e.partition === undefined ? undefined : sampleFor(e.partition)),
    );
    const inputsKey = inputs.map(inputKey).join("|");

    // biome-ignore lint/correctness/useExhaustiveDependencies: `inputsKey` stands for `inputs`
    return useMemo(() => {
        const layers: Record<string, Layer | null> = {};
        for (const input of inputs) {
            layers[input.id] = modelMatrix ? computedLayer(input, modelMatrix, filterVersion) : null;
        }
        return layers;
    }, [inputsKey, filterVersion, modelMatrix]);
}

/**
 * The samples a chart shows of the partitioned tables in its stack: for each region it shows,
 * the sample `sampleFor` gives for each table's partition datasource. What `useSamplePulls` pulls.
 */
export function wantedSamples(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    regions: readonly string[],
    sampleFor: (datasource: string, region: string) => string | undefined,
): WantedSamples[] {
    const byTable = new Map<string, string[]>();
    for (const { table, partition } of entryTables(stack, computed)) {
        if (!table || partition === undefined || byTable.has(table)) continue;
        const samples = regions.flatMap((r) => {
            const s = sampleFor(partition, r);
            return s === undefined ? [] : [s];
        });
        byTable.set(table, [...new Set(samples)]);
    }
    return [...byTable].map(([table, samples]) => ({ table, samples }));
}

/**
 * A chart's pulls of partitioned tables (`SamplePulls`), for as long as it is mounted. Read its
 * `ask` from an observer to offer the go-ahead.
 */
export function useSamplePulls(
    computed: ProjectComputed | undefined,
    wanted: readonly WantedSamples[],
    visibilityKnown = true,
): SamplePulls | undefined {
    const [pulls, setPulls] = useState<SamplePulls>();
    useEffect(() => {
        if (!computed) return;
        const p = new SamplePulls(computed);
        setPulls(p);
        return () => {
            p.dispose();
            setPulls(undefined);
        };
    }, [computed]);
    const wantedKey = JSON.stringify(wanted);
    // biome-ignore lint/correctness/useExhaustiveDependencies: `wantedKey` stands for `wanted`
    useEffect(() => {
        pulls?.set(wanted, visibilityKnown);
    }, [pulls, wantedKey, visibilityKnown]);
    return pulls;
}

/**
 * The computed layers of a grid by region, by the region whose cell draws them: for each region
 * in view, each partitioned node's sample for that region (the one `useSamplePulls` pulls),
 * placed through the region's frame. A node that runs once draws in no cell: it is not over any
 * one region of the grid. The tables are held by `useComputedElementLayers`.
 */
export function useRegionComputedLayers(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
    dataStore: DataStore,
    regions: readonly string[],
    sampleFor: (datasource: string, region: string) => string | undefined,
    /** The scatter's model matrix: data columns → chart world (as for `useFrameToChartMatrix`). */
    dataToWorld: Matrix4,
): ReadonlyMap<string, Layer[]> {
    const entries = entryTables(stack, computed).filter((e) => e.partition !== undefined);
    const stores = entries.map((e) => (e.table ? host.dsIndex[e.table]?.dataStore : undefined));
    const filterVersion = useFilterVersion(stores);
    const frames = useRegionFrames(dataStore, regions.join("\0"));
    const inputs = regions.flatMap((region) =>
        entries.map((e) => ({
            region,
            input: layerInput(
                e,
                computed,
                host,
                e.partition === undefined ? undefined : sampleFor(e.partition, region),
            ),
        })),
    );
    const inputsKey = inputs.map(({ region, input }) => `${region}/${inputKey(input)}`).join("|");
    // biome-ignore lint/correctness/useExhaustiveDependencies: `inputsKey` stands for `inputs`
    return useMemo(
        () => computedLayersByRegion(inputs, frames, dataToWorld, filterVersion),
        [inputsKey, filterVersion, frames, dataToWorld],
    );
}

/**
 * Each region's layers: an input whose region's frame is known, and whose table and geometry
 * are, drawn through that frame. Pure, so a grid's placement can be checked without a chart.
 */
export function computedLayersByRegion(
    inputs: readonly { region: string; input: ComputedLayerInput }[],
    frames: ReadonlyMap<string, { toAnalysis: readonly number[] }>,
    dataToWorld: Matrix4,
    filterVersion = 0,
): Map<string, Layer[]> {
    const byRegion = new Map<string, Layer[]>();
    for (const { region, input } of inputs) {
        const frame = frames.get(region);
        if (!frame) continue;
        const layer = computedLayer(input, frameToChartMatrix(frame, dataToWorld), filterVersion);
        if (!layer) continue;
        byRegion.set(region, [...(byRegion.get(region) ?? []), layer]);
    }
    return byRegion;
}

/** Each region's analysis frame, by region, once resolved; `regionsKey` is the regions joined by NUL. */
function useRegionFrames(
    dataStore: DataStore,
    regionsKey: string,
): ReadonlyMap<string, { toAnalysis: readonly number[] }> {
    // frames kept across scrolling: a region's frame does not change while its store doesn't
    const cache = useRef<{ dataStore: DataStore; frames: Map<string, { toAnalysis: readonly number[] }> }>(undefined);
    if (cache.current?.dataStore !== dataStore) cache.current = { dataStore, frames: new Map() };
    const [, setVersion] = useState(0);
    useEffect(() => {
        let current = true;
        const known = cache.current;
        const regions = regionsKey ? regionsKey.split("\0") : [];
        for (const region of regions) {
            if (!known || known.frames.has(region)) continue;
            resolveAnalysisFrame(dataStore, region).then(
                (frame) => {
                    known.frames.set(region, frame);
                    if (current) setVersion((v) => v + 1);
                },
                (e) => console.error(`Computed layers: no analysis frame for region "${region}"`, e),
            );
        }
        return () => {
            current = false;
        };
    }, [dataStore, regionsKey]);
    const frames = cache.current.frames;
    const ready = (regionsKey ? regionsKey.split("\0") : []).filter((r) => frames.has(r));
    const readyKey = ready.join("\0");
    // biome-ignore lint/correctness/useExhaustiveDependencies: `readyKey` stands for the frames resolved
    return useMemo(() => new Map(ready.map((r) => [r, frames.get(r) ?? { toAnalysis: [] }])), [readyKey, frames]);
}

/** One computed layer, or null until its table and geometry are there. */
function computedLayer(
    { id, store, geometry, rows, stale, opacity, colorBy }: ComputedLayerInput,
    modelMatrix: Matrix4,
    /** Bumped when the table is filtered or its data changes (`useFilterVersion`). */
    filterVersion: number,
): Layer | null {
    if (!store || !geometry) return null;
    const column = store.columnIndex[colorBy] ? colorBy : undefined;
    const color: (i: number) => number[] = column
        ? store.getColorFunction(column, { asArray: true })
        : () => [255, 200, 0];
    const offset = rows?.offset ?? 0;
    return new PolygonLayer<number>({
        id,
        data: rows ? passingRows(store, rows.offset, rows.offset + rows.size) : passingRows(store),
        getPolygon: (i: number) => {
            const o = (i - offset) * 8;
            const g = geometry;
            return [
                [g[o], g[o + 1]],
                [g[o + 2], g[o + 3]],
                [g[o + 4], g[o + 5]],
                [g[o + 6], g[o + 7]],
            ];
        },
        getFillColor: (i: number) => {
            const [r, g, b] = color(i);
            return [r, g, b, 255];
        },
        // out of date (an edit waiting on a go-ahead, or recomputing): dimmed, outlined in amber
        getLineColor: stale ? [255, 170, 0, 220] : [255, 255, 255, 120],
        lineWidthMinPixels: stale ? 2 : 1,
        stroked: true,
        filled: true,
        opacity: stale ? opacity * 0.5 : opacity,
        modelMatrix,
        pickable: true,
        autoHighlight: true,
        updateTriggers: {
            getFillColor: [colorBy, filterVersion],
            getPolygon: [geometry, offset],
            getLineColor: [stale],
        },
    });
}

const identities = new WeakMap<object, number>();
let nextIdentity = 0;

/** A number for an object's identity, for keys that must change when an object is replaced. */
function identity(o: object | undefined): string {
    if (!o) return "-";
    let n = identities.get(o);
    if (n === undefined) {
        n = nextIdentity++;
        identities.set(o, n);
    }
    return String(n);
}

let nextListenerId = 0;

/** Bumped whenever one of `stores` is filtered or its data changes. */
function useFilterVersion(stores: (DataStore | undefined)[]): number {
    const [version, setVersion] = useState(0);
    const key = stores.map(identity).join("\0");
    // biome-ignore lint/correctness/useExhaustiveDependencies: `key` stands for `stores`, by identity
    useEffect(() => {
        const listeners: [DataStore, string][] = [];
        for (const store of stores) {
            if (!store) continue;
            const id = `computed-element-layer-${nextListenerId++}`;
            store.addListener(id, (type: string) => {
                if (type === "filtered" || type === "data_changed" || type === "column_removed")
                    setVersion((v) => v + 1);
            });
            listeners.push([store, id]);
        }
        return () => {
            for (const [store, id] of listeners) store.removeListener(id);
        };
    }, [key]);
    return version;
}
