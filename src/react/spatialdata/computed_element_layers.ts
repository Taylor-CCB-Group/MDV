import type { Layer } from "@deck.gl/core";
import { Matrix4 } from "@math.gl/core";
import type { RenderStack, RenderStackHostEntry } from "@spatialdata/layers";
import { walkRenderStackEntries } from "@spatialdata/layers";
import { PolygonLayer } from "deck.gl";
import { useEffect, useMemo, useRef, useState } from "react";
import { type ComputedNodeSpec, outputTable } from "@/computed/computedSpec";
import type { ProjectComputed } from "@/computed/derivedDataSources";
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

/** Rows that pass the store's filters. */
function passingRows(store: ComputedLayerStore): Uint32Array {
    const out = new Uint32Array(store.filterSize);
    let n = 0;
    for (let i = 0; i < store.size; i++) if (store.filterArray[i] === 0) out[n++] = i;
    return n === out.length ? out : out.slice(0, n);
}

function computedEntries(stack: RenderStack | undefined): { entry: RenderStackHostEntry; nodeId: string }[] {
    if (!stack) return [];
    const out: { entry: RenderStackHostEntry; nodeId: string }[] = [];
    for (const entry of walkRenderStackEntries(stack.entries)) {
        if (entry.kind !== "host") continue;
        const nodeId = nodeIdFromComputedHostLayerId(entry.source.hostLayerId);
        if (nodeId) out.push({ entry, nodeId });
    }
    return out;
}

type DataStoreHost = { dsIndex: Record<string, { dataStore: DataStore } | undefined> };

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
 *   store's colour function, as the scatter colours cells.
 */
export function useComputedElementLayers(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
    /** Frame → chart world (`useFrameToChartMatrix`); nothing is drawn until it is known. */
    modelMatrix: Matrix4 | undefined,
): Record<string, Layer | null> {
    const { inputs, inputsKey, filterVersion, tablesKey } = useComputedLayerInputs(stack, computed, host);

    // hold each table while a layer draws it: the new set is acquired before the old is released,
    // so a table in both keeps its binding (and the result it has applied) across the change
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

    // biome-ignore lint/correctness/useExhaustiveDependencies: `inputsKey` stands for `inputs`
    return useMemo(() => {
        const layers: Record<string, Layer | null> = {};
        for (const input of inputs)
            layers[input.id] = modelMatrix ? computedLayer(input, modelMatrix, filterVersion) : null;
        return layers;
    }, [inputsKey, filterVersion, modelMatrix]);
}

/**
 * The computed layers of a grid by region, by the region whose cell draws them: each element's
 * own region (`output.coordinates.region`), placed through that region's frame, so a patch grid
 * over one region lands on that region's cell. The tables are held by `useComputedElementLayers`,
 * which the chart calls whether or not it is a grid. An element with no region names no cell.
 */
export function useRegionComputedLayers(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
    dataStore: DataStore,
    /** The scatter's model matrix: data columns → chart world (as for `useFrameToChartMatrix`). */
    dataToWorld: Matrix4,
): ReadonlyMap<string, Layer[]> {
    const { inputs, inputsKey, filterVersion } = useComputedLayerInputs(stack, computed, host);
    const regionsKey = [...new Set(inputs.flatMap((i) => (i.region ? [i.region] : [])))].sort().join("\0");
    const frames = useRegionFrames(dataStore, regionsKey);
    // biome-ignore lint/correctness/useExhaustiveDependencies: `inputsKey` stands for `inputs`
    return useMemo(
        () => computedLayersByRegion(inputs, frames, dataToWorld, filterVersion),
        [inputsKey, filterVersion, frames, dataToWorld],
    );
}

/** What a computed layer reads of its table's store. */
export type ComputedLayerStore = Pick<
    DataStore,
    "size" | "filterSize" | "filterArray" | "columnIndex" | "getColorFunction"
>;

/** What one computed layer draws, read from its render stack entry, node and table. */
export type ComputedLayerInput = {
    /** The entry's host layer id, as `createMdvHostLayerResolver` looks it up. */
    id: string;
    /** The region the element is in (`output.coordinates.region`), if it names one. */
    region: string | undefined;
    /** The element's table, once its rows match the geometry. */
    store: ComputedLayerStore | undefined;
    geometry: Float32Array | undefined;
    opacity: number;
    colorBy: string;
};

/**
 * Each region's layers: an input whose region's frame is known, and whose table and geometry
 * are, drawn through that frame. Pure, so a grid's placement can be checked without a chart.
 */
export function computedLayersByRegion(
    inputs: readonly ComputedLayerInput[],
    frames: ReadonlyMap<string, { toAnalysis: readonly number[] }>,
    dataToWorld: Matrix4,
    filterVersion = 0,
): Map<string, Layer[]> {
    const byRegion = new Map<string, Layer[]>();
    for (const input of inputs) {
        const frame = input.region === undefined ? undefined : frames.get(input.region);
        if (!input.region || !frame) continue;
        const layer = computedLayer(input, frameToChartMatrix(frame, dataToWorld), filterVersion);
        if (!layer) continue;
        byRegion.set(input.region, [...(byRegion.get(input.region) ?? []), layer]);
    }
    return byRegion;
}

/** The region a computed element is in: its output's coordinates, else none. */
export function computedElementRegion(spec: Pick<ComputedNodeSpec, "output"> | undefined): string | undefined {
    return spec?.output.kind === "element" ? spec.output.coordinates.region : undefined;
}

function useComputedLayerInputs(
    stack: RenderStack | undefined,
    computed: ProjectComputed | undefined,
    host: DataStoreHost,
) {
    const entries = computedEntries(stack);
    const specs = entries.map(({ nodeId }) => computed?.runtime.spec(nodeId));
    const tables = specs.map((spec) => (spec ? outputTable(spec)?.name : undefined));
    const tablesKey = [...new Set(tables.filter((t) => t !== undefined))].sort().join("\0");

    const stores = tables.map((name) => (name ? host.dsIndex[name]?.dataStore : undefined));
    const filterVersion = useFilterVersion(stores);

    const inputs: ComputedLayerInput[] = entries.map(({ entry }, i) => {
        const name = tables[i];
        const store = stores[i];
        const { opacity, colorBy, draw } = entry.props;
        const geometry = name
            ? quadGeometry(computed?.binding(name)?.applied, draw === "shapes" ? "shapes" : "tiles")
            : undefined;
        return {
            id: entry.source.hostLayerId,
            region: computedElementRegion(specs[i]),
            store: store && geometry && geometry.length === store.size * 8 ? store : undefined,
            geometry,
            opacity: typeof opacity === "number" ? opacity : DEFAULT_COMPUTED_OPACITY,
            colorBy: typeof colorBy === "string" ? colorBy : DEFAULT_COMPUTED_COLOR_BY,
        };
    });
    // by value, with the stores and geometry by identity: a replaced store or a new result redraws
    const inputsKey = inputs
        .map((i) => `${i.id}:${i.region}:${i.opacity}:${i.colorBy}:${identity(i.store)}:${identity(i.geometry)}`)
        .join("|");
    return { inputs, inputsKey, filterVersion, tablesKey };
}

/** Each region's analysis frame, by region, once resolved; `regionsKey` is the regions joined by NUL. */
function useRegionFrames(
    dataStore: DataStore,
    regionsKey: string,
): ReadonlyMap<string, { toAnalysis: readonly number[] }> {
    const [resolved, setResolved] = useState<{
        dataStore: DataStore;
        regionsKey: string;
        frames: ReadonlyMap<string, { toAnalysis: readonly number[] }>;
    }>();
    useEffect(() => {
        let current = true;
        const regions = regionsKey ? regionsKey.split("\0") : [];
        Promise.all(
            regions.map((region) =>
                resolveAnalysisFrame(dataStore, region).then(
                    (frame) => [region, frame] as const,
                    (e) => {
                        console.error(`Computed layers: no analysis frame for region "${region}"`, e);
                        return undefined;
                    },
                ),
            ),
        ).then((pairs) => {
            if (!current) return;
            setResolved({ dataStore, regionsKey, frames: new Map(pairs.filter((p) => p !== undefined)) });
        });
        return () => {
            current = false;
        };
    }, [dataStore, regionsKey]);
    return resolved?.dataStore === dataStore && resolved.regionsKey === regionsKey ? resolved.frames : NO_FRAMES;
}

const NO_FRAMES: ReadonlyMap<string, { toAnalysis: readonly number[] }> = new Map();

/** One computed layer, or null until its table and geometry are there. */
function computedLayer(
    { id, store, geometry, opacity, colorBy }: ComputedLayerInput,
    modelMatrix: Matrix4,
    /** Bumped when the table is filtered or its data changes (`useFilterVersion`). */
    filterVersion: number,
): Layer | null {
    if (!store || !geometry) return null;
    const column = store.columnIndex[colorBy] ? colorBy : undefined;
    const color: (i: number) => number[] = column
        ? store.getColorFunction(column, { asArray: true })
        : () => [255, 200, 0];
    return new PolygonLayer<number>({
        id,
        data: passingRows(store),
        getPolygon: (i: number) => {
            const o = i * 8;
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
        getLineColor: [255, 255, 255, 120],
        lineWidthMinPixels: 1,
        stroked: true,
        filled: true,
        opacity,
        modelMatrix,
        pickable: true,
        autoHighlight: true,
        updateTriggers: { getFillColor: [colorBy, filterVersion], getPolygon: [geometry] },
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
