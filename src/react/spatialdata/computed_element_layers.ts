import type { Layer } from "@deck.gl/core";
import { Matrix4 } from "@math.gl/core";
import type { RenderStack, RenderStackHostEntry } from "@spatialdata/layers";
import { walkRenderStackEntries } from "@spatialdata/layers";
import { PolygonLayer } from "deck.gl";
import { useEffect, useMemo, useRef, useState } from "react";
import { outputTable } from "@/computed/computedSpec";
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
function passingRows(store: DataStore): Uint32Array {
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
    const entries = computedEntries(stack);
    const tables = entries.map(({ nodeId }) => {
        const spec = computed?.runtime.spec(nodeId);
        return spec ? outputTable(spec)?.name : undefined;
    });
    const tablesKey = [...new Set(tables.filter((t) => t !== undefined))].sort().join("\0");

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

    const stores = tables.map((name) => (name ? host.dsIndex[name]?.dataStore : undefined));
    const filterVersion = useFilterVersion(stores);

    const inputs = entries.map(({ entry }, i) => {
        const name = tables[i];
        const store = stores[i];
        const { opacity, colorBy, draw } = entry.props;
        const geometry = name
            ? quadGeometry(computed?.binding(name)?.applied, draw === "shapes" ? "shapes" : "tiles")
            : undefined;
        return {
            // keyed as `createMdvHostLayerResolver` looks them up
            id: entry.source.hostLayerId,
            store: store && geometry && geometry.length === store.size * 8 ? store : undefined,
            geometry,
            opacity: typeof opacity === "number" ? opacity : DEFAULT_COMPUTED_OPACITY,
            colorBy: typeof colorBy === "string" ? colorBy : DEFAULT_COMPUTED_COLOR_BY,
        };
    });
    // by value, with the stores and geometry by identity: a replaced store or a new result redraws
    const inputsKey = inputs
        .map((i) => `${i.id}:${i.opacity}:${i.colorBy}:${identity(i.store)}:${identity(i.geometry)}`)
        .join("|");

    // biome-ignore lint/correctness/useExhaustiveDependencies: `inputsKey` stands for `inputs`
    return useMemo(() => {
        const layers: Record<string, Layer | null> = {};
        for (const { id, store, geometry, opacity, colorBy } of inputs) {
            if (!store || !geometry || !modelMatrix) {
                layers[id] = null;
                continue;
            }
            const column = store.columnIndex[colorBy] ? colorBy : undefined;
            const color: (i: number) => number[] = column
                ? store.getColorFunction(column, { asArray: true })
                : () => [255, 200, 0];
            layers[id] = new PolygonLayer<number>({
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
        return layers;
    }, [inputsKey, filterVersion, modelMatrix]);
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
