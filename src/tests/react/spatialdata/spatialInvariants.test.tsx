import type { ShapesRenderData, SpatialData } from "@spatialdata/core";
import { RENDER_STACK_SCHEMA_VERSION, type RenderStack, type RenderStackEntry } from "@spatialdata/layers";
import { act, renderHook, waitFor } from "@testing-library/react";
import { VIV_CHANNEL_INDEX_PLACEHOLDER } from "@vivjs/constants";
import { makeAutoObservable } from "mobx";
import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import VivContrastExtension from "@/webgl/VivContrastExtension";

const mockUseChart = vi.fn();
const mockUseConfig = vi.fn();
const mockUseChannelSelectionStats = vi.fn();

vi.mock("@/react/context", () => ({
    useChart: () => mockUseChart(),
}));

vi.mock("@/react/hooks", () => ({
    useConfig: () => mockUseConfig(),
}));

vi.mock("@spatialdata/avivatorish", () => ({
    useChannelSelectionStats: (args: unknown) => mockUseChannelSelectionStats(args),
}));

import { createVivStores } from "@/react/components/avivatorish/state";
import { useSpatialVivPassthrough } from "@/react/components/SpatialDataMDVReactComponent";
import { toneFromArrays, toneFromVivLayerProps, useImageLayerRuntime } from "@/react/spatialdata/image_layer_runtime";
import { createMdvHostLayerResolver, useRenderStackAdapter } from "@/react/spatialdata/render_stack_adapter";
import { useRenderStackEntry } from "@/react/spatialdata/render_stack_control";
import {
    shapeElementKeys,
    useElementKeys,
    useShapesRenderDataByElementKey,
} from "@/react/spatialdata/table_association";

type SpatialEntry = Extract<RenderStackEntry, { kind: "spatial" }>;

function makeImageEntry(id: string, elementKey = "img_0"): SpatialEntry {
    return {
        kind: "spatial",
        id,
        visible: true,
        source: { elementType: "image", elementKey },
        props: {
            opacity: 1,
            channels: [
                { id: "ch-0", selection: { c: 0 }, color: [255, 255, 255], contrastLimits: [0, 255], visible: true },
            ],
            vivLayerProps: { brightness: [0.5], contrast: [0.5] },
        },
    };
}

function makeShapesEntry(id: string, elementKey = "cells"): SpatialEntry {
    return {
        kind: "spatial",
        id,
        visible: true,
        source: { elementType: "shapes", elementKey },
        props: { opacity: 0.8, filled: true, stroked: true },
    };
}

function makeStack(entries: RenderStackEntry[]): RenderStack {
    return makeAutoObservable({
        schemaVersion: RENDER_STACK_SCHEMA_VERSION,
        entries,
    });
}

describe("spatial image channel controls & generation invariants", () => {
    beforeEach(() => {
        mockUseChart.mockReset();
        mockUseConfig.mockReset();
        mockUseChannelSelectionStats.mockReset();
    });

    afterEach(() => {
        vi.restoreAllMocks();
    });

    test("useRenderStackEntry bumps renderStackPropsGeneration (never renderStackGeneration) on in-place props edits", () => {
        const stack = makeStack([makeImageEntry("img-1")]);
        const bumpRenderStackGeneration = vi.fn();
        const bumpRenderStackPropsGeneration = vi.fn();

        mockUseConfig.mockReturnValue({ renderStack: stack });
        mockUseChart.mockReturnValue({ bumpRenderStackGeneration, bumpRenderStackPropsGeneration });

        const { result } = renderHook(() => useRenderStackEntry("img-1"));

        act(() => {
            result.current.patchProps({
                channels: [
                    { id: "ch-0", selection: { c: 0 }, color: [0, 255, 0], contrastLimits: [10, 200], visible: true },
                ],
            });
            result.current.patchProps({ vivLayerProps: { brightness: [0.7], contrast: [0.6] } });
            result.current.patchLayer({ opacity: 0.4 });
        });

        expect(bumpRenderStackPropsGeneration).toHaveBeenCalledTimes(3);
        expect(bumpRenderStackGeneration).not.toHaveBeenCalled();

        act(() => {
            result.current.patchLayer({ visible: false });
        });

        expect(bumpRenderStackGeneration).toHaveBeenCalledTimes(1);
    });

    test("useSpatialVivPassthrough keeps referential identity across in-place channel, tone, and opacity patches", () => {
        const stack = makeStack([makeImageEntry("img-1")]);
        const { result, rerender } = renderHook(
            ({ propsGen }) => {
                void propsGen;
                return useSpatialVivPassthrough(stack);
            },
            { initialProps: { propsGen: 0 } },
        );

        const initialPassthrough = result.current;

        const entry = stack.entries[0];
        if (entry.kind === "spatial") {
            entry.props.opacity = 0.25;
            entry.props.vivLayerProps = { brightness: [0.8], contrast: [0.3] };
            entry.props.channels = [
                { id: "ch-0", selection: { c: 0 }, color: [255, 0, 0], contrastLimits: [5, 180], visible: true },
            ];
        }

        rerender({ propsGen: 1 });
        expect(result.current).toBe(initialPassthrough);
        expect(result.current.vivImageExtensions).toBe(initialPassthrough.vivImageExtensions);
        expect(result.current.vivImagePropsResolver).toBe(initialPassthrough.vivImagePropsResolver);
    });

    test("toneFromArrays and toneFromVivLayerProps pad missing entries with DEFAULT_TONE (0.5)", () => {
        expect(toneFromArrays([0.8], undefined, 3)).toEqual({
            brightness: [0.8, 0.5, 0.5],
            contrast: [0.5, 0.5, 0.5],
        });
        expect(toneFromVivLayerProps({ brightness: [0.2, 0.9], contrast: [0.7] }, 2)).toEqual({
            brightness: [0.2, 0.9],
            contrast: [0.7, 0.5],
        });
        expect(toneFromVivLayerProps(undefined, 2)).toEqual({
            brightness: [0.5, 0.5],
            contrast: [0.5, 0.5],
        });
    });

    test("every tone key returned by toneFromVivLayerProps is declared as a VivContrastExtension shader uniform", () => {
        const toneKeys = Object.keys(toneFromVivLayerProps(undefined, 1));
        const templates = new VivContrastExtension().getVivShaderTemplates();
        const uniformTypes = templates.modules[0]?.uniformTypes ?? {};
        for (const key of toneKeys) {
            expect(
                uniformTypes,
                `VivContrastExtension must declare uniform ${key}${VIV_CHANNEL_INDEX_PLACEHOLDER} for persisted tone key "${key}"`,
            ).toHaveProperty(`${key}${VIV_CHANNEL_INDEX_PLACEHOLDER}`);
        }
    });

    test("useImageLayerRuntime performs a one-way projection into zustand stores without calling persistence writers", () => {
        const { channelsStore, viewerStore } = createVivStores();
        const setChannels = vi.fn();
        const addChannel = vi.fn();
        const removeChannel = vi.fn();
        const domain: [number, number] = [12, 4095];
        const raster = { width: 2, height: 2, data: new Float32Array([1, 2, 3, 4]) };

        mockUseChannelSelectionStats.mockReturnValue({
            statsByIndex: [{ domain, raster }],
            loadingByChannelId: new Map([["ch-0", true]]),
        });

        const hookState = {
            channelIds: ["ch-0"],
            selections: [{ c: 0 }],
            contrastLimits: [[0, 255] as [number, number]],
            colors: [[255, 255, 255] as [number, number, number]],
            channelsVisible: [true],
            setChannels,
            addChannel,
            removeChannel,
        };

        renderHook(() =>
            useImageLayerRuntime({
                hookState: hookState as never,
                loader: { kind: "mock-loader" },
                channelNames: ["DAPI"],
                channelsStore,
                viewerStore,
            }),
        );

        expect(channelsStore.getState().domains).toEqual([domain]);
        expect(channelsStore.getState().raster).toEqual([raster]);
        expect(viewerStore.getState().channelOptions).toEqual(["DAPI"]);
        expect(viewerStore.getState().isChannelLoading).toEqual([true]);
        expect(viewerStore.getState().isViewerLoading).toBe(false);

        // One-way projection only: never writes back to MobX/channel persistence callbacks.
        expect(setChannels).not.toHaveBeenCalled();
        expect(addChannel).not.toHaveBeenCalled();
        expect(removeChannel).not.toHaveBeenCalled();
    });
});

describe("spatial performance invariants", () => {
    test("cosmetic prop edits (opacity, stroke, channels) shallow-copy layers without reloading shapes geometry", async () => {
        const stack = makeStack([makeShapesEntry("shapes-1", "cells")]);
        const hostLayerResolver = createMdvHostLayerResolver({
            grey_scatter: null,
            scatter: null,
            density: null,
            gate_display: null,
            selection: null,
            gate_labels: null,
        });
        const fakeRenderData: ShapesRenderData = {
            kind: "polygons",
            polygons: [],
            featureIds: ["cell-1"],
        } as unknown as ShapesRenderData;
        const loadRenderData = vi.fn(async () => fakeRenderData);
        const spatialData = {
            shapes: {
                cells: { loadRenderData },
            },
        } as unknown as SpatialData;

        const { result, rerender } = renderHook(
            ({ propsGeneration }) => {
                const adapted = useRenderStackAdapter({
                    stack,
                    generation: 0,
                    propsGeneration,
                    hostLayerResolver,
                });
                const elementKeys = useElementKeys(shapeElementKeys(adapted.layers, adapted.layerOrder));
                const renderDataByElementKey = useShapesRenderDataByElementKey(spatialData, elementKeys);
                return { adapted, elementKeys, renderDataByElementKey };
            },
            { initialProps: { propsGeneration: 0 } },
        );

        await waitFor(() => {
            expect(result.current.renderDataByElementKey.cells).toBe(fakeRenderData);
        });
        expect(loadRenderData).toHaveBeenCalledTimes(1);

        const layersBefore = result.current.adapted.layers;
        const keysBefore = result.current.elementKeys;

        // Simulate multiple in-place cosmetic edits bumping propsGeneration
        const entry = stack.entries[0];
        if (entry.kind === "spatial") {
            entry.props.opacity = 0.3;
        }
        rerender({ propsGeneration: 1 });

        if (entry.kind === "spatial") {
            entry.props.opacity = 0.9;
            entry.props.stroked = false;
        }
        rerender({ propsGeneration: 2 });

        // Adapter shallow-copies the layers map on each props bump,
        // while useElementKeys preserves key-array identity and shapes.loadRenderData stays at 1.
        expect(result.current.adapted.layers).not.toBe(layersBefore);
        expect(result.current.elementKeys).toBe(keysBefore);
        expect(loadRenderData).toHaveBeenCalledTimes(1);
    });

    test("perf.ts is a no-op when disabled and emits sticky warning + __disableSpatialPerf when enabled", async () => {
        const originalDescriptor = Object.getOwnPropertyDescriptor(window, "localStorage");
        const store = new Map<string, string>();
        const mockStorage = {
            getItem: (k: string) => store.get(k) ?? null,
            setItem: (k: string, v: string) => {
                store.set(k, v);
            },
            removeItem: (k: string) => {
                store.delete(k);
            },
        };
        Object.defineProperty(window, "localStorage", { value: mockStorage, configurable: true });
        const warnSpy = vi.spyOn(console, "warn").mockImplementation(() => {});

        try {
            vi.resetModules();
            const disabledPerf = await import("@/react/spatialdata/perf");
            expect(disabledPerf.spatialPerfEnabled).toBe(false);
            expect(disabledPerf.measureSpatial("test.noop", () => 42)).toBe(42);
            expect(warnSpy).not.toHaveBeenCalled();

            store.set("MDV_SPATIAL_PERF", "1");
            vi.resetModules();
            const enabledPerf = await import("@/react/spatialdata/perf");
            expect(enabledPerf.spatialPerfEnabled).toBe(true);
            expect(warnSpy).toHaveBeenCalledTimes(1);
            expect(typeof window.__disableSpatialPerf).toBe("function");

            window.__disableSpatialPerf?.();
            expect(store.has("MDV_SPATIAL_PERF")).toBe(false);
        } finally {
            vi.resetModules();
            warnSpy.mockRestore();
            if (originalDescriptor) {
                Object.defineProperty(window, "localStorage", originalDescriptor);
            }
        }
    });
});
