import { Typography } from "@mui/material";
import { type LayerChannelConfig, pickDefaultSelectionForAdd, serializeChannelConfig } from "@spatialdata/avivatorish";
import {
    ImageLayerContextProvider,
    type LayerConfig,
    useImageLayerContext,
    useLayerChannelState,
} from "@spatialdata/vis";
import { observer } from "mobx-react-lite";
import { createContext, useCallback, useContext, useMemo, useRef, useState } from "react";
import type { SpatialDataMdvReact, SpatialDataMdvReactConfig } from "@/react/components/SpatialDataMDVReact";
import { useChart } from "@/react/context";
import { toneFromArrays, toneFromVivLayerProps, useImageLayerRuntime } from "@/react/spatialdata/image_layer_runtime";
import { useRenderStackEntry } from "@/react/spatialdata/render_stack_control";
import { createVivStores, useChannelsStoreApi, useViewerStoreApi, VivProvider } from "../avivatorish/state";
import { VivChannelList } from "../ColorChannelComponents";
import AlphaFromIntensityControls from "./AlphaFromIntensityControls";

type ImageLayerConfig = Extract<LayerConfig, { type: "image" }>;

export type SpatialImagePanelContextValue = {
    layerId: string;
    loader: unknown;
    channelNames: string[];
    channelIds: string[];
    colors: [number, number, number][];
    contrastLimits: [number, number][];
    channelsVisible: boolean[];
    /** Tone, derived from the entry's `vivLayerProps` (host-owned sibling of `channels`). */
    brightness: number[];
    contrast: number[];
    /**
     * Why the contrast/brightness controls do nothing here, or null when they work.
     * SpatialData.js drops Viv image extensions on WebGPU, so `VivContrastExtension`
     * never runs there.
     */
    toneUnavailable: string | null;
    selections: Array<{ z: number; c: number; t: number }>;
    setChannels: ReturnType<typeof useLayerChannelState>["setChannels"];
    addChannel: () => void;
    /** Append a channel; pass `c` to bind a marker index, otherwise the next unused omero index. */
    addChannelWithSelection: (c?: number) => void;
    removeChannel: (index: number) => void;
    patchVivLayerProps: (patch: Record<string, unknown>) => void;
    patchToneAtIndex: (index: number, key: "brightness" | "contrast", value: number) => void;
};

const SpatialImagePanelContext = createContext<SpatialImagePanelContextValue | null>(null);

export function useSpatialImagePanelContext() {
    return useContext(SpatialImagePanelContext);
}

// Stable identity for a layer with no persisted channel config yet. A fresh `{}`
// per render would change the `config` prop of `useLayerChannelState` every render,
// refiring its sync effect → setState → re-render loop (stack overflow on new layers).
const EMPTY_CHANNELS: LayerChannelConfig = Object.freeze({});

function channelConfigKey(channels: LayerChannelConfig): string {
    return serializeChannelConfig(channels);
}

const ImageLayerPanelLoaded = observer(function ImageLayerPanelLoaded({
    entryId,
    elementKey,
}: {
    entryId: string;
    elementKey: string;
}) {
    const layerContext = useImageLayerContext(elementKey);
    const { layer, patchLayer } = useRenderStackEntry(entryId);

    if (!layerContext || !layer || layer.type !== "image") {
        return (
            <Typography variant="body2" color="text.secondary">
                Loading image layer…
            </Typography>
        );
    }

    return <ImageLayerPanelReady layer={layer} layerContext={layerContext} patchLayer={patchLayer} />;
});

const ImageLayerPanelReady = observer(function ImageLayerPanelReady({
    layer,
    layerContext,
    patchLayer,
}: {
    layer: ImageLayerConfig;
    layerContext: NonNullable<ReturnType<typeof useImageLayerContext>>;
    patchLayer: ReturnType<typeof useRenderStackEntry>["patchLayer"];
}) {
    const channelsStore = useChannelsStoreApi();
    const viewerStore = useViewerStoreApi();
    const persistedKeyRef = useRef("");
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const toneUnavailable =
        chart.activeBackend === "webgpu" ? "Contrast and brightness are not yet supported on WebGPU." : null;

    const config = layer;
    const channels = config.channels ?? EMPTY_CHANNELS;
    const vivLayerProps =
        config.vivLayerProps && typeof config.vivLayerProps === "object"
            ? (config.vivLayerProps as Record<string, unknown>)
            : undefined;
    // Read the tone arrays during render so this `observer` subscribes to the
    // in-place `vivLayerProps` patches (see render_stack_observe.touchVivLayerProps).
    // Tone is canonical here — the slider thumbs read it through the panel context.
    const brightnessRaw = vivLayerProps?.brightness;
    const contrastRaw = vivLayerProps?.contrast;

    const onChannelsChange = useCallback(
        (next: LayerChannelConfig) => {
            const nextKey = channelConfigKey(next);
            if (nextKey === persistedKeyRef.current) return;
            persistedKeyRef.current = nextKey;
            patchLayer({ channels: next });
        },
        [patchLayer],
    );

    const hookState = useLayerChannelState({
        config: channels,
        defaults: layerContext.defaults,
        layerId: config.id,
        onChannelsChange,
    });

    useImageLayerRuntime({
        hookState,
        loader: layerContext.loader,
        channelNames: layerContext.channelNames,
        channelsStore,
        viewerStore,
    });

    // Destructure the stable store refs into locals: their identity only changes
    // on a real channel edit, so they are honest useMemo/useCallback deps (and the
    // hooks linter accepts the locals, where `hookState.x` member access would make
    // it demand the whole — freshly-allocated — `hookState` object).
    const { channelIds, colors, contrastLimits, channelsVisible, selections, setChannels, addChannel, removeChannel } =
        hookState;

    const channelCount = channelIds.length;
    // `vivLayerProps` is patched in place (stable object ref); `brightnessRaw` /
    // `contrastRaw` are the inner arrays, replaced on each tone edit. Reading them
    // above subscribes this observer to those patches; depend on them here so the
    // memo recomputes exactly when tone changes. (This component is observer()-
    // wrapped, so the React Compiler does not memoize it — the useMemo is manual.)
    const tone = useMemo(
        () => toneFromArrays(brightnessRaw, contrastRaw, channelCount),
        [brightnessRaw, contrastRaw, channelCount],
    );

    const hookStateRef = useRef(hookState);
    hookStateRef.current = hookState;
    const vivLayerPropsRef = useRef(vivLayerProps);
    vivLayerPropsRef.current = vivLayerProps;

    const patchVivLayerProps = useCallback(
        (patch: Record<string, unknown>) => {
            patchLayer({ vivLayerProps: patch });
        },
        [patchLayer],
    );

    const patchToneAtIndex = useCallback(
        (index: number, key: "brightness" | "contrast", value: number) => {
            // Read base tone from the canonical `vivLayerProps`, not the runtime
            // store — there is a single source of truth for tone.
            const count = hookStateRef.current.channelIds.length;
            const current = toneFromVivLayerProps(vivLayerPropsRef.current, count);
            const next = key === "brightness" ? [...current.brightness] : [...current.contrast];
            next[index] = value;
            patchVivLayerProps({ [key]: next });
        },
        [patchVivLayerProps],
    );

    const addChannelWithSelection = useCallback(
        (c?: number) => {
            const current = hookStateRef.current;
            const nextC =
                typeof c === "number"
                    ? c
                    : pickDefaultSelectionForAdd(current.selections, layerContext.channelNames);
            const base = current.selections[0] ?? {};
            addChannel();
            setChannels({
                selections: [
                    ...current.selections.map((selection: (typeof current.selections)[number]) => ({
                        ...selection,
                    })),
                    { ...base, c: nextC },
                ],
            });
        },
        [addChannel, layerContext.channelNames, setChannels],
    );

    // Memoized by hand: this component is observer()-wrapped, so the React Compiler
    // does not optimize it. Without the useMemo this object — the context Provider
    // value below — gets a fresh identity on every render, re-rendering every
    // channel-row consumer of useSpatialImagePanelContext() each time.
    const panelContext: SpatialImagePanelContextValue = useMemo(
        () => ({
            layerId: config.id,
            loader: layerContext.loader,
            channelNames: layerContext.channelNames,
            channelIds,
            colors,
            contrastLimits,
            channelsVisible,
            brightness: tone.brightness,
            contrast: tone.contrast,
            toneUnavailable,
            selections: selections.map((selection: (typeof selections)[number]) => ({
                z: selection.z ?? 0,
                c: selection.c ?? 0,
                t: selection.t ?? 0,
            })),
            setChannels,
            addChannel,
            addChannelWithSelection,
            removeChannel,
            patchVivLayerProps,
            patchToneAtIndex,
        }),
        [
            config.id,
            layerContext.loader,
            layerContext.channelNames,
            channelIds,
            colors,
            contrastLimits,
            channelsVisible,
            selections,
            setChannels,
            addChannel,
            removeChannel,
            tone.brightness,
            tone.contrast,
            toneUnavailable,
            addChannelWithSelection,
            patchVivLayerProps,
            patchToneAtIndex,
        ],
    );

    return (
        <SpatialImagePanelContext.Provider value={panelContext}>
            <div className="space-y-2">
                <Typography variant="caption" color="text.secondary">
                    {chart.imageLayerRegistry?.region
                        ? `Histograms from region ${chart.imageLayerRegistry.region}; the settings apply to every region`
                        : "Image source: SpatialData zarr"}
                </Typography>
                <VivChannelList />
                <AlphaFromIntensityControls
                    value={config.alphaFromIntensity}
                    onChange={(next) => patchLayer({ alphaFromIntensity: next })}
                />
            </div>
        </SpatialImagePanelContext.Provider>
    );
});

const ImageLayerPanelBridge = observer(function ImageLayerPanelBridge({ entryId }: { entryId: string }) {
    const chart = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>();
    const { entry } = useRenderStackEntry(entryId);
    const registry = chart.imageLayerRegistry;
    const elementKey = entry?.kind === "spatial" ? entry.source.elementKey : undefined;

    if (!registry || !elementKey) {
        return (
            <Typography variant="body2" color="text.secondary">
                Waiting for image data…
            </Typography>
        );
    }

    return (
        <ImageLayerContextProvider
            getImageLoadedDataByElementKey={registry.getImageLoadedDataByElementKey}
            getLayerLoadStateByElementKey={registry.getLayerLoadStateByElementKey}
        >
            <ImageLayerPanelLoaded entryId={entryId} elementKey={elementKey} />
        </ImageLayerContextProvider>
    );
});

type Props = {
    entryId: string;
};

export default function ImageLayerPanel({ entryId }: Props) {
    const [vivStores] = useState(createVivStores);
    return (
        <VivProvider vivStores={vivStores}>
            <ImageLayerPanelBridge entryId={entryId} />
        </VivProvider>
    );
}
