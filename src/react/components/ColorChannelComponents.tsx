import ExpandMoreIcon from "@mui/icons-material/ExpandMore";
import HighlightOffIcon from "@mui/icons-material/HighlightOff";
// some of this is quite bloated - could use dynamic imports for some of the more complex components
import {
    Accordion,
    AccordionDetails,
    AccordionSummary,
    Autocomplete,
    Checkbox,
    IconButton,
    Slider,
    TextField,
} from "@mui/material";
import { MAX_CHANNELS } from "@vivjs/constants";
import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { shallow } from "zustand/shallow";
import { isArray, resolveAutoHistogramYScale } from "@/lib/utils";
import { useNewestAnswer } from "@/react/hooks/useNewestAnswer";
import { useTheme } from "../hooks";
import { queryRasterHistogram, type RasterHistogram } from "../utils/rasterHistogram";
import { COLOR_PALLETE } from "./avivatorish/constants";
import {
    useChannelsStore,
    useChannelsStoreApi,
    useLoader,
    useMetadata,
    useViewerStore,
    useViewerStoreApi,
    type VivContextType,
    VivProvider,
} from "./avivatorish/state";
import { getSingleSelectionStats } from "./avivatorish/utils";
import { PopoverPicker } from "./ColorPicker";
import HistogramWidget, { type HistogramLayer, type HistogramScaleType } from "./HistogramWidget";
import ChannelPresetsBar from "./spatialLayers/ChannelPresetsBar";
import { useSpatialImagePanelContext } from "./spatialLayers/ImageLayerPanel";

const DEFAULT_BRIGHTNESS_CONTRAST = 0.5;

function createStableChannelId(layerId: string): string {
    const suffix =
        typeof crypto !== "undefined" && typeof crypto.randomUUID === "function"
            ? crypto.randomUUID().slice(0, 8)
            : Math.random().toString(36).slice(2, 10);
    return `${layerId}-ch-${suffix}`;
}

function withChannelValue(values: number[], index: number, value: number) {
    return Array.from({ length: Math.max(values.length, index + 1) }, (_, i) =>
        i === index ? value : (values[i] ?? DEFAULT_BRIGHTNESS_CONTRAST),
    );
}

type Range = [number, number];
type ScaleMode = "auto" | HistogramScaleType;
type ChannelMarkerOption = { c: number; name: string };

const HISTOGRAM_BINS = 200;
const HISTOGRAM_WIDTH = 240;
const HISTOGRAM_HEIGHT = 78;

/** Compact searchable picker over omero marker labels (SpatialData image channels). */
function ChannelMarkerAutocomplete({
    options,
    value,
    onChange,
    disabled,
    placeholder,
    clearOnSelect = false,
}: {
    options: ChannelMarkerOption[];
    value: ChannelMarkerOption | null;
    onChange: (option: ChannelMarkerOption | null) => void;
    disabled?: boolean;
    placeholder?: string;
    /** When true (Add flow), selection fires then the input clears. */
    clearOnSelect?: boolean;
}) {
    const [inputValue, setInputValue] = useState(value?.name ?? "");

    useEffect(() => {
        if (!clearOnSelect) setInputValue(value?.name ?? "");
    }, [clearOnSelect, value?.name]);

    return (
        <Autocomplete
            size="small"
            fullWidth
            disabled={disabled}
            options={options}
            value={clearOnSelect ? null : value}
            inputValue={inputValue}
            disableClearable={!clearOnSelect}
            onInputChange={(_event, next, reason) => {
                if (clearOnSelect && reason === "reset") {
                    setInputValue("");
                    return;
                }
                setInputValue(next);
            }}
            onChange={(_event, next) => {
                onChange(next);
                if (clearOnSelect) setInputValue("");
            }}
            getOptionLabel={(option) => option.name}
            isOptionEqualToValue={(a, b) => a.c === b.c}
            filterOptions={(opts, state) => {
                const q = state.inputValue.trim().toLowerCase();
                if (!q) return opts;
                return opts.filter((o) => o.name.toLowerCase().includes(q));
            }}
            // Names may repeat; the option value is the channel index.
            getOptionKey={(option) => `${option.c}_${option.name}`}
            renderInput={(params) => (
                <TextField
                    {...params}
                    placeholder={placeholder}
                    slotProps={{
                        htmlInput: {
                            ...params.inputProps,
                            "aria-label": placeholder ?? "Channel marker",
                        },
                    }}
                />
            )}
        />
    );
}

function markerOptionsFromNames(channelNames: string[]): ChannelMarkerOption[] {
    return channelNames.map((name, c) => ({ c, name }));
}

const stopAccordionToggle = (event: React.SyntheticEvent) => {
    event.stopPropagation();
};
const toggleScaleMode = (mode: ScaleMode, resolvedMode: HistogramScaleType): ScaleMode => {
    if (mode === "auto") {
        return resolvedMode === "log" ? "linear" : "log";
    }
    return mode === "log" ? "linear" : "log";
};

export default function MainVivColorDialog({ vivStores }: { vivStores: VivContextType }) {
    return (
        <VivProvider vivStores={vivStores}>
            <Test />
        </VivProvider>
    );
}

const ChannelChooser = ({ index }: { index: number }) => {
    const spatial = useSpatialImagePanelContext();
    const metadata = useMetadata();
    const { selections, setPropertiesForChannel } = useChannelsStore(
        ({ selections, setPropertiesForChannel }) => ({
            selections,
            setPropertiesForChannel,
        }),
        shallow,
    );
    const loader = useLoader();
    const { setIsChannelLoading, isChannelLoading, removeIsChannelLoading, use3d, channelOptions } = useViewerStore(
        ({ setIsChannelLoading, isChannelLoading, removeIsChannelLoading, use3d, channelOptions }) => ({
            setIsChannelLoading,
            isChannelLoading,
            removeIsChannelLoading,
            use3d,
            channelOptions,
        }),
        shallow,
    );
    const channels =
        spatial?.channelNames ??
        metadata?.Pixels.Channels.map((c, i) => c.Name ?? `Channel ${i + 1}`) ??
        channelOptions ??
        selections.map((_, i) => `Channel ${i + 1}`);

    if (spatial) {
        const options = markerOptionsFromNames(spatial.channelNames);
        const selectedC = spatial.selections[index]?.c ?? 0;
        const value = options.find((o) => o.c === selectedC) ?? options[selectedC] ?? null;
        return (
            <ChannelMarkerAutocomplete
                options={options}
                value={value}
                disabled={isChannelLoading[index]}
                placeholder="Search marker…"
                onChange={(option) => {
                    if (!option) return;
                    const nextSelections = spatial.selections.map((selection, i) =>
                        i === index ? { ...selection, c: option.c } : selection,
                    );
                    spatial.setChannels({ selections: nextSelections });
                }}
            />
        );
    }

    return (
        <>
            <select
                disabled={isChannelLoading[index]}
                value={selections[index].c ?? 0}
                className="w-full rounded-md border border-[hsl(var(--border))] bg-[hsl(var(--background))] px-2 py-1.5 text-sm text-[hsl(var(--foreground))] shadow-xs outline-hidden transition focus:border-[hsl(var(--ring))] disabled:cursor-wait disabled:opacity-60"
                onChange={async (e) => {
                    // see Avivator Controller.jsx onSelectionChange
                    try {
                        const selection = {
                            ...selections[index],
                            c: Number.parseInt(e.target.value),
                        };
                        const data = Array.isArray(loader) ? loader[loader.length - 1] : loader;
                        if (!data?.getRaster) {
                            setPropertiesForChannel(index, { selections: selection });
                            return;
                        }
                        setIsChannelLoading(index, true);
                        const {
                            domain: domains,
                            contrastLimits,
                            raster,
                        } = await getSingleSelectionStats({
                            loader,
                            selection,
                            use3d,
                        });
                        const newProps = {
                            domains,
                            contrastLimits, //, leaving out colors for now - keep existing color
                            raster,
                        };
                        setPropertiesForChannel(index, newProps);
                        setIsChannelLoading(index, false);
                        setPropertiesForChannel(index, {
                            selections: selection,
                        });
                    } catch (e) {
                        console.error("failed to load channel");
                        console.error(e);
                        removeIsChannelLoading(index);
                    }
                }}
            >
                {channels.map((c, i) => (
                    // biome-ignore lint/suspicious/noArrayIndexKey: the option value is the channel index; names may repeat
                    <option key={`${i}_${c}`} value={i}>
                        {c}
                    </option>
                ))}
            </select>
        </>
    );
};

const clampRange = (range: Range, domain: Range): Range => [
    Math.max(domain[0], Math.min(range[0], domain[1])),
    Math.max(domain[0], Math.min(range[1], domain[1])),
];

const sortRange = ([start, end]: Range): Range => (start <= end ? [start, end] : [end, start]);

const rangesEqual = (a: Range, b: Range) => a[0] === b[0] && a[1] === b[1];

const ChannelHistogram = ({ index }: { index: number }) => {
    const spatial = useSpatialImagePanelContext();
    const contrastLimits = useChannelsStore((state) => state.contrastLimits);
    const storeColor = useChannelsStore((state) => state.colors[index] ?? [37, 99, 235]);
    // Spatial mode: color is canonical channel config, read from the panel context.
    const color = spatial ? (spatial.colors[index] ?? storeColor) : storeColor;
    const currentDomain = useChannelsStore((state) => state.domains[index]);
    const domain = currentDomain ?? ([0, 1] as Range);
    const rasterData = useChannelsStore((state) => state.raster[index]?.data);
    const pixelValue = useViewerStore((state) => state.pixelValues[index]);
    const isChannelLoading = useViewerStore((state) => state.isChannelLoading);
    const channelsStore = useChannelsStoreApi();
    const spatialRef = useRef(spatial);
    spatialRef.current = spatial;
    const dark = useTheme() === "dark";
    const limits = spatial ? (spatial.contrastLimits[index] ?? domain) : (contrastLimits[index] ?? domain);
    const domainRef = useRef(domain);
    const limitsRef = useRef(limits);
    const [xScaleMode, setXScaleMode] = useState<ScaleMode>("auto");
    const [yScaleMode, setYScaleMode] = useState<ScaleMode>("auto");

    useEffect(() => {
        domainRef.current = domain;
        limitsRef.current = limits;
    }, [domain, limits]);

    // Binning a full-resolution raster takes long enough to stall the UI, so it runs in a
    // worker. The previous histogram stays on screen until the new one lands.
    const [histogram, setHistogram] = useState<RasterHistogram | null>(null);
    const [domainMin, domainMax] = domain;
    const ask = useNewestAnswer();
    useEffect(() => {
        const apply = ask();
        const controller = new AbortController();
        // a superseded query that is already running still answers, so the histogram keeps up
        queryRasterHistogram(
            rasterData ?? [],
            { domain: [domainMin, domainMax], bins: HISTOGRAM_BINS, xScaleMode },
            { signal: controller.signal, finishIfRunning: true },
        ).then(
            (result) => apply(() => setHistogram(result)),
            (error) => {
                if (!controller.signal.aborted) console.error("failed to compute channel histogram", error);
            },
        );
        return () => controller.abort();
    }, [ask, rasterData, domainMin, domainMax, xScaleMode]);

    const resolvedXScale = histogram?.xScale ?? (xScaleMode === "auto" ? "linear" : xScaleMode);
    const counts = histogram?.counts;
    const resolvedYScale = useMemo(
        () => (yScaleMode === "auto" ? resolveAutoHistogramYScale(counts ?? []) : yScaleMode),
        [counts, yScaleMode],
    );

    const layers = useMemo<HistogramLayer[]>(() => {
        return [
            {
                id: `channel-${index}`,
                data: counts ?? [],
                color: `rgba(${color[0]}, ${color[1]}, ${color[2]}, 0.55)`,
                variant: "line",
            },
        ];
    }, [color, counts, index]);

    const isHistogramLoading =
        !histogram ||
        !currentDomain ||
        !(spatial ? spatial.contrastLimits[index] : contrastLimits[index]) ||
        isChannelLoading[index];

    const handleBrushValue = useCallback(
        (value: Range | null) => {
            const currentDomain = domainRef.current;
            const currentLimits = limitsRef.current;
            const nextValue = value ? sortRange(clampRange(value, currentDomain)) : currentDomain;
            if (nextValue.some((item) => Number.isNaN(item)) || rangesEqual(nextValue, currentLimits)) return;
            limitsRef.current = nextValue;
            const panel = spatialRef.current;
            if (panel) {
                const nextContrastLimits = panel.contrastLimits.map((limits, i) => (i === index ? nextValue : limits));
                panel.setChannels({ contrastLimits: nextContrastLimits });
                return;
            }
            const nextContrastLimits = [...channelsStore.getState().contrastLimits];
            nextContrastLimits[index] = nextValue;
            channelsStore.setState({ contrastLimits: nextContrastLimits });
        },
        [channelsStore, index],
    );

    const brush = useMemo(
        () => ({
            value: rangesEqual(limits, domain) ? null : limits,
            setValue: handleBrushValue,
            minMax: domain,
        }),
        [domain, handleBrushValue, limits],
    );

    return (
        <div className="flex h-full min-h-[94px] rounded-md border border-[hsl(var(--border))] bg-[hsl(var(--background))] p-1.5">
            {isHistogramLoading ? (
                <div className="flex h-[68px] w-full items-center rounded-md border border-dashed border-[hsl(var(--border))] bg-[hsl(var(--muted))] px-2 text-[10px] font-medium uppercase tracking-[0.14em] text-[hsl(var(--muted-foreground))]">
                    Loading histogram
                </div>
            ) : (
                <HistogramWidget
                    layers={layers}
                    width={HISTOGRAM_WIDTH}
                    height={HISTOGRAM_HEIGHT}
                    bins={HISTOGRAM_BINS}
                    binEdges={histogram.edges}
                    xScaleType={resolvedXScale}
                    yScaleType={resolvedYScale}
                    brush={brush}
                    scaleControls={{
                        xLabel: xScaleMode === "auto" ? resolvedXScale : xScaleMode,
                        yLabel: yScaleMode === "auto" ? resolvedYScale : yScaleMode,
                        onToggleX: () => setXScaleMode((mode) => toggleScaleMode(mode, resolvedXScale)),
                        onToggleY: () => setYScaleMode((mode) => toggleScaleMode(mode, resolvedYScale)),
                    }}
                    markers={[
                        {
                            id: `pixel-value-${index}`,
                            value: pixelValue,
                            color: dark ? "rgba(255, 255, 255, 0.8)" : "rgba(15, 23, 42, 0.8)",
                            hidden: !Number.isFinite(pixelValue) || pixelValue < domain[0] || pixelValue > domain[1],
                        },
                    ]}
                />
            )}
        </div>
    );
};

const BrightnessContrast = ({ index }: { index: number }) => {
    const spatial = useSpatialImagePanelContext();
    const storeTone = useChannelsStore(({ contrast, brightness }) => ({ contrast, brightness }));
    // Spatial mode: tone is canonical (entry `vivLayerProps`), read from the panel context.
    const contrast = spatial ? spatial.contrast : storeTone.contrast;
    const brightness = spatial ? spatial.brightness : storeTone.brightness;
    const channelsStore = useChannelsStoreApi();
    const isChannelLoading = useViewerStore((state) => state.isChannelLoading);
    const contrastValue = contrast[index] ?? DEFAULT_BRIGHTNESS_CONTRAST;
    const brightnessValue = brightness[index] ?? DEFAULT_BRIGHTNESS_CONTRAST;
    const toneUnavailable = spatial?.toneUnavailable ?? null;
    const disabled = Boolean(isChannelLoading[index]) || toneUnavailable !== null;
    return (
        <div className="grid gap-x-4 gap-y-2 sm:grid-cols-2">
            <div className="flex items-center gap-2">
                <span className="w-16 shrink-0 text-[10px] font-medium uppercase tracking-[0.14em] text-[hsl(var(--muted-foreground))]">
                    Contrast
                </span>
                <Slider
                    size="small"
                    disabled={disabled}
                    value={contrastValue}
                    min={0.1}
                    max={0.9}
                    step={0.01}
                    onChange={(_, v) => {
                        if (isArray(v)) return;
                        if (spatial) {
                            spatial.patchToneAtIndex(index, "contrast", v);
                            return;
                        }
                        channelsStore.setState({ contrast: withChannelValue(contrast, index, v) });
                    }}
                    onClick={(e) => {
                        if (e.detail === 2) {
                            if (spatial) {
                                spatial.patchToneAtIndex(index, "contrast", DEFAULT_BRIGHTNESS_CONTRAST);
                                return;
                            }
                            channelsStore.setState({
                                contrast: withChannelValue(contrast, index, DEFAULT_BRIGHTNESS_CONTRAST),
                            });
                        }
                    }}
                />
            </div>
            <div className="flex items-center gap-2">
                <span className="w-16 shrink-0 text-[10px] font-medium uppercase tracking-[0.14em] text-[hsl(var(--muted-foreground))]">
                    Brightness
                </span>
                <Slider
                    size="small"
                    disabled={disabled}
                    value={brightnessValue}
                    min={0.01}
                    max={0.99}
                    step={0.01}
                    onChange={(_, v) => {
                        if (isArray(v)) return;
                        if (spatial) {
                            spatial.patchToneAtIndex(index, "brightness", v);
                            return;
                        }
                        channelsStore.setState({ brightness: withChannelValue(brightness, index, v) });
                    }}
                    onClick={(e) => {
                        if (e.detail === 2) {
                            if (spatial) {
                                spatial.patchToneAtIndex(index, "brightness", DEFAULT_BRIGHTNESS_CONTRAST);
                                return;
                            }
                            channelsStore.setState({
                                brightness: withChannelValue(brightness, index, DEFAULT_BRIGHTNESS_CONTRAST),
                            });
                        }
                    }}
                />
            </div>
            {toneUnavailable && (
                <span className="text-[10px] text-[hsl(var(--muted-foreground))] sm:col-span-2">{toneUnavailable}</span>
            )}
        </div>
    );
};

const ChannelController = ({ index }: { index: number }) => {
    const spatial = useSpatialImagePanelContext();
    const storeColor = useChannelsStore((state) => state.colors[index]);
    const storeChannelVisible = useChannelsStore((state) => state.channelsVisible[index]);
    // Spatial mode: color + visibility are canonical channel config, read from the panel context.
    const color = spatial ? spatial.colors[index] : storeColor;
    const channelVisible = spatial ? spatial.channelsVisible[index] : storeChannelVisible;
    const channelIds = useChannelsStore((state) => state.ids);
    const removeChannel = useChannelsStore((state) => state.removeChannel);
    const isChannelLoading = useViewerStore((state) => state.isChannelLoading);
    const channelsStore = useChannelsStoreApi();
    const [isHovered, setIsHovered] = useState(false);

    if (!color) return null;

    const hasPendingLoads = isChannelLoading.some(Boolean);
    const canRemoveChannel = spatial ? spatial.channelIds.length > 1 : channelIds.length > 1;

    return (
        <Accordion
            disableGutters
            defaultExpanded={false}
            elevation={0}
            onMouseEnter={() => setIsHovered(true)}
            onMouseLeave={() => setIsHovered(false)}
            sx={{
                position: "relative",
                border: "1px solid hsl(var(--border))",
                borderRadius: "8px",
                backgroundColor: "hsl(var(--background))",
                boxShadow: "0 1px 2px hsl(var(--foreground) / 0.04)",
                "&:before": { display: "none" },
            }}
        >
            <AccordionSummary
                expandIcon={<ExpandMoreIcon fontSize="small" />}
                sx={{
                    px: 1.25,
                    py: 0.75,
                    minHeight: "unset",
                    "& .MuiAccordionSummary-content": {
                        my: 0,
                        minWidth: 0,
                    },
                    "& .MuiAccordionSummary-expandIconWrapper": {
                        color: "hsl(var(--muted-foreground))",
                    },
                }}
            >
                {/* biome-ignore lint/a11y/noStaticElementInteractions: only stops clicks/focus reaching the accordion summary */}
                <div
                    // narrower than a dialog, such as in the workspace's inspector, the histogram goes below the channel
                    className="@container w-full min-w-0"
                    onClick={stopAccordionToggle}
                    onFocus={stopAccordionToggle}
                >
                    <div className="grid w-full min-w-0 grid-cols-1 gap-2 @sm:grid-cols-[minmax(11rem,0.95fr)_minmax(0,1.15fr)]">
                        <div className="flex min-h-[86px] min-w-0 flex-col justify-between rounded-md border border-[hsl(var(--border))] bg-[hsl(var(--background))] px-2 py-1.5">
                            <div className="flex items-center justify-between gap-2 text-[10px] font-medium uppercase tracking-[0.14em] text-[hsl(var(--muted-foreground))]">
                                <div className="flex items-center gap-2">
                                    <span
                                        className="h-2.5 w-2.5 rounded-full border border-black/10"
                                        style={{
                                            backgroundColor: `rgb(${color[0]}, ${color[1]}, ${color[2]})`,
                                        }}
                                    />
                                    <span>Channel</span>
                                </div>
                                <div className="flex items-center gap-1.5">
                                    <Checkbox
                                        checked={channelVisible}
                                        disabled={isChannelLoading[index]}
                                        size="small"
                                        sx={{ padding: "2px" }}
                                        onClick={stopAccordionToggle}
                                        onFocus={stopAccordionToggle}
                                        onChange={() => {
                                            if (spatial) {
                                                const visible = spatial.channelsVisible.map((value, i) =>
                                                    i === index ? !channelVisible : value,
                                                );
                                                spatial.setChannels({ channelsVisible: visible });
                                                return;
                                            }
                                            const channelsVisible = channelsStore.getState().channelsVisible;
                                            const visible = [...channelsVisible];
                                            visible[index] = !channelVisible;
                                            channelsStore.setState({ channelsVisible: visible });
                                        }}
                                    />
                                    {/* biome-ignore lint/a11y/noStaticElementInteractions: only stops clicks/focus reaching the accordion summary */}
                                    <div
                                        className="h-7 min-w-9 overflow-hidden rounded border border-[hsl(var(--border))] bg-[hsl(var(--background))] shadow-xs"
                                        onClick={stopAccordionToggle}
                                        onFocus={stopAccordionToggle}
                                    >
                                        <PopoverPicker
                                            color={color}
                                            onChange={(c) => {
                                                if (spatial) {
                                                    const colors = spatial.colors.map((value, i) =>
                                                        i === index ? c : value,
                                                    );
                                                    spatial.setChannels({ colors });
                                                    return;
                                                }
                                                const colors = channelsStore.getState().colors;
                                                const newColors = [...colors];
                                                newColors[index] = c;
                                                channelsStore.setState({ colors: newColors });
                                            }}
                                        />
                                    </div>
                                </div>
                            </div>
                            {/* biome-ignore lint/a11y/noStaticElementInteractions: only stops clicks/focus reaching the accordion summary */}
                            <div onClick={stopAccordionToggle} onFocus={stopAccordionToggle}>
                                <ChannelChooser index={index} />
                            </div>
                        </div>
                        <div className="min-w-0 self-stretch">
                            <ChannelHistogram index={index} />
                        </div>
                    </div>
                </div>
                <IconButton
                    disabled={hasPendingLoads || !canRemoveChannel}
                    onClick={(event) => {
                        event.stopPropagation();
                        if (spatial) {
                            spatial.removeChannel(index);
                            return;
                        }
                        removeChannel(index);
                    }}
                    size="small"
                    aria-label="remove channel"
                    sx={{
                        position: "absolute",
                        right: "-14px",
                        top: "-14px",
                        color: "hsl(var(--muted-foreground))",
                        opacity: isHovered ? 1 : 0,
                        transition: "opacity 0.3s",
                        "&:focus": {
                            opacity: 1,
                        },
                    }}
                >
                    <HighlightOffIcon fontSize="small" />
                </IconButton>
            </AccordionSummary>
            <AccordionDetails
                sx={{
                    px: 1.25,
                    pb: 1.25,
                    pt: 0,
                }}
            >
                <div className="rounded-md border border-[hsl(var(--border))] bg-[hsl(var(--muted) / 0.3)] px-2 py-2">
                    <div className="mb-2 text-[10px] font-medium uppercase tracking-[0.14em] text-[hsl(var(--muted-foreground))]">
                        Tone controls
                    </div>
                    <BrightnessContrast index={index} />
                </div>
            </AccordionDetails>
        </Accordion>
    );
};

const AddChannel = () => {
    const spatial = useSpatialImagePanelContext();
    const loader = useLoader();
    const isAddingChannelRef = useRef(false);
    const [isAddingChannel, setIsAddingChannel] = useState(false);
    // const { labels } = loader[0];
    // const channelsStore = useChannelsStoreApi();
    const {
        selections,
        domains: channelDomains,
        contrastLimits: channelContrastLimits,
        setPropertiesForChannel,
    } = useChannelsStore(
        ({ selections, domains, contrastLimits, setPropertiesForChannel }) => ({
            selections,
            domains,
            contrastLimits,
            setPropertiesForChannel,
        }),
        shallow,
    );
    const canAddChannel = spatial ? spatial.channelIds.length < MAX_CHANNELS : selections.length < MAX_CHANNELS;
    const { addChannel, removeChannel } = useChannelsStore((state) => ({
        addChannel: state.addChannel,
        removeChannel: state.removeChannel,
    }));
    const { use3d, setIsChannelLoading, removeIsChannelLoading } = useViewerStore(
        ({ use3d, setIsChannelLoading, removeIsChannelLoading }) => ({
            use3d,
            setIsChannelLoading,
            removeIsChannelLoading,
        }),
        shallow,
    );
    const viewerStore = useViewerStoreApi();
    const canLoadStats = Boolean((Array.isArray(loader) ? loader[loader.length - 1] : loader)?.getRaster);

    const spatialChannelNames = spatial?.channelNames;
    const spatialSelections = spatial?.selections;
    const unusedMarkerOptions = useMemo(() => {
        if (!spatialChannelNames || !spatialSelections) return [];
        const used = new Set(spatialSelections.map((selection) => selection.c));
        return markerOptionsFromNames(spatialChannelNames).filter((option) => !used.has(option.c));
    }, [spatialChannelNames, spatialSelections]);

    if (spatial) {
        return (
            <ChannelMarkerAutocomplete
                options={unusedMarkerOptions}
                value={null}
                clearOnSelect
                disabled={!canAddChannel || isAddingChannel || unusedMarkerOptions.length === 0}
                placeholder={
                    !canAddChannel
                        ? `Maximum ${MAX_CHANNELS} channels`
                        : unusedMarkerOptions.length === 0
                          ? "All markers added"
                          : "Add channel…"
                }
                onChange={(option) => {
                    if (!option || isAddingChannelRef.current) return;
                    isAddingChannelRef.current = true;
                    setIsAddingChannel(true);
                    try {
                        spatial.addChannelWithSelection(option.c);
                    } finally {
                        isAddingChannelRef.current = false;
                        setIsAddingChannel(false);
                    }
                }}
            />
        );
    }

    return (
        <button
            type="button"
            className="rounded-md border border-[hsl(var(--border))] bg-[hsl(var(--background))] px-3 py-1.5 text-sm font-medium text-[hsl(var(--foreground))] shadow-xs transition hover:bg-[hsl(var(--muted)/0.45)] disabled:cursor-not-allowed disabled:opacity-40"
            disabled={!canAddChannel || isAddingChannel}
            onClick={async () => {
                if (isAddingChannelRef.current) {
                    return;
                }
                isAddingChannelRef.current = true;
                setIsAddingChannel(true);
                // would be nice to have less repition of this code here and in ChannelController
                const index = selections.length;
                let didAddChannel = false;
                try {
                    setIsChannelLoading(index, true);
                    const baseSelection = selections[0] ?? {};
                    const selection = {
                        ...baseSelection,
                        c: index,
                    };
                    const channelId = createStableChannelId("channel");
                    addChannel({
                        selections: selection,
                        ids: channelId,
                        channelsVisible: true,
                        colors: COLOR_PALLETE[index % COLOR_PALLETE.length],
                        domains: channelDomains[index] ?? channelDomains[0] ?? [0, 255],
                        contrastLimits: channelContrastLimits[index] ?? channelContrastLimits[0] ?? [0, 255],
                    });
                    viewerStore.setState((state) => ({
                        channelOptions: Array.from(
                            { length: index + 1 },
                            (_, i) => state.channelOptions[i] ?? `Channel ${i + 1}`,
                        ),
                        isChannelLoading: Array.from({ length: index + 1 }, (_, i) =>
                            i === index ? true : (state.isChannelLoading[i] ?? false),
                        ),
                        pixelValues: Array.from({ length: index + 1 }, (_, i) => state.pixelValues[i] ?? Number.NaN),
                    }));
                    didAddChannel = true;
                    if (!canLoadStats) {
                        setIsChannelLoading(index, false);
                        return;
                    }
                    const {
                        domain: domains,
                        contrastLimits,
                        raster,
                    } = await getSingleSelectionStats({ loader, selection, use3d });
                    const newProps = {
                        domains,
                        contrastLimits,
                        raster,
                    };
                    setPropertiesForChannel(index, newProps);
                    setIsChannelLoading(index, false);
                } catch (error) {
                    console.error("failed to add channel");
                    console.error(error);
                    if (didAddChannel) {
                        removeChannel(index);
                        removeIsChannelLoading(index);
                        return;
                    }
                    setIsChannelLoading(index, false);
                } finally {
                    isAddingChannelRef.current = false;
                    setIsAddingChannel(false);
                }
            }}
        >
            Add channel
        </button>
    );
};

export const VivChannelList = () => {
    const spatial = useSpatialImagePanelContext();
    const storeIds = useChannelsStore(({ ids }) => ids);
    // Spatial mode: the channel list is driven by canonical channel ids.
    const ids = spatial ? spatial.channelIds : storeIds;
    return (
        <div className="w-full space-y-2 bg-[hsl(var(--background))] p-2">
            {spatial ? <ChannelPresetsBar /> : null}
            {ids.map((id, i) => (
                <ChannelController key={id} index={i} />
            ))}
            <AddChannel />
        </div>
    );
};

export const Test = VivChannelList;
