import { useCallback, useSyncExternalStore } from "react";
import { getProjectURL } from "@/dataloaders/DataLoaderUtil";
import type { SpatialDataMdvReact, SpatialDataMdvReactConfig } from "../components/SpatialDataMDVReact";
import { useChart } from "../context";
import { useRegion } from "../hooks";
import { NO_SPATIAL_DATA, type SpatialDataState } from "./spatial_data_reader";

/** The SpatialData object a region is drawn from, as the converter named it (`region.spatial.file`). */
export function spatialDataNameForRegion(region: unknown): string | undefined {
    if (!region || typeof region !== "object" || !("spatial" in region)) return undefined;
    const spatial = region.spatial;
    if (!spatial || typeof spatial !== "object" || !("file" in spatial)) return undefined;
    return typeof spatial.file === "string" && spatial.file ? spatial.file : undefined;
}

/** The name of the chart's region's SpatialData object (see `spatialDataNameForRegion`). */
export function useChartSpatialDataName(): string | undefined {
    return spatialDataNameForRegion(useRegion());
}

export function spatialDataUrlForRegion(region: unknown): string | null {
    if (!region || typeof region !== "object" || !("spatial" in region)) return null;
    const spatial = region.spatial;
    if (!spatial || typeof spatial !== "object" || !("file" in spatial)) return null;
    const file = spatial.file;
    if (typeof file !== "string" || !file) return null;
    // `file` names the object (table association matches on it); `url`, when set, is where
    // the store is served from instead of the project's spatial folder.
    if ("url" in spatial && typeof spatial.url === "string" && spatial.url) return spatial.url;
    return getProjectURL(`spatial/${file}`);
}

/**
 * The chart's `SpatialData`, for any tree under its `ChartProvider` — the canvas and
 * the layer dialog alike. A tree that mounts after the read settled gets it on its
 * first render, and every tree sees a `retry`.
 */
export function useChartSpatialData(): SpatialDataState {
    const reader = useChart<SpatialDataMdvReactConfig, SpatialDataMdvReact>().spatialDataReader;
    const url = spatialDataUrlForRegion(useRegion());
    const getSnapshot = useCallback(() => (url ? reader.read(url).state : NO_SPATIAL_DATA), [reader, url]);
    return useSyncExternalStore(reader.subscribe, getSnapshot);
}
