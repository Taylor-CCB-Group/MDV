import { chartManagerHost } from "@/charts/chartHost";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import { spatialDataUrlForRegion } from "@/react/spatialdata/shared_spatial_data";
import { sharedSpatialDataReader } from "@/react/spatialdata/spatial_data_reader";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { domainSourceEnv } from "@/spatial_stats/domainSourceEnv";
import { observeDerivedRegistrations } from "./derivedDataSources";
import { stableJSON } from "./digest";
import type { InputEnv, RasterRef } from "./inputs";
import { RasterSources } from "./raster/spatialDataRaster";

/** Rasters read for computed nodes; tiles stay cached per source between runs. */
const rasterSources = new RasterSources(async (store) => {
    const { loadOmeZarrMultiscalesFromStore } = await import("zarrextra");
    return loadOmeZarrMultiscalesFromStore(store);
});

/** A region key's SpatialData store and coordinate system, from whichever datasource lists it. */
function regionStore(region: string): { url: string; cs: string } {
    for (const { dataStore } of window.mdv.chartManager.dataSources) {
        const entry: { spatial?: { coordinate_system?: string } } | undefined =
            dataStore.regions?.all_regions?.[region];
        const url = entry && spatialDataUrlForRegion(entry);
        if (url) return { url, cs: entry.spatial?.coordinate_system ?? "global" };
    }
    throw new Error(`No SpatialData region "${region}"`);
}

function raster(ref: RasterRef) {
    const { url, cs } = regionStore(ref.region);
    return {
        // the store is never written (ADR-0023): its path, element, channel and level name the data;
        // the coordinate system places it, so a raster in another one is another input
        key: `raster:${stableJSON([url, cs, ref.element, ref.channel, ref.level ?? 0])}`,
        load: async () => {
            const sdata = await sharedSpatialDataReader().read(url).promise;
            return rasterSources.resolve(sdata, url, cs, ref);
        },
    };
}

/** Inputs as the running app has them: datastores from the chart manager. */
export const appInputEnv: InputEnv = {
    dataStore: (name) => {
        // observed, so a binding that found a derived datasource unregistered re-binds once it is
        observeDerivedRegistrations();
        return window.mdv.chartManager.getDataSource(name);
    },
    domainEnv: (dataStore) => domainSourceEnv(dataStore, chartManagerHost),
    loadColumn: (dataStore, field) => loadColumn(dataStore.name, field),
    resolveFrame: resolveAnalysisFrame,
    raster,
};
