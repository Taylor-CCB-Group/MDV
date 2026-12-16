import { chartManagerHost } from "@/charts/chartHost";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import type DataStore from "@/datastore/DataStore";
import { spatialDataUrlForRegion } from "@/react/spatialdata/shared_spatial_data";
import { sharedSpatialDataReader } from "@/react/spatialdata/spatial_data_reader";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { domainSourceEnv } from "@/spatial_stats/domainSourceEnv";
import { observeDerivedRegistrations } from "./derivedDataSources";
import { stableJSON } from "./digest";
import type { ImageSource, InputEnv } from "./inputs";
import { RasterSources } from "./raster/spatialDataRaster";

/** Images read for computed nodes; tiles stay cached per channel between runs. */
const rasterSources = new RasterSources(async (store) => {
    const { loadOmeZarrMultiscalesFromStore } = await import("zarrextra");
    return loadOmeZarrMultiscalesFromStore(store);
});

/**
 * A region key's SpatialData store and coordinate system, from `datasource` if given, else from
 * whichever datasource lists it.
 */
function regionStore(region: string, datasource?: string): { url: string; cs: string; dataStore: DataStore } {
    const cm = window.mdv.chartManager;
    const listed = datasource ? cm.dsIndex[datasource] : undefined;
    const stores: DataStore[] = datasource
        ? listed
            ? [listed.dataStore]
            : []
        : cm.dataSources.map((d) => d.dataStore);
    for (const dataStore of stores) {
        const entry: { spatial?: { coordinate_system?: string } } | undefined =
            dataStore.regions?.all_regions?.[region];
        const url = entry && spatialDataUrlForRegion(entry);
        if (url) return { url, cs: entry.spatial?.coordinate_system ?? "global", dataStore };
    }
    throw new Error(
        datasource
            ? `Sample "${region}" of ${datasource} has no SpatialData store`
            : `No SpatialData region "${region}"`,
    );
}

function image(ref: ImageSource, datasource?: string) {
    const { url, cs, dataStore } = regionStore(ref.region, datasource);
    return {
        // the store is never written (ADR-0023): its path and element name the data; the coordinate
        // system places it, so an image in another one is another input. A system that states no
        // unit is in the unit of the region's frame (see `rasterFrame`), so the region is in the key
        // too: the same image through another region may be placed otherwise. Channels and level
        // are params; tiles stay shared by source.
        key: `image:${stableJSON([url, cs, ref.element, dataStore.name, ref.region])}`,
        load: async () => {
            const [sdata, frame] = await Promise.all([
                sharedSpatialDataReader().read(url).promise,
                resolveAnalysisFrame(dataStore, ref.region),
            ]);
            // the unit the region's system states, not the µm its frame converts to: an image that
            // states none is in the system's unit, and is converted by the same factor
            return rasterSources.image(sdata, url, cs, ref.element, frame.systemUnit ?? frame.unit);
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
    image,
};
