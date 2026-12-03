import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";
import { domainSourceEnv } from "@/spatial_stats/domainSourceEnv";
import type { InputEnv } from "./inputs";

/** Inputs as the running app has them: datastores from the chart manager. */
export const appInputEnv: InputEnv = {
    dataStore: (name) => window.mdv.chartManager.getDataSource(name),
    domainEnv: domainSourceEnv,
    loadColumn: (dataStore, field) => loadColumn(dataStore.name, field),
    resolveFrame: resolveAnalysisFrame,
};
