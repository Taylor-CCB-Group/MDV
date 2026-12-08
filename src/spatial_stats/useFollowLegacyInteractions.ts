import { runInAction } from "mobx";
import { useEffect } from "react";
import { useDataStore } from "../react/context";
import { useChartID, useChartManager, useDataSources } from "../react/hooks";
import type { CrossPcfConfig } from "./CrossPcfChart";
import { defaultTypeColumn } from "./crossPcf";
import { crossPcfFollowPatch, interactionSourcesInto, legacyInteractionRow } from "./legacyInteractions";

type HighlightEvent = { indexes?: number[] };

/**
 * Point the chart at the pair (and, for a per-region table, the region) of a row highlighted in any
 * legacy interactions table linked to its datasource, while `config.follow_interactions` is on.
 *
 * The chart subscribes itself, so nothing outside it needs to know cross-PCF charts exist. Column
 * loading still goes through `loadColumnSet`, as the field hooks' does, until a host context
 * provides it.
 */
export function useFollowLegacyInteractions(config: CrossPcfConfig) {
    const dataStore = useDataStore();
    const dataSources = useDataSources();
    const chartManager = useChartManager();
    const chartId = useChartID();

    useEffect(() => {
        const sources = interactionSourcesInto(
            dataSources.map((d) => d.dataStore),
            dataStore.name,
        );
        if (sources.length === 0) return;
        // a load can finish after a later highlight (a clear included) or after this effect is gone
        let latest = 0;
        let active = true;
        const key = `cross_pcf_follow_${chartId}`;
        for (const { dataStore: table, link } of sources) {
            table.addListener(key, (type: string, data: HighlightEvent) => {
                if (type !== "data_highlighted") return;
                // with a row data loader, an event can arrive after a newer highlight (a clear
                // included) has replaced it: only the store's current highlight counts
                const indexes = data?.indexes;
                if (!indexes || indexes !== table.getHighlightedData()) return;
                const request = ++latest;
                const index = indexes[0];
                if (index === undefined || config.follow_interactions === false) return;
                const [c1, c2] = link.interaction_columns;
                const columns = [c1, c2, link.pivot_column];
                chartManager.loadColumnSet(columns, table.name, () => {
                    // the setting can be turned off while the columns load
                    if (!active || request !== latest || config.follow_interactions === false) return;
                    const values = table.getRowAsObject(index, columns);
                    const row = legacyInteractionRow(values[c1], values[c2], values[link.pivot_column]);
                    // the column the chart computes with, its default included
                    const typeColumn = config.type_column || defaultTypeColumn(dataStore);
                    if (!row || !typeColumn) return;
                    const categories = dataStore.columnIndex[typeColumn]?.values ?? [];
                    const regions = link.is_single_region
                        ? Object.keys(dataStore.regions?.all_regions ?? {})
                        : undefined;
                    const patch = crossPcfFollowPatch(row, categories, regions);
                    if (!patch) return;
                    runInAction(() => {
                        config.pairs = patch.pairs;
                        if (patch.domain_source) config.domain_source = patch.domain_source;
                    });
                });
            });
        }
        return () => {
            active = false;
            for (const { dataStore: table } of sources) table.removeListener(key);
        };
    }, [dataStore, dataSources, chartManager, chartId, config]);
}
