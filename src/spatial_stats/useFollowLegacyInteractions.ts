import { runInAction } from "mobx";
import { useEffect } from "react";
import { useDataStore } from "../react/context";
import { useChartID, useChartManager, useDataSources } from "../react/hooks";
import type { CrossPcfConfig } from "./CrossPcfChart";
import { crossPcfFollowPatch, interactionSourcesInto } from "./legacyInteractions";

type HighlightEvent = { indexes?: ArrayLike<number> };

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
                const request = ++latest;
                const index = data?.indexes?.[0];
                if (index === undefined || config.follow_interactions === false || !config.type_column) return;
                const [c1, c2] = link.interaction_columns;
                const columns = [c1, c2, link.pivot_column];
                chartManager.loadColumnSet(columns, table.name, () => {
                    if (!active || request !== latest) return;
                    const row = table.getRowAsObject(index, columns);
                    const typeColumn = config.type_column;
                    const categories = (typeColumn && dataStore.columnIndex[typeColumn]?.values) || [];
                    const regions = link.is_single_region
                        ? Object.keys(dataStore.regions?.all_regions ?? {})
                        : undefined;
                    const patch = crossPcfFollowPatch(
                        { a: String(row[c1]), b: String(row[c2]), pivot: String(row[link.pivot_column]) },
                        categories,
                        regions,
                    );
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
