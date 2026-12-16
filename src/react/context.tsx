import { createContext, useContext } from "react";

//import type { BaseReactChart } from "./components/BaseReactChart";

import type BaseChart from "@/charts/BaseChart";
import type { BaseConfig } from "@/charts/BaseChart";
import { chartManagerHost } from "@/charts/chartHost";
import type DataStore from "../datastore/DataStore";
import type { VivConfig } from "./components/avivatorish/state";

export const ChartContext = createContext<BaseChart<any>>(null as any);
export const DataStoreContext = createContext<DataStore>(null as any);

export function ChartProvider<T extends BaseConfig>({
    chart,
    children,
}: { chart: BaseChart<T> } & React.PropsWithChildren) {
    //DataStoreContext.Provider would be applied at a wider scope if we had a global root & portals.
    return (
        <ChartContext.Provider value={chart}>
            <DataStoreContext.Provider value={chart.dataStore}>{children}</DataStoreContext.Provider>
        </ChartContext.Provider>
    );
}
export function useChart<T extends BaseConfig, C extends BaseChart<T> = BaseChart<T>>(): C {
    const chart = useContext(ChartContext);
    if (!chart) throw new Error("no chart context");
    return chart as C;
}
/**
 * What shows the current chart (see `chartHost.ts`). Outside a chart, for example in a dialog
 * that lists datasources, the default `ChartManager` host.
 */
export function useChartHost() {
    return useContext(ChartContext)?.host ?? chartManagerHost;
}
export function useDataStore(foreignDataStore?: DataStore) {
    const dataStore = useContext(DataStoreContext);
    if (foreignDataStore) return foreignDataStore;
    if (!dataStore) throw new Error("no data store context");
    return dataStore;
}
/**
 * If called from within a {@link ChartContext}, this will return the charts viv config.
 * Otherwise, it will return something that should function as an empty config object.
 */
export function useVivConfig(): VivConfig {
    const chart = useContext(ChartContext);
    if (!chart) return { viewerStore: {}, channelsStore: {}, imageSettingsStore: {} };
    return chart.config.viv as VivConfig;
}
