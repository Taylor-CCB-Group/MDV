/** PROTOTYPE (see ./model.ts): `?regionfree` in a dev build mounts the panel and the model. */
import { runInAction } from "mobx";
import { createRoot } from "react-dom/client";
import type ChartManager from "@/charts/ChartManager";
import { RegionFreeGrid, regionFree } from "./model";
import { RegionFreePanel } from "./RegionFreePanel";

export function startRegionFreeGrid(cm: ChartManager) {
    const model = new RegionFreeGrid();
    runInAction(() => regionFree.set(model));
    const host = document.createElement("div");
    document.body.appendChild(host);
    createRoot(host).render(<RegionFreePanel m={model} cm={cm} />);
}
