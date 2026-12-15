import type DataStore from "@/datastore/DataStore";
import type { ProjectComputed } from "../derivedDataSources";
import { freshName, uniqueName } from "../names";
import { patchGridNodeSpec } from "../ops/patchGrid";
import { cellsOf, cellsPartition, patchGridSources } from "./patchGridControls";

/**
 * Add a patch-grid node for a spatial chart's new layer. It is laid over the chart's own cells
 * when they have positions, else over the first datasource that has; per sample when the cells
 * have regions, so each region the chart shows pulls its own grid. Its table is named after the
 * source with a random part (`<cells>_patches-3kf9q`, `freshName`), so two people adding grids
 * at once don't clash, and its id after the table. Returns the node's id, or null when no
 * datasource has positions.
 */
export function addPatchGridNode(
    computed: ProjectComputed | undefined,
    chart: { dataStore: DataStore },
    /** Node ids layers already name (a layer whose node is missing): a new node must not take one. */
    reserved: ReadonlySet<string> = new Set(),
): string | null {
    const cm = window.mdv.chartManager;
    const cells = cellsOf(chart.dataStore) ?? patchGridSources(cm.dataSources.map((d) => d.dataStore))[0];
    if (!computed || !cells) return null;
    const taken = (n: string) => !!cm.dsIndex[n] || computed.isDerived(n);
    const name = freshName(`${cells.name}_patches`, taken);
    const id = uniqueName(`${name}_grid`, (n) => computed.runtime.spec(n) !== undefined || reserved.has(n));
    computed.runtime.addNode(
        patchGridNodeSpec({
            id,
            name,
            cells: cells.name,
            x: cells.x,
            y: cells.y,
            partition: cellsPartition(cells),
            size: 300,
            minCells: 10,
        }),
    );
    return id;
}
