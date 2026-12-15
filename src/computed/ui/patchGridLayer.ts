import type DataStore from "@/datastore/DataStore";
import type { ProjectComputed } from "../derivedDataSources";
import { patchGridNodeSpec } from "../ops/patchGrid";
import type { ViewSource } from "../pruneNodes";
import {
    type Cells,
    cellsOf,
    cellsPartition,
    patchGridOptions,
    patchGridSources,
    uniqueName,
} from "./patchGridControls";

/**
 * Add a patch-grid node for a spatial chart's new layer. It is laid over the chart's own cells
 * when they have positions, else over the first datasource that has; per sample when the cells
 * have regions, so each region the chart shows pulls its own grid. Its table is named after the source (`<cells>_patches`, made
 * unique). Returns the node's id, or null when no datasource has positions.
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
    const name = uniqueName(patchTableBase(cells.name), taken);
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

/** The name a new patch table over `cells` is given, before it is made unique. */
const patchTableBase = (cells: string) => `${cells}_patches`;

/** Whether `name` is still the one a table over `cells` was given: `<cells>_patches`, or `_<n>` of it. */
function isGivenName(name: string, cells: string) {
    const base = patchTableBase(cells);
    return name === base || (name.startsWith(`${base}_`) && /^\d+$/.test(name.slice(base.length + 1)));
}

/**
 * Whether anything but the grid itself names its table, so a new name would leave it behind: a
 * view showing it as a pane (this one, or another as saved; one that cannot be read may), another
 * node writing it (statistics), or another node's input naming it. A node reading the grid
 * through an edge names the node, not the table.
 */
async function tableNamedElsewhere(computed: ProjectComputed, nodeId: string, name: string, views: ViewSource) {
    const writers = computed.runtime.derived.get(name)?.nodes ?? [];
    if (writers.some((id) => id !== nodeId)) return true;
    const nodes = computed.runtime.toJSON().nodes;
    const named = nodes.some(
        (n) => n.id !== nodeId && Object.values(n.inputs).some((ref) => "datasource" in ref && ref.datasource === name),
    );
    if (named) return true;
    const others = await views.otherViews();
    return [views.currentView(), ...others].some((v) => v === undefined || name in (v.dataSources ?? {}));
}

/**
 * Lay a patch grid over other cells. Its table is named after them (`<cells>_patches`, made
 * unique) while it still has the name it was given and nothing else names it; a name the user
 * chose, or one a view or another node uses, is kept. Returns the table's name after the change,
 * or undefined when `nodeId` is not a patch grid.
 */
export async function setPatchGridCells(
    computed: ProjectComputed,
    nodeId: string,
    cells: Cells,
    /** The views that may show the table, and whether a datasource of this name exists. */
    { views, exists }: { views: ViewSource; exists: (name: string) => boolean },
): Promise<string | undefined> {
    const options = patchGridOptions(computed, nodeId);
    if (!options) return undefined;
    let name = options.name;
    if (
        cells.name !== options.cells &&
        isGivenName(name, options.cells) &&
        !(await tableNamedElsewhere(computed, nodeId, name, views))
    ) {
        name = uniqueName(patchTableBase(cells.name), (n) => n !== name && (exists(n) || computed.isDerived(n)));
    }
    // read again: the node may have been edited while the views were read
    const current = patchGridOptions(computed, nodeId);
    if (!current) return undefined;
    if (current.name !== options.name) name = current.name;
    const partition = cellsPartition(cells);
    computed.replaceNode(patchGridNodeSpec({ ...current, name, cells: cells.name, x: cells.x, y: cells.y, partition }));
    return name;
}
