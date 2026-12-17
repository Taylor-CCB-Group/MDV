import type DataStore from "@/datastore/DataStore";
import type { ProjectComputed } from "../derivedDataSources";
import { viewPanes } from "../nodeReferences";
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
 * Whether another node names the grid's table, so a new name would leave it behind: one writing
 * it (statistics), or one whose input names it. A node reading the grid through an edge names the
 * node, not the table.
 */
function namedByNodes(computed: ProjectComputed, nodeId: string, name: string) {
    const writers = computed.runtime.derived.get(name)?.nodes ?? [];
    if (writers.some((id) => id !== nodeId)) return true;
    return computed.runtime
        .toJSON()
        .nodes.some(
            (n) =>
                n.id !== nodeId &&
                Object.values(n.inputs).some((ref) => "datasource" in ref && ref.datasource === name),
        );
}

/** Whether a view shows the table as a pane: this one, or another as saved; one that cannot be read may. */
async function shownByViews(name: string, views: ViewSource) {
    const others = await views.otherViews();
    return [views.currentView(), ...others].some((v) => v === undefined || viewPanes(v).includes(name));
}

/**
 * Per project, the latest cells change of each grid still waiting on the views, and the cells its
 * table's name was given for: a later change takes over the rename an earlier one was waiting on.
 */
const renaming = new WeakMap<ProjectComputed, Map<string, { token: object; given: string }>>();

/**
 * Lay a patch grid over other cells. The cells change at once. Its table is then named after them
 * (`<cells>_patches`, made unique) if it still has the name it was given and nothing else names
 * it; a name the user chose, or one a view or another node uses, is kept. Of changes made while
 * the views are read, the latest decides the name. Returns the table's name after the change, or
 * undefined when `nodeId` is not a patch grid.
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
    const partition = cellsPartition(cells);
    computed.replaceNode(patchGridNodeSpec({ ...options, cells: cells.name, x: cells.x, y: cells.y, partition }));
    const pending = renaming.get(computed) ?? new Map<string, { token: object; given: string }>();
    renaming.set(computed, pending);
    // an earlier change still waiting kept the name it was given for its own cells
    const given = pending.get(nodeId)?.given ?? options.cells;
    if (cells.name === given || !isGivenName(options.name, given)) {
        pending.delete(nodeId);
        return options.name;
    }
    const token = {};
    pending.set(nodeId, { token, given });
    // views that cannot be read may show it
    const shown = await shownByViews(options.name, views).catch(() => true);
    if (pending.get(nodeId)?.token !== token) return patchGridOptions(computed, nodeId)?.name;
    pending.delete(nodeId);
    // read again: an edit while the views were read (a new name, statistics) is kept
    const current = patchGridOptions(computed, nodeId);
    if (!current || current.cells !== cells.name || current.name !== options.name) return current?.name;
    if (shown || namedByNodes(computed, nodeId, current.name)) return current.name;
    const name = uniqueName(
        patchTableBase(cells.name),
        (n) => n !== current.name && (exists(n) || computed.isDerived(n)),
    );
    computed.replaceNode(patchGridNodeSpec({ ...current, name }));
    return name;
}
