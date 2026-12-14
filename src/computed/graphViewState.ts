import { action, makeObservable, observable } from "mobx";
import { nodeKey, tableKey } from "./graphView";

/** What "Show in graph" selects: a node by id, a table by name, or any item by its model key. */
export type GraphViewItemRef = { node: string } | { table: string } | { key: string };

export const DEFAULT_GRAPH_VIEW_HEIGHT = 340;
export const MIN_GRAPH_VIEW_HEIGHT = 160;

function itemKey(ref: GraphViewItemRef): string {
    if ("node" in ref) return nodeKey(ref.node);
    if ("table" in ref) return tableKey(ref.table);
    return ref.key;
}

/**
 * Whether the graph view is open, what it has selected, and how big it is. One per project,
 * shared by every entry point ("Show in graph", the launcher, the workspace's menu). It isn't
 * saved with the view.
 */
export class GraphViewState {
    open = false;
    /** The selected item's model key. */
    selected: string | undefined = undefined;
    maximised = false;
    height = DEFAULT_GRAPH_VIEW_HEIGHT;

    constructor() {
        makeObservable(this, {
            open: observable,
            selected: observable,
            maximised: observable,
            height: observable,
            show: action,
            setOpen: action,
            select: action,
            setMaximised: action,
            setHeight: action,
        });
    }

    /** Open the view with `item` selected. */
    show(item: GraphViewItemRef) {
        this.selected = itemKey(item);
        this.open = true;
    }

    setOpen(open: boolean) {
        this.open = open;
    }

    select(item: GraphViewItemRef | undefined) {
        this.selected = item && itemKey(item);
    }

    setMaximised(maximised: boolean) {
        this.maximised = maximised;
    }

    setHeight(height: number) {
        this.height = Math.max(MIN_GRAPH_VIEW_HEIGHT, height);
        this.maximised = false;
    }
}
