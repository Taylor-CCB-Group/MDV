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
    /**
     * The chain drawn: a chain's key, `"all"`, or undefined to draw the selected item's chain
     * (what "Show in graph" asks for).
     */
    chain: string | undefined = undefined;
    maximised = false;
    height = DEFAULT_GRAPH_VIEW_HEIGHT;
    /** Counts each show, so a request to show what is already shown can still be answered. */
    shows = 0;

    constructor() {
        makeObservable(this, {
            open: observable,
            selected: observable,
            chain: observable,
            maximised: observable,
            shows: observable,
            height: observable,
            show: action,
            setOpen: action,
            selectChain: action,
            setMaximised: action,
            setHeight: action,
        });
    }

    /**
     * Open the view with `item` selected, drawing `chain`: by default the item's own chain.
     * Pass the chain on screen to select a source that several chains read without leaving it.
     */
    show(item: GraphViewItemRef, chain?: string) {
        this.selected = itemKey(item);
        this.chain = chain;
        this.open = true;
        this.shows++;
    }

    setOpen(open: boolean) {
        this.open = open;
    }

    /** Draw another chain, or `"all"`, with nothing selected. */
    selectChain(chain: string) {
        this.chain = chain;
        this.selected = undefined;
    }

    setMaximised(maximised: boolean) {
        this.maximised = maximised;
    }

    setHeight(height: number) {
        this.height = Math.max(MIN_GRAPH_VIEW_HEIGHT, height);
        this.maximised = false;
    }
}
