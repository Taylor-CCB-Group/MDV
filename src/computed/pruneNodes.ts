import type { ComputedGraph } from "./computedSpec";
import type { ProjectComputed } from "./derivedDataSources";
import { referencedNodes, unusedNodes, type ViewLike } from "./nodeReferences";

/** What pruning needs of the app: the current view as it is now, and the others as saved. */
export type ViewSource = {
    currentView(): ViewLike | undefined;
    otherViews(): Promise<(ViewLike | undefined)[]>;
};

/**
 * After a layer (or anything else naming a node) goes: remove `candidates`, and what they alone
 * kept upstream, if no view uses them any more, not this one as it is now nor any other as
 * saved. A view that cannot be read leaves every node as it is: it may use them.
 * Returns the ids removed.
 */
export async function pruneComputedNodes(
    computed: ProjectComputed,
    candidates: readonly string[],
    views: ViewSource,
): Promise<string[]> {
    if (candidates.length === 0) return [];
    const current = views.currentView();
    const others = await views.otherViews();
    if (!current || others.some((v) => v === undefined)) return [];
    const graph: ComputedGraph = computed.runtime.toJSON();
    const all = [current, ...others.filter((v) => v !== undefined)];
    return computed.removeNodes(unusedNodes(graph.nodes, candidates, all));
}

/**
 * Of `ids`, those another view uses as saved, which removing them would take from it. With
 * `unreadable`, a view could not be read, so it may use any of them.
 */
export async function usedByOtherViews(
    computed: ProjectComputed,
    ids: readonly string[],
    views: ViewSource,
): Promise<{ used: string[]; unreadable: boolean }> {
    const others = await views.otherViews();
    const read = others.filter((v) => v !== undefined);
    const referenced = referencedNodes(computed.runtime.toJSON().nodes, read);
    return { used: ids.filter((id) => referenced.has(id)), unreadable: read.length < others.length };
}

type ViewHost = {
    getState(): { view: ViewLike } | undefined;
    viewManager: { current_view: string; all_views: string[] };
    viewLoader(view: string): Promise<ViewLike | undefined>;
};

/** The running app's views: the current one from its charts, the rest from the server. */
export function appViewSource(cm: ViewHost): ViewSource {
    return {
        currentView: () => cm.getState()?.view,
        otherViews: () =>
            Promise.all(
                (cm.viewManager.all_views ?? [])
                    .filter((v) => v !== cm.viewManager.current_view)
                    .map((v) => cm.viewLoader(v).catch(() => undefined)),
            ),
    };
}
