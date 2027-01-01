/**
 * PROTOTYPE — with the "Workspace runtime" developer setting on, the workspace runtime opens the
 * project's views, and `ChartManager` opens none. `ChartManager` itself is left as it is (see the
 * ADR on keeping it unchanged): it is given a config whose first view is this stand-in, and a view
 * loader that returns the stand-in empty. It then starts as it always does, setting up the
 * datasources on its first view, but builds no panes and no charts, and reports `view_loaded`,
 * which is when the workspace starts.
 *
 * Kept free of other imports: the bootstrap loads this before the workspace module.
 */

/** The name `ChartManager` is given for its first view. No saved view has it. */
export const STAND_IN_VIEW = "__workspace_runtime_stand_in__";

/** A view with no datasources and no charts, so `ChartManager` builds nothing for it. */
function emptyView() {
    return { dataSources: {}, initialCharts: {}, links: [] };
}

/** What `ChartManager` reads views with: the project's loader, or one wrapping it. */
type ViewLoading = { viewLoader: (viewId: string) => Promise<unknown> };

/**
 * The config and data loader to give `ChartManager` so that it opens only the stand-in view. Both
 * are copies: the project's own are what the workspace runtime reads its views and first view from.
 * The gallery is not opened on load here: the runtime opens it after its own first view.
 *
 * `ChartManager` is also told the project is view only. What reads its permission (the table's
 * column rename and delete, cell editing, view thumbnails) edits the project and then saves it, and
 * its saves are dropped here; the column delete also checks the open view's charts, and `ChartManager`
 * holds none. The workspace's own editing is told the real permission (`ViewSource.editable`), and
 * so is the gallery (`ViewManager.galleryEditable`), whose renames go through the workspace runtime.
 */
export function standInStartup<C extends object, L extends ViewLoading>(config: C, dataLoader: L) {
    return {
        config: { ...config, initial_view: STAND_IN_VIEW, show_gallery_on_open: false, permission: "view" },
        dataLoader: {
            ...dataLoader,
            viewLoader: (viewId: string) =>
                viewId === STAND_IN_VIEW ? Promise.resolve(emptyView()) : dataLoader.viewLoader(viewId),
        },
    };
}

/** The view `ChartManager` reports as current, unless it is the stand-in, which is no view. */
export function realView(viewId: string | undefined): string | undefined {
    return viewId === STAND_IN_VIEW ? undefined : viewId;
}

/** How `ChartManager` reports what it has done, as the bootstrap listens to it. */
type ChartManagerListener<CM> = (type: string, cm: CM, data: unknown) => void;

/**
 * The bootstrap's `ChartManager` listener, for when the workspace runtime opens the views.
 * `ChartManager`'s saves are dropped: it holds none of the charts, and it saves once on opening its
 * stand-in, by when the runtime may already show a real view, so that save would empty it.
 * Its `view_loaded`, which comes once, for the stand-in, starts the workspace instead: by then the
 * datasources are set up. Anything else goes to `listener`.
 */
export function standInListener<CM>(
    listener: ChartManagerListener<CM>,
    start: (cm: CM) => void,
): ChartManagerListener<CM> {
    let started = false;
    return (type, cm, data) => {
        if (type === "state_saved") {
            console.warn("Not saving: the workspace builds its own charts (Workspace runtime setting)");
            return;
        }
        if (type === "view_loaded") {
            if (!started) {
                started = true;
                start(cm);
            }
            return;
        }
        listener(type, cm, data);
    };
}
