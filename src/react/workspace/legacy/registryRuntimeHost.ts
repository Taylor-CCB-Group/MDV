/**
 * PROTOTYPE — what `RegistryRuntime` still asks of `ChartManager`, until those concerns move
 * (docs/design/workspace/RUNTIME-PLAN.md). `ChartManager` opens only an empty stand-in view here
 * (`standInView.ts`): it gives the runtime its datasources, column loading, links and dialogs, and keeps the view list
 * in `ViewManager`, where the gallery and the address bar read it.
 */
import { reaction } from "mobx";
import type ChartManager from "@/charts/ChartManager";
import { chartManagerHost } from "@/charts/chartHost";
import AddChartDialogReact from "@/charts/dialogs/AddChartDialogReact";
import ViewDialogWrapper from "@/charts/dialogs/ViewDialogWrapper";
import { chartManagerProjectData } from "@/charts/projectData";
import { linkCycleMembers, ViewFilterReadiness } from "@/charts/viewFilterReadiness";
import type { WorkspaceNotices } from "../notices";
import type { RegistryRuntimeHost } from "../runtime/RegistryRuntime";
import type { WorkspaceViewStore } from "../runtime/viewStore";
import { realView } from "./standInView";

/** How the project's views are read, and where the view shown is reported. */
export type ViewSource = {
    /** The view to open first, from the project's config: `ChartManager`'s names the stand-in. */
    initial?: string;
    /** Whether the gallery opens once the first view has. */
    galleryOnOpen: boolean;
    /** Whether the user can edit the project: `ChartManager` is told it is view only (`standInStartup`). */
    editable: boolean;
    /** The view as the server saved it in `views.json`. */
    load(viewId: string): Promise<unknown>;
    /** Workspace copies of views, in `views_v2.json`. */
    store: WorkspaceViewStore;
    /** Called with each view the runtime shows, as the old runtime's `view_loaded` was. */
    shown?(viewId: string): void;
};

export function chartManagerRegistryHost(
    cm: ChartManager,
    source: ViewSource,
    notices: WorkspaceNotices,
): RegistryRuntimeHost {
    const viewManager = cm.viewManager;
    return {
        data: chartManagerProjectData(cm),
        computed: cm.computed,
        base: chartManagerHost,
        editable: source.editable,
        unavailable: cm.unavailableDataSources,
        views: {
            initial: source.initial,
            galleryOnOpen: source.galleryOnOpen,
            current: () => realView(viewManager.current_view),
            all: () => viewManager.all_views,
            setCurrent: (viewId) => {
                viewManager.setView(viewId);
                source.shown?.(viewId);
            },
            setAll: (viewIds) => viewManager.setAllViews([...viewIds]),
            load: (viewId) => source.load(viewId),
            store: source.store,
            watch: (listener) =>
                reaction(
                    () => [viewManager.current_view, viewManager.all_views] as const,
                    ([viewId, all]) => listener(realView(viewId), [...all]),
                ),
        },
        resetLinkedRows: () => {
            for (const { dataStore } of chartManagerProjectData(cm).dataSources) {
                for (const link of Object.values(dataStore.links ?? {})) refreshRowsAsColumns(link);
            }
        },
        // links read whether a view's filters are applied from `ChartManager`, which opened only the
        // stand-in view: it is given the readiness of the view the runtime opens instead, as its own
        // view load makes one
        trackViewFilters: (charts) => {
            cm._viewFilterReadiness?.abandon();
            const readiness = new ViewFilterReadiness(
                Object.fromEntries(Object.entries(charts).map(([name, configs]) => [name, [...configs]])),
                linkCycleMembers(cm._rowsAsColumnsLinkTargets()),
            );
            cm._viewFilterReadiness = readiness;
            return readiness;
        },
        prepareChart: (dataSource, config) => viewManager.convertLegacyChartOnLoad(dataSource, config),
        notify: (message, type) => notices.add(message, type),
        getTheme: () => (cm.theme === "dark" ? "dark" : "light"),
        setTheme: (theme) => cm.setTheme(theme),
        // after ChartManager's own listener, which sets the theme and tells only its own charts
        watchTheme: (listener) =>
            window.matchMedia?.("(prefers-color-scheme: dark)").addEventListener("change", listener),
        openGallery: () => viewManager.setShowGallery(true),
        openAddChart: (dataStore, add) => new AddChartDialogReact(dataStore, add),
        openSaveAs: (taken, save) =>
            new ViewDialogWrapper("save_as", undefined, undefined, undefined, { saveAs: { taken, save } }),
        confirmDelete: (viewId, remove) =>
            new ViewDialogWrapper("delete", undefined, undefined, undefined, { delete: { viewId, remove } }),
        openAddView: (dataSources, current, create) =>
            new ViewDialogWrapper("add", undefined, undefined, {
                dataSources,
                current,
                create: (viewId, checked, clone) => create(viewId, checked, clone),
            }),
    };
}

/** A link that shows another datasource's rows as columns drops them, until it is told the new ones. */
function refreshRowsAsColumns(link: unknown) {
    if (typeof link !== "object" || link === null || !("rows_as_columns" in link)) return;
    const rows = link.rows_as_columns;
    if (typeof rows === "object" && rows !== null && "refresh" in rows && typeof rows.refresh === "function") {
        rows.refresh();
    }
}
