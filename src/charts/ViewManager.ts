import _ from "lodash";
import { action, observable, reaction, toJS } from "mobx";
import type { ComputedGraph } from "@/computed/computedSpec";
import { getPostData, getProjectRoot } from "@/dataloaders/DataLoaderUtil";
import { convertLegacyChartsSetting } from "@/lib/browserSettings";
import {
    findMultiLineMerges,
    type MultiLineMerge,
    type ViewChartConfig,
} from "@/react/components/multiline/multiLineMerge";
import screenshot from "@/utilities/Screenshot";
import BaseChart from "./BaseChart";
import type ChartManager from "./ChartManager";
import { restoreChartLinks, snapshotChartLinks } from "./chartLinks";
import { convertLegacyChartConfig, convertLegacyChartConfigNow, getLegacyConversionTarget } from "./legacyCharts";
import { appendChartConfigs, FailedCharts } from "./viewChartConfigs";

/** A saved chart config, which has at least an id and a type. */
function isViewChartConfig(config: unknown): config is ViewChartConfig {
    return (
        typeof config === "object" &&
        config !== null &&
        "id" in config &&
        typeof config.id === "string" &&
        "type" in config &&
        typeof config.type === "string"
    );
}

/** Per–data-source view config (panel layout and optional highlight state). */
export type ViewDataDataSource = {
    panelWidth?: number;
    layout?: string;
    /** Persisted row indices to highlight when the view is loaded. */
    highlight?: number[];
};

/** View state: dataSources keyed by data source name, initialCharts, optional links. */
export type View = {
    name?: string;
    dataSources: Record<string, ViewDataDataSource>;
    initialCharts: Record<string, unknown[]>;
    links?: unknown[];
    viewImage?: string;
    [key: string]: unknown;
};

export type UpdatedColumns = any;
export type MetaData = any;
export type ChartError = any;

export type State =
    | {
          view: View;
          currentView: string;
          all_views: string[] | null;
          updatedColumns: UpdatedColumns;
          metadata: MetaData;
          chartErrors?: ChartError[];
          /** Sent only when this runtime may write it: see `ProjectComputed.savedGraph`. */
          computed_graph?: ComputedGraph;
      }
    | undefined;

const removeImageProp = (state: State) => {
    const cloneState = { ...state };
    if (cloneState?.view?.viewImage) {
        // biome-ignore lint/performance/noDelete: setting to undefined leads to an obscure issue with hasUnsavedChanges
        delete cloneState.view.viewImage;
    }
    return cloneState;
};

class ViewManager {
    @observable accessor current_view = "";
    @observable accessor all_views: string[];
    @observable accessor lastSavedState: State;
    @observable accessor showGallery = false;
    /**
     * Opens views in place of `checkAndChangeView` while something other than the panes shows them
     * (the workspace preview), so that it knows when one loads or fails. Unset, views open as usual.
     */
    viewOpener?: (view: string) => void;
    /** Told of each rename, so that whatever `viewOpener` opens views through knows the view shown by its new name. */
    onViewRenamed?: (oldName: string, newName: string) => void;
    private cm: ChartManager;
    /** The alert that the charts converted as a view loads share, and how many it has counted. */
    private legacyConversionAlert?: { id: string; count: number };

    constructor(current_view = "", all_views: string[] = []) {
        this.cm = window.mdv.chartManager;
        this.current_view = current_view;
        this.all_views = all_views;
        // the charts already open are converted when the setting is turned on, as they would be on load;
        // turning it off leaves them converted
        reaction(
            () => convertLegacyChartsSetting.get(),
            (value) => {
                if (value === "on") this.convertOpenLegacyCharts();
            },
        );
        // todo: uncomment when we fix state issues
        // setTimeout(() => {
        //     this.lastSavedState = this.cm.getState();
        // }, 1000);
    }

    getCleanPrevState() {
        return removeImageProp(toJS(this.lastSavedState));
    }

    getCleanCurrState() {
        const currState = this.cm.getState();
        return removeImageProp(toJS(currState));
    }

    /**
     * Tells the user that a chart was loaded as its current equivalent, which is a change to the view
     * they may want to save. A view loads its charts together, so they share one alert whose count
     * is updated as each is converted.
     */
    reportLegacyConversion() {
        const alert = this.legacyConversionAlert;
        const count = alert && alert.id in this.cm.infoAlerts ? alert.count + 1 : 1;
        // only the setting's own conversions are worth pointing at it for; others always happen
        const setting =
            convertLegacyChartsSetting.get() === "on" ? " (see Convert legacy charts in Settings › Preferences)" : "";
        const msg =
            count === 1
                ? `A legacy chart was converted to its current equivalent; save the view to keep the change${setting}`
                : `${count} legacy charts were converted to their current equivalents; save the view to keep the changes${setting}`;
        if (alert && count > 1) {
            this.cm.updateInfoAlert(alert.id, msg);
            alert.count = count;
        } else {
            const id = this.cm.createInfoAlert(msg, { duration: 6000 });
            this.legacyConversionAlert = { id, count };
        }
    }

    /**
     * Converts the config of a chart that a view is loading, if the browser setting for that is on, or
     * its type always converts. Charts the user adds themselves are not passed through here.
     */
    convertLegacyChartOnLoad(dataSource: string, config: { type: string; title?: string }) {
        const convertedFrom = convertLegacyChartConfig(config, this.cm.dsIndex[dataSource]?.dataStore);
        if (!convertedFrom) return;
        console.log(`Loading legacy chart '${config.title}' (${convertedFrom}) as ${config.type}`);
        this.reportLegacyConversion();
    }

    /** Converts each open chart that has a current equivalent, one at a time, sharing one alert. */
    async convertOpenLegacyCharts() {
        const charts = Object.values(this.cm.charts)
            .map(({ chart }) => chart)
            .filter((chart) => chart && getLegacyConversionTarget(chart.config, chart.dataStore));
        for (const chart of charts) {
            if (await this.convertLegacyChart(chart, { announce: false })) this.reportLegacyConversion();
        }
    }

    /**
     * Replaces a legacy chart with its current equivalent, in the same place and with the same
     * settings that both understand. If the new chart cannot be created, the original is restored.
     * @param announce whether to show an alert naming the chart once it is converted
     * @returns whether the chart was converted
     */
    async convertLegacyChart(chart: BaseChart<any>, { announce = true } = {}): Promise<boolean> {
        let current: unknown;
        try {
            current = chart.getConfig();
        } catch (error) {
            // a chart that has not finished loading (e.g. a Viv image) can fail to describe itself
            console.warn("Using the config a chart was created with, as it could not be read", error);
            current = chart.config;
        }
        const original = JSON.parse(JSON.stringify(current));
        const config = JSON.parse(JSON.stringify(original));
        if (!convertLegacyChartConfigNow(config, chart.dataStore)) return false;
        const dataSource = chart.dataStore.name;
        const links = snapshotChartLinks(this.cm.viewData.links, config.id);
        this.cm.removeChart(chart);
        let converted = false;
        try {
            await this.cm.addChart(dataSource, config, true);
            converted = !!this.cm.charts[config.id]?.chart;
        } catch (error) {
            console.error(`Could not convert chart '${original.title}'`, error);
        }
        if (!converted) {
            // the converted chart's error placeholder gives way to the original
            this.cm.removeFailedChart(config.id);
            // `addChart` does not convert, so this puts back what was there
            await this.cm.addChart(dataSource, original, true);
            this.cm.createInfoAlert(`Could not convert '${original.title}'; it has been left as it was`, {
                type: "danger",
                duration: 4000,
            });
        }
        restoreChartLinks(this.cm.viewData.links ?? [], links, config.id, (link) => this.cm._setUpLink(link));
        if (!converted) return false;
        if (announce) {
            const typeName = (type: string) => BaseChart.types[type]?.name ?? type;
            this.cm.createInfoAlert(
                `Converted '${config.title}' from ${typeName(original.type)} to ${typeName(config.type)}`,
                { duration: 4000 },
            );
        }
        return true;
    }

    /**
     * Groups of a datasource's multi-line charts that could be one grid chart (see
     * `findMultiLineMerges`), read from the charts as saving the view would.
     */
    findMultiLineMerges(dataSource: string): MultiLineMerge[] {
        const charts = Object.fromEntries(
            Object.entries(this.cm.charts).filter(([, entry]) => entry.dataSource.name === dataSource),
        );
        const usesGridstack = (ds: string) => this.cm.viewData.dataSources[ds]?.layout === "gridstack";
        const initialCharts: Record<string, unknown[]> = { [dataSource]: [] };
        appendChartConfigs(initialCharts, charts, new FailedCharts(), usesGridstack);
        const dataStore = this.cm.dsIndex[dataSource]?.dataStore;
        return findMultiLineMerges(initialCharts[dataSource].filter(isViewChartConfig), {
            gridstack: usesGridstack(dataSource),
            getName: (field) => dataStore?.getColumnName(field) ?? field,
        });
    }

    /**
     * Replaces the charts of a merge with the one chart that stands for them, which keeps the
     * first chart's id and links. If it cannot be created, the charts are put back as they were.
     * @returns whether the charts were merged
     */
    async mergeMultiLineCharts(dataSource: string, merge: MultiLineMerge): Promise<boolean> {
        const charts = merge.charts.map((config) => this.cm.charts[config.id]?.chart);
        if (!charts.every(Boolean)) return false;
        const { id } = merge.config;
        const links = snapshotChartLinks(this.cm.viewData.links, id);
        for (const chart of charts) this.cm.removeChart(chart);
        let merged = false;
        try {
            await this.cm.addChart(dataSource, structuredClone(merge.config), true);
            merged = !!this.cm.charts[id]?.chart;
        } catch (error) {
            console.error(`Could not merge ${charts.length} multi-line charts`, error);
        }
        if (!merged) {
            this.cm.removeFailedChart(id);
            for (const config of merge.charts) await this.cm.addChart(dataSource, structuredClone(config), true);
            this.cm.createInfoAlert("Could not merge the charts; they have been left as they were", {
                type: "danger",
                duration: 4000,
            });
        }
        restoreChartLinks(this.cm.viewData.links ?? [], links, id, (link) => this.cm._setUpLink(link));
        if (merged) {
            this.cm.createInfoAlert(
                `Merged ${charts.length} multi-line charts into one; save the view to keep the change`,
                { duration: 6000 },
            );
        }
        return merged;
    }

    // Setters
    @action
    setView(view: string) {
        this.current_view = view;
    }

    @action
    setAllViews(all_views: string[]) {
        if (_.isEqual(this.all_views, all_views)) {
            return;
        }
        this.all_views = all_views;
    }

    @action
    setLastSavedState(state: State) {
        this.lastSavedState = state;
    }

    // Check for any unsaved changes and show add view dialog
    @action
    checkAndAddView() {
        // todo: uncomment if else when we fix state issues
        // if (this.hasUnsavedChanges()) {
        //     this.cm.showSaveViewDialog(() => this.cm.showAddViewDialog());
        // } else {
        this.cm.showAddViewDialog();
        // }
    }

    /** Opens a view chosen by the user, through `viewOpener` if one is set. */
    openView(view: string) {
        if (this.viewOpener) this.viewOpener(view);
        else void this.checkAndChangeView(view);
    }

    // Check for any unsaved changes and change view
    @action
    checkAndChangeView(view: string, _isDelete = false): Promise<boolean> {
        // todo: uncomment if else when we fix state issues
        // if (this.hasUnsavedChanges() && !isDelete) {
        //     this.cm.showSaveViewDialog(() => {
        //         this.changeView(view);
        //     });
        // } else {
        return this.changeView(view);
        // }
    }

    /**
     * Change the current view. Resolves to whether the new view loaded. The old view is cleared and `current_view`
     * set before the new one is fetched, so after a failure neither view is shown.
     */
    @action
    changeView(view: string): Promise<boolean> {
        // coderabbit had a comment about potential undefined state if there is an error here
        // I think it is somewhat ok for now, but more robust rollback logic is worth considering
        try {
            const { viewData, dsIndex, contentDiv } = this.cm;
            for (const ds in this.cm.viewData.dataSources) {
                const d = dsIndex[ds];
                if (d && viewData.dataSources[ds]?.layout === "gridstack") {
                    this.cm.gridStack.destroy(d);
                }
            }
            this.cm.removeAllCharts();
            contentDiv.innerHTML = "";
            // the next view's conversions are counted afresh
            this.legacyConversionAlert = undefined;
            this.setView(view);
            return (
                this.cm
                    .viewLoader(view)
                    .then(async (data: object) => {
                        await this.cm._init(data);
                        const state = this.cm.getState();
                        this.setLastSavedState(state);
                        // todo: uncomment when we fix state issues
                        // check for anything that might escape our more formal logic
                        // setTimeout(() => {
                        //     if (this.hasUnsavedChanges()) {
                        //         // this happens when changing to a view with gridstack layout
                        //         console.warn("Unexpected unsaved changes shortly after changing view");
                        //         this.hasUnsavedChanges(true);
                        //     } else {
                        //         console.log("✅ View changed without unexpected unsaved changes being detected");
                        //     }
                        // }, 500);
                        return true;
                    })
                    // after the `then`, so it also catches the view failing to build, not only to load
                    .catch((error: unknown) => {
                        console.error(`error while loading view '${view}'`, error);
                        return false;
                    })
            );
        } catch (error) {
            console.error("error while changing view", error);
            return Promise.resolve(false);
        }
    }

    async createImageofView() {
        const t = performance.now();
        try {
            // aspect ratio doesn't work properly when the window is resized, commenting for now
            const root = this.cm.contentDiv;
            const dataUrl = await screenshot(root);
            const dt = performance.now() - t;
            console.log(`createImageOfView took ${(dt / 1000).toFixed(1)}s`);
            return dataUrl;
        } catch (error) {
            console.error("error while creating image", error);
            return "";
        }
    }

    async getViewDetails() {
        try {
            const viewList: { name: string; image: string }[] = [];
            for (const view of this.all_views) {
                const data = await this.cm.viewLoader(view);
                viewList.push({ name: view, image: data?.viewImage });
            }
            return viewList;
        } catch (error) {
            console.error("error while getting view details", error);
            return [];
        }
    }

    // Save the current state
    @action
    async saveView(errorHandler?: (state: State) => boolean) {
        const t = performance.now();
        try {
            const imageUrl = await this.createImageofView();
            const state: State = this.cm.getState();
            if (!state) {
                return;
            }
            const chartErrors = state.chartErrors ?? [];
            if (chartErrors.length > 0) {
                // handling the errors differently if errorHandler is supplied
                if (errorHandler) {
                    const handled = errorHandler(state);
                    // handle it differently if required
                    if (!handled) {
                        throw chartErrors;
                    }
                } else {
                    throw chartErrors;
                }
            }
            state.view.viewImage = imageUrl;
            this.cm._callListeners("state_saved", state);
            this.setLastSavedState(state);
        } catch (error) {
            console.error("error while saving view", error);
        }
        console.log(`view saved in ${((performance.now() - t) / 1000).toFixed(1)}s`);
    }

    // Add a new view
    @action
    async addView(viewName: string, checkedDs: { [name: string]: boolean }, isCloneView: boolean) {
        try {
            const { viewData, dsIndex, contentDiv } = this.cm;
            // Add and set the new view only if it doesn't already exist
            if (!this.all_views.includes(viewName)) {
                this.setAllViews([...this.all_views, viewName]);
            }
            this.setView(viewName);
            if (!isCloneView) {
                //remove all charts and links
                for (const ds in viewData.dataSources) {
                    if (viewData.dataSources[ds]?.layout === "gridstack") {
                        const d = dsIndex[ds];
                        if (!d) continue;
                        this.cm.gridStack.destroy(d);
                    }
                }
                this.cm.removeAllCharts();
                viewData.links = [];
                const state = this.cm.getState();
                state.view.initialCharts = {};
                state.view.dataSources = {};
                //add the required datasources (checkedIds) to the view
                for (const name in checkedDs) {
                    if (checkedDs[name]) {
                        state.view.initialCharts[name] = [];
                        state.view.dataSources[name] = {};
                    }
                }

                contentDiv.innerHTML = "";
                await this.cm._init(state.view);
                await this.saveView();
            } else {
                // Get current state before clearing
                const state = this.cm.getState();

                // Update the view name in the state
                state.view.name = viewName;

                // Clear existing gridstack instances
                for (const ds in viewData.dataSources) {
                    if (viewData.dataSources[ds]?.layout === "gridstack") {
                        const d = dsIndex[ds];
                        if (!d) continue;
                        this.cm.gridStack.destroy(d);
                    }
                }

                // Clear content and reinitialize
                contentDiv.innerHTML = "";
                await this.cm._init(state.view);
                // Save the view
                await this.saveView();
            }
        } catch (error) {
            console.error("error in add view", error);
        }
    }

    // Delete current view
    @action
    deleteView() {
        try {
            //remove the view choice and change view to the next one
            const view = this.current_view;

            // update the views
            const updatedViews = this.all_views.filter((v) => v !== view);
            this.setAllViews(updatedViews);

            const state = this.cm.getState();

            //want to delete view and update any listeners
            state.view = null;

            this.cm._callListeners("state_saved", state);

            if (updatedViews.length > 0) {
                // set current view to initial view
                const nextView = updatedViews[0];
                this.setView(nextView);
                // the view is already deleted, so loading the next one again after a failure deletes nothing
                if (this.viewOpener) this.viewOpener(nextView);
                else this.checkAndChangeView(nextView, true);
            } else {
                // no other views exist
                this.cm.removeAllCharts();
                this.cm.viewData = {};
                this.cm.showAddViewDialog();
            }
        } catch (error) {
            console.error("error in delete view", error);
        }
    }

    /**
     * Show a datasource the current view does not have yet, with `charts` on it. The view is
     * rebuilt from its current state plus the new pane, as cloning a view does.
     */
    @action
    async addDataSourceToView(name: string, charts: object[] = [], layout = "absolute") {
        const { viewData, dsIndex, contentDiv } = this.cm;
        if (viewData.dataSources[name]) return;
        const state = this.cm.getState();
        if (!state) return;
        state.view.dataSources[name] = { layout };
        state.view.initialCharts[name] = charts;
        for (const ds in viewData.dataSources) {
            const d = dsIndex[ds];
            if (d && viewData.dataSources[ds]?.layout === "gridstack") this.cm.gridStack.destroy(d);
        }
        this.cm.removeAllCharts();
        contentDiv.innerHTML = "";
        await this.cm._init(state.view);
    }

    @action
    async saveAsView(viewName: string) {
        await this.addView(viewName, {}, true);
    }

    @action
    setShowGallery(show: boolean) {
        this.showGallery = show;
    }

    @action
    async renameView(oldName: string, newName: string) {
        try {
            const root = getProjectRoot();
            const resp = await getPostData(`${root}/rename_view`, { old_name: oldName, new_name: newName });
            if (!resp?.success) throw new Error(resp?.error ?? "Rename failed");
            const updated = this.all_views.map((v) => (v === oldName ? newName : v));
            this.setAllViews(updated);
            if (this.current_view === oldName) {
                this.setView(newName);
            }
            this.onViewRenamed?.(oldName, newName);
        } catch (error) {
            console.error("error renaming view", error);
            throw error;
        }
    }

    @action
    async reorderViews(newOrder: string[]) {
        try {
            const root = getProjectRoot();
            const resp = await getPostData(`${root}/reorder_views`, { order: newOrder });
            if (!resp?.success) throw new Error(resp?.error ?? "Reorder failed");
            this.setAllViews(newOrder);
        } catch (error) {
            console.error("error reordering views", error);
            throw error;
        }
    }

    @action
    async setGalleryDefault(show: boolean) {
        try {
            const root = getProjectRoot();
            const resp = await getPostData(`${root}/set_gallery_default`, { show });
            if (!resp?.success) throw new Error(resp?.error ?? "Set gallery default failed");
            this.cm.config.show_gallery_on_open = show;
        } catch (error) {
            console.error("error setting gallery default", error);
            throw error;
        }
    }

    checkUnsavedState(action: () => void) {
        if (this.hasUnsavedChanges()) {
            this.cm.showSaveViewDialog(action);
        } else {
            action();
        }
    }

    // Helper to check if the current state differs from the last saved state
    hasUnsavedChanges(verbose = false) {
        if (this.lastSavedState === null) return true;

        const currState = this.cm.getState();

        if (currState.chartErrors && currState.chartErrors.length > 0) {
            console.log("errors while getting state", currState.chartErrors);
            return false;
        }

        const currentState = removeImageProp(toJS(currState));
        const prevState = removeImageProp(toJS(this.lastSavedState));

        if (verbose) {
            console.log("inside currentState", currentState);
            console.log("inside prevState", prevState);
        }
        // nb, we should consider updatedColumns, maybe some other things...
        // but not the entire state (e.g. not all_views). The computed graph is saved with the view.
        return (
            !_.isEqual(currentState.view, prevState.view) ||
            !_.isEqual(currentState.computed_graph, prevState.computed_graph)
        );
    }
}

export default ViewManager;
