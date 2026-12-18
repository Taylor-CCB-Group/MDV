import { action, autorun, type IAutorunOptions, type IReactionDisposer, makeAutoObservable } from "mobx";
import tippy, { type Instance as TippyInstance } from "tippy.js";
import { forkChartCopyLayers } from "@/computed/forkNodes";
import type DataStore from "@/datastore/DataStore";
import type Dimension from "@/datastore/Dimension";
import { ColumnQueryMapper, decorateChartColumnMethods, loadColumnData } from "@/datastore/decorateColumnMethod";
import type { FieldSpec, FieldSpecs } from "@/lib/columnTypeHelpers";
import { g } from "@/lib/utils";
import type { BaseDialog } from "@/utilities/Dialog";
import DebugJsonDialogReactWrapper from "../react/components/DebugJsonDialogReactWrapper";
import SettingsDialogReactWrapper from "../react/components/SettingsDialogReactWrapper";
import { ContextMenu } from "../utilities/ContextMenu.js";
import { createEl } from "../utilities/Elements.js";
import { getRandomString } from "../utilities/Utilities";
import { chartTypes } from "./ChartTypes";
import { initialiseChartConfig } from "./chartConfigUtils";
import { type ChartHost, hostForNewChart } from "./chartHost";
import type { DataColumn, FieldName, GuiSpecs, Quantiles } from "./charts";
import getParamsGuiSpec from "./dialogs/utils/ParamsSettingGui";
import "tippy.js/dist/tippy.css";
import { createElement, type ReactNode } from "react";
import type { Root } from "react-dom/client";
import { isDateColumn } from "@/lib/dateFormat";
import ColorLegend from "@/react/components/legend/ColorLegend";
import LegendStripControls from "@/react/components/legend/LegendStripControls";
import LegendWrapper, {
    type LegendPlacement,
    type LegendSummary,
    type LegendWrapperComponentProps,
} from "@/react/components/legend/LegendWrapper";
import { buildColorLegendSpec } from "@/react/legend/color_legend/buildColorLegendSpec";
import {
    type ColorLegendFilter,
    clearColorLegendFilter,
    destroyColorLegendFilter,
    getActiveCategoricalColorLegendValue,
    getActiveContinuousColorLegendRange,
    restoreColorLegendFilter,
    setContinuousColorLegendFilter,
    toggleCategoricalColorLegendFilter,
} from "@/react/legend/color_legend/colorLegendFilter";
import type { ColorLegendSpec } from "@/react/legend/color_legend/types";
import { createMdvPortal } from "@/react/react_utils";
import { ensureLazyChartTypeRegistered } from "./lazyChartRegistrations";
import { getLegacyConversionTarget } from "./legacyCharts";
import type { PaneGeometry } from "./viewChartConfigs";
import { StoredFilters } from "./viewFilterReadiness";

/** The legend's minimised form: its title and a few colours. */
function colorLegendSummary(spec: ColorLegendSpec): LegendSummary {
    if (spec.kind === "categorical") {
        const shown = spec.items.slice(0, 4);
        return {
            label: spec.label,
            swatches: shown.map((item) => item.color),
            more: spec.items.length - shown.length,
        };
    }
    return { label: spec.label, gradient: spec.colors };
}

/** A saved legend size from a view's config: [width, height] in pixels. */
function isLegendSize(value: unknown): value is [number, number] {
    return Array.isArray(value) && value.length === 2 && value.every((n) => typeof n === "number" && n > 0);
}

export type ChartEventType = string;
/** A dot on a chart's "more" menu icon, for a problem described in its debug dialog. */
export type MenuPip = { level: "error" | "notice"; tooltip: string };
export type Listener = (type: ChartEventType, data: any) => void;
export type LegacyColorBy = { column: DataColumn<any> };
export type BaseConfig = {
    id: string;
    size: [x: number, y: number];
    title: string;
    legend: string;
    type: string;
    param: FieldSpecs;
    title_color?: string;
    version?: string; // Schema version for future migration support
    /** Where the chart's legends go. Without it they float over the plot, as before. */
    legend_layout?: LegendLayoutConfig;
} & ColorConfig;
export type LegendLayoutConfig = {
    /** "top" puts the legends in a strip above the plot, which shrinks to make room. */
    position?: "overlay" | "top";
};
/**
 * All chart config types include a color configuration, (although not all charts use it).
 *
 * It may also be possible to have nested properties of this kind - such as a chart with multiple layers,
 * each with its own color config.
 */
export type ColorConfig = {
    //nb this needs to be updated...
    color_by?: FieldSpec | LegacyColorBy;
    color_legend?: any;
    log_color_scale?: boolean;
    trim_color_scale?: keyof Quantiles | "none";
    color_overlay?: number;
    fallbackOnZero?: boolean;
    hideMissing?: boolean;
};
export type ColumnChangeEvent = { columns: FieldName[]; hasFiltered: boolean };
export type ColorOptions = any;
export type ContextMenuItem = { text: string; icon: string; func: () => void; pip?: MenuPip["level"] };
export type SettingsDialogFolderState = {
    isOpen: boolean;
    isOpenBeforeSearch: boolean;
    appliedSearchTerm: string;
};
export type SettingsDialogState = {
    searchTerm: string;
    folderStates: Record<string, SettingsDialogFolderState>;
};
/** Something a chart shows in a dialog of its own, which a host may show beside its settings instead. */
export type ChartPanel = { id: string; label: string; render(): ReactNode };
/**
 * A JSON string representing a chart configuration.
 *
 * The generic parameter `T` is the type of the chart configuration - maybe overkill, or maybe useful at some point.
 */
export type SerialString<_T extends BaseConfig> = string;
class BaseChart<T extends BaseConfig> {
    config: T;
    __doc__: Document;
    dataStore: DataStore;
    listeners: Record<string, Listener>;
    title: HTMLDivElement;
    div: HTMLElement;
    titleBar: HTMLDivElement;
    menuSpace: HTMLDivElement;
    contentDiv: HTMLDivElement;
    resetButton: HTMLButtonElement | HTMLSpanElement;
    contextMenu: ContextMenu;
    dialogs: BaseDialog[] = [];
    /** What shows this chart, and what it asks for other charts and links (see `chartHost.ts`). */
    host: ChartHost = hostForNewChart(this);
    settingsDialogState?: SettingsDialogState;
    legendIcon: HTMLElement;
    /** `toolHost`: where the chart puts its selection tools, when something outside the chart shows them */
    observable: { container: HTMLElement; toolHost?: HTMLElement };
    width = 0;
    height = 0;
    menuTooltips: TippyInstance[] = [];
    /** The "more" (hamburger) menu icon, which `setMenuPip` marks. */
    moreIcon: HTMLSpanElement;
    menuPip: MenuPip | null = null;
    legend: HTMLDivElement | undefined;
    /** What the color legend's frame was last drawn with; see `setColorLegend`. */
    private colorLegendFrameKey?: string;
    colorLegendWrapper: LegendWrapper<ColorLegendSpec, T>;
    /** The strip between the title bar and the plot that holds the legends when they're on top. */
    legendBand: HTMLDivElement;
    private legendBandItems: HTMLDivElement;
    private legendBandControls: HTMLDivElement;
    private legendBandControlsRoot: Root | null = null;
    /** Stops following the strip's height, and cancels a resize still waiting for the next frame. */
    private stopWatchingLegendBand: (() => void) | null = null;
    colorLegendFilterDimension: Dimension | null = null;
    colorLegendFilterDimensionKind: ColorLegendFilter["kind"] | null = null;
    colorLegendFilter: ColorLegendFilter | null = null;
    isFullscreen = false;
    /** Set by a host that lays the chart out itself: called on leaving full screen instead of restoring the pane's size. */
    onFullscreenExit?: () => void;
    /** Set by a host that shows the chart outside its pane: where it was in the pane, which saving the view keeps. */
    paneGeometry?: PaneGeometry;
    /** Set by a host that shows the chart's panels itself: opening one asks the host instead of opening its dialog. */
    panelHost?: { open(panelId: string): void };
    fullscreenIcon: HTMLSpanElement;
    _fullscreenChangeHandler: () => void;
    // activeQueries: Record<string, (string | MultiColumnQuery)[]> = {};
    activeQueries: ColumnQueryMapper<T>;
    /**
     * The base constructor
     * @param {import("./charts.js").DataStore} dataStore - The datastore object that contains the data for this chart
     * @param {string | HTMLDivElement} div - The id of the div element or the element itself to house the chart
     * @param {Object} config - The config describing the chart
     */
    constructor(dataStore: DataStore, div: HTMLDivElement | string, config: T) {
        //******adapt legacy configs
        if (config.color_by) {
            const { color_by } = config;
            //nb we might want to represent columns as something other than string soon, in which case this will need to be updated
            //@ts-expect-error color_by.column type
            if (typeof color_by !== "string" && color_by.column) {
                //@ts-expect-error color_by.column type
                config.color_by = color_by.column.field;
            }
        }
        //**********
        // this needs to be set before we initialise the config
        this.dataStore = dataStore;

        //copy the config,
        // this.config = JSON.parse(JSON.stringify(config));
        //^^ previously, only react charts had observable config
        //and make it observable etc... may apply some other processing e.g. in case of 'virtual columns'
        //   we've been experimenting with applying this to all charts
        //   but there are issues with mobx actions that result in mutations to the config
        //... so perhaps the idea of keeping that property to react charts is a good one?
        this.config = initialiseChartConfig(config, this);
        //thinking about having arguments like `@loadColumnData(['param'])`, but requires a bit of work
        //and would break compatibility with `"methodsUsingColumns"` forcing us to update all charts using that.
        this.activeQueries = new ColumnQueryMapper(this, {
            setParams: ["param"],
            //! warning - we do still need some manual intervention in deserialisation
            //- this is under active review now, 28-11-2025 -
            setToolTipColumn: "tooltip.column",
            colorByColumn: "color_by",
        });
        //this needs to be called after we initialise the config
        decorateChartColumnMethods(this);
        this.colorLegendWrapper = new LegendWrapper(this);

        //required in case added to separate browser window
        this.__doc__ = document;

        this.listeners = {};

        //create the DOM elements
        const divElement = typeof div === "string" ? document.getElementById(div) : div;
        if (!divElement) throw new Error("failed to get div element");
        this.div = divElement;
        this.div.classList.add("ciview-chart-panel");
        this.titleBar = createEl("div", {
            classes: ["ciview-chart-titlebar"],
        });

        this.title = createEl(
            "div",
            {
                classes: ["ciview-chart-title"],
                text: config.title,
            },
            this.titleBar,
        );

        this.menuSpace = createEl(
            "div",
            {
                classes: ["ciview-chart-menuspace"],
            },
            this.titleBar,
        );

        this.contentDiv = createEl("div", {
            classes: ["ciview-chart-content"],
        });

        this.legendBand = createEl("div", { classes: ["ciview-chart-legend-band"] });
        this.legendBandItems = createEl("div", { classes: ["legend-band-items"] }, this.legendBand);
        this.legendBandControls = createEl("div", { classes: ["legend-band-controls"] }, this.legendBand);

        if (config.title_color) {
            this.titleBar.style.backgroundColor = config.title_color;
        }

        //reset button
        this.resetButton = this.addMenuIcon("fas fa-sync", "remove filter");
        this.resetButton.style.display = "none";
        this.resetButton.addEventListener("click", () => {
            this.removeFilter();
            // clear legend filter when reset button of chart is clicked
            clearColorLegendFilter(this);
            this.resetButton.style.display = "none";
        });

        //register with datastore to listen to filter events
        this.dataStore.addListener(this.config.id, (type, data) => {
            if (type === "filtered") {
                if (data === "all_removed") {
                    // clear legend filter when reset all filters button is clicked
                    clearColorLegendFilter(this);
                }
                this.onDataFiltered(data);
            } else if (type === "data_changed") {
                this.onDataChanged(data);
            } else if (type === "data_added") {
                this.onDataAdded(data);
            } else if (type === "data_highlighted") {
                if (data.source === this) {
                    this._callListeners("data_highlighted", data);
                }
                if (this.onDataHighlighted) {
                    this.onDataHighlighted(data);
                }
            }
        });

        // so that the menu item offering to convert this chart can name what it converts to
        const legacyTarget = getLegacyConversionTarget(config, dataStore);
        if (legacyTarget) {
            ensureLazyChartTypeRegistered(legacyTarget)?.catch((error) =>
                console.warn(`Failed to load chart type '${legacyTarget}'`, error),
            );
        }

        //set up context menu and icon which opens it
        this.contextMenu = new ContextMenu((data) => {
            const menu = this.getContextMenu(data);
            const convertTo = getLegacyConversionTarget(this.config, this.dataStore);
            if (convertTo) {
                menu.push({
                    text: `convert to ${BaseChart.types[convertTo]?.name ?? convertTo}`,
                    icon: "fas fa-exchange-alt",
                    func: () => window.mdv.chartManager.viewManager.convertLegacyChart(this),
                });
            }
            menu.push({
                text: "debug / report chart",
                icon: "fas fa-bug",
                pip: this.menuPip?.level,
                func: () => {
                    window.mdv.debugChart = this;
                    this.dialogs.push(new DebugJsonDialogReactWrapper(this.getConfig(), this));
                },
            });
            menu.push({
                text: "copy config JSON to clipboard",
                icon: "fas fa-copy",
                func: () => navigator.clipboard.writeText(JSON.stringify(this.getConfig(), null, 2)),
            });
            return menu;
        });

        this.moreIcon = this.addMenuIcon("fas fa-bars", "more");
        this.moreIcon.addEventListener("click", (e) => this.contextMenu.show(e));

        this.addMenuIcon("fas fa-cog", "settings").addEventListener("click", (e) => this._openSettingsDialog(e));

        this.addMenuIcon("fas fa-copy", "duplicate chart").addEventListener("click", () => {
            const newConfig = JSON.parse(JSON.stringify(this.getConfig()));
            newConfig.id = getRandomString();
            newConfig.title = `${newConfig.title} copy`;
            const cm = window.mdv.chartManager;
            cm.addChart(this.dataStore.name, forkChartCopyLayers(cm, newConfig));
        });

        //info icon
        this.legendIcon = this.addMenuIcon("fas fa-info", config.legend || "No description", { size: "medium" });

        let oldSize = config.size;
        this._fullscreenChangeHandler = action(() => {
            //nb, debounced version of setSize also being called by gridstack - doesn't seem to cause any problems
            if (this.__doc__.fullscreenElement) {
                if (this.div === this.__doc__.fullscreenElement) {
                    this.observable.container = this.div;
                    const rect = window.screen;
                    this.setSize(rect.width, rect.height);
                    for (const d of this.dialogs) {
                        d.setParent(this.contentDiv);
                    }

                    // Updating the icon
                    if (this.fullscreenIcon) {
                        const iconEl = this.fullscreenIcon.querySelector("i");
                        if (iconEl) {
                            iconEl.classList.remove("fa-expand");
                            iconEl.classList.add("fa-compress");
                        }
                        this.fullscreenIcon.setAttribute("aria-label", "Exit Full Screen");
                    }
                } else if (this.__doc__.fullscreenElement.contains(this.div)) {
                    // An ancestor element (e.g. datasource panel) is fullscreen -
                    // update the container so MUI modals render inside the fullscreen element
                    this.observable.container = this.__doc__.fullscreenElement as HTMLElement;
                }
                this.isFullscreen = true;
            } else {
                this.observable.container = this.__doc__.body;

                if (this.onFullscreenExit) {
                    this.onFullscreenExit();
                } else {
                    // Reset the size of chart
                    this.setSize(...oldSize);
                    const cm = window.mdv.chartManager;
                    // we could make GridstackManager also change the setSize method?
                    // then we'd avoid any gridstack code in here
                    // but this is probably easier to understand anyway.
                    if (cm.viewData.dataSources[this.dataStore.name]?.layout === "gridstack") {
                        cm.gridStack.manageChart(this, this.dataSource, false, true);
                    }
                }
                for (const d of this.dialogs) {
                    d.setParent(null);
                }

                // Updating the icon
                if (this.fullscreenIcon) {
                    const iconEl = this.fullscreenIcon.querySelector("i");
                    if (iconEl) {
                        iconEl.classList.remove("fa-compress");
                        iconEl.classList.add("fa-expand");
                    }
                    this.fullscreenIcon.setAttribute("aria-label", "Full Screen");
                }
                this.isFullscreen = false;
            }
        });
        // Listen on the document so we catch fullscreen changes on ancestor elements
        // (e.g. datasource panel fullscreen), not just when this.div itself goes fullscreen.
        this.__doc__.addEventListener("fullscreenchange", this._fullscreenChangeHandler);
        this.fullscreenIcon = this.addMenuIcon("fas fa-expand", "Full Screen", {
            func: async () => {
                try {
                    if (!this.isFullscreen) {
                        oldSize = [...this.config.size];
                        await this.div.requestFullscreen();
                    } else {
                        await this.__doc__.exitFullscreen();
                    }
                } catch (error) {
                    console.error("fullscreen error caused: ", error);
                }
            },
        });

        this.div.append(this.titleBar);
        this.div.append(this.legendBand);
        this.div.append(this.contentDiv);
        this.watchLegendBand();
        this.listeners = {};

        //work out width and height based on container
        this._setDimensions();
        this.deferredInit(() => {
            // the chart may be removed before this runs; its legend would be left behind
            if (this.removed) return;
            try {
                //some charts weren't properly initialising the color legend, so doing it here may help that to be more consistent.
                //there is an implementation of the method here in BaseChart, but we wrap in a try/catch as it assumes other associated methods are also implemented.
                //Calling this in a timeout helps ensure that the chart is fully constructed before we try to do this.
                this.setColorLegend();
            } catch (_e) {}
        });
        // provide some observable mobx state for useOuterContainer()
        this.observable = makeAutoObservable<{ container: HTMLElement; toolHost?: HTMLElement }>({
            container: this.__doc__.body,
            toolHost: undefined,
        });
    }
    /**
     * The filters saved in this chart's config that it applies some time after its constructor returns
     * (e.g. in React effects). A view that is loading waits for these before resolving active links to this
     * chart's dataSource - see `viewFilterReadiness.ts`. Nothing to do for filters applied in the constructor.
     */
    storedFilters = new StoredFilters();
    _deferredInits: Promise<void>[] = [];
    /**
     * During chart initialisation, we defer some actions until after the constructor has returned.
     * This is particularly used for active column queries in cases where we call methods with deserialised data
     * on chart methods that may not be ready yet.
     * @param callback - a function that will be called in a `setTimeout` after the js event loop has completed.
     * @param delay - an optional delay to wait before calling the callback, most actions shouldn't need this,
     * but things related to layout might do.
     */
    deferredInit(callback: () => void, delay = 0) {
        if (this._alreadyCheckedDeferReady) {
            //! the current implementation isn't sophisticated enough to handle this...
            console.error("called deferredInit after deferredInitsReady");
        }
        const promise = new Promise<void>((resolve) => {
            callback();
            resolve();
        });
        this._deferredInits.push(promise);
        setTimeout(callback, delay);
    }
    _alreadyCheckedDeferReady = false;
    /**
     * This method should be called during chart initialisation, at a time when all deferred initialisations have been added.
     * It returns a promise that resolves when all deferred initialisations have been completed,
     * which should indicate that the chart is fully initialised - meaning that calling getConfig()
     * should return a valid configuration, with a value that will not change until some kind of user interaction.
     */
    async deferredInitsReady() {
        if (this._alreadyCheckedDeferReady) {
            console.warn("repeated call to deferredInitsReady");
        }
        this._alreadyCheckedDeferReady = true;
        return Promise.allSettled(this._deferredInits);
    }
    reactionDisposers: IReactionDisposer[] = [];
    mobxAutorun(fn: () => void, opts?: IAutorunOptions) {
        const disposer = autorun(fn, opts);
        this.reactionDisposers.push(disposer);
        return disposer;
    }
    _getContentDimensions() {
        return {
            //PJT to review re. gridstack.
            top: 5,
            left: 5,
            height: this.height,
            width: this.width - 5,
        };
    }
    get dataSource() {
        //this fails if we're still in chart construction
        //return window.mdv.chartManager.charts[this.config.id].dataSource;
        const name = this.dataStore.name;
        const ds = this.host.dataSources.get(name);
        if (!ds) {
            throw new Error(`failed to find dataSource ${name}`);
        }
        return ds;
    }

    getFilter(): any {}

    /** appears to be an appropriate type signature from glancing at uses in the code */
    setFilter(_active: boolean) {}

    /**
     * Adds a listener to the datastore that will be called when an event occurs,
     * passing the event type and any data. There are the following different types
     * of event:-
     * <ul>
     * <li> removed - called when the chart has been removed </li>
     * </ul>
     * @param id - a unique id indetifying the listener
     * @param listener - a function that accepts two paramaters, the type
     * of event and the data associated with it
     */
    addListener(id: string, listener: Listener) {
        this.listeners[id] = listener;
    }

    /**
     * Removes the specified listener from the chart
     * @param id The id of the listener to remove
     */
    removeListener(id: string) {
        if (!Object.hasOwn(this.listeners, id)) console.warn("listener not found");
        delete this.listeners[id];
    }

    _callListeners(type: ChartEventType, data: any) {
        for (const id in this.listeners) {
            this.listeners[id](type, data);
        }
    }

    /**
     * Adds a menu icon with tooltip to the title bar
     * @param icon - the css classs of the icon (space delimited).
     * @param tooltip - the tooltip text
     * @param config - extra inormation about the icon/tooltip
     * @param [config.size=small] - the size of the tooltip
     * @param [config.position=bottom] - the position of the tooltip.
     * @param [config.func] - a function that is called when the icon is clicked
     * @returns - the icon
     */
    addMenuIcon(
        icon: string,
        tooltip: string,
        config: { size?: string; position?: string; func?: (e: MouseEvent) => void } = {},
    ) {
        const sp = createEl(
            "span",
            {
                styles: {
                    margin: "0px 1px",
                },
            },
            this.menuSpace,
        );
        const t = tippy(sp, {
            content: tooltip,
            appendTo: this.div,
        });
        //need to store in order to switch document when chart is popped out/in
        this.menuTooltips.push(t);
        // event listener for hiding the tooltip on mouseleave event for popout window
        sp.addEventListener("mouseleave", () => {
            t.hide();
        });
        createEl(
            "i",
            {
                classes: ["ciview-chart-icon"].concat(icon.split(" ")), //a11y - we could use an actual button
            },
            sp,
        );
        if (config.func) {
            sp.addEventListener("click", (e) => config.func?.(e));
        }
        return sp;
    }

    /**
     * Mark the "more" menu icon, and its "debug / report chart" item, with a dot for a problem
     * whose details are in the chart's debug dialog (see `getDebugPanel`); null removes it.
     */
    setMenuPip(pip: MenuPip | null) {
        this.menuPip = pip;
        this.moreIcon.querySelector(".ciview-menu-pip")?.remove();
        const tooltip = this.menuTooltips.find((t) => t.reference === this.moreIcon);
        tooltip?.setContent(pip ? `more · ${pip.tooltip}` : "more");
        if (!pip) return;
        this.moreIcon.style.position = "relative";
        createEl("span", { classes: ["ciview-menu-pip", `ciview-menu-pip-${pip.level}`] }, this.moreIcon);
    }

    /**
     * Chart-specific content for the top of the chart's debug dialog, such as the problems
     * `setMenuPip` points to. Optional.
     */
    getDebugPanel?(): ReactNode;

    /**
     * Technical settings, offered in the chart's debug dialog rather than the regular settings dialog: things
     * that matter when diagnosing a problem (such as the rendering backend) more than when using the chart.
     * Optional.
     */
    getDebugSettings?(): GuiSpecs;

    /**
     * needs to be implemented by subclasses
     */
    removeFilter() {}

    /**
     * Called by the datastore when the data is filtered. Needs to
     * be implemented on any subclasses.
     * @param _dim - the dimension that has been filtered
     */
    onDataFiltered(_dim?: Dimension) {}

    setToolTipColumn?(column: FieldSpec): void;
    /**
     * Sets what `param[index]` would be, for a chart that keeps its columns in named props instead.
     * A link with `set_param` calls this when the chart has it, and writes `param` otherwise.
     */
    setParamAt?(index: number, column: FieldName): void;
    setBackgroundFilter?(column: FieldName): void;
    // only used by vanilla DensityScatterPlot
    changeContourParameter?(column: FieldName): void;
    colorByColumn?(c: FieldName): void;
    colorByDefault?(): void;
    /**Check if chart is composed of any columns whose data has
     * changed. if so re-calculate and re-draw chart (call onDataFiltered)
     * @param data - a list of column/fields whose data has been modified
     * @param data.columns a list of column ids whose data has changed
     * @param data.hasFiltered Whether a 'filtered' callback has already been
     * issued
     */
    onDataChanged(data: ColumnChangeEvent) {
        const columns = data.columns;
        //update any charts which use data from the columns
        //(if they haven't already been updated by the filter changing)
        if (!data.hasFiltered) {
            //@ts-expect-error param type - want a version of config with concrete column names as strings
            let cols: string | string[] = this.config.param;
            let isDirty = false;
            if (typeof this.config.param === "string") {
                cols = [this.config.param];
            }
            for (const p of cols) {
                if (columns.indexOf(p) !== -1) {
                    isDirty = true;
                    break;
                }
            }
            if (isDirty) {
                this.onDataFiltered();
            }
        }
        //recolor any charts coloured by the column
        //@ts-expect-error coloy_by/columns type
        if (columns.indexOf(this.config.color_by) !== -1) {
            //@ts-expect-error color_by => string
            this.colorByColumn?.(this.config.color_by);
        }
    }

    /**
     * Whether clicking or brushing the color legend filters rows by the legend's column.
     * Charts whose legend doesn't show a column's per-row values should return false.
     */
    isColorLegendFilterable(): boolean {
        return true;
    }

    /**
     * Whether a continuous color legend can be resized (categorical legends always can).
     * The continuous bar follows the legend's width, so this is on unless a chart opts out.
     */
    isColorLegendResizable(): boolean {
        return true;
    }

    getColorLegendSpec(): ColorLegendSpec | null {
        const colorBy = this.config.color_by;
        if (!colorBy || typeof colorBy !== "string") {
            return null;
        }
        const colorCol = this.dataStore.columnIndex[colorBy];
        const conf = {
            overideValues: {
                // Log color scales are not meaningful for calendar day numbers.
                colorLogScale: isDateColumn(colorCol) ? false : this.config.log_color_scale,
            },
        };
        this._addTrimmedColor(colorBy, conf);
        return buildColorLegendSpec(this.dataStore, colorBy, conf);
    }

    // getQunatile;

    _addTrimmedColor(column: FieldName, conf: any) {
        const tr = this.config.trim_color_scale;
        const col = this.dataStore.columnIndex[column];
        if (!col) throw `expected color column '${column}' in columnIndex for ${this.dataStore.name}`;
        if (tr && tr !== "none") {
            if (col.quantiles) {
                if ((col.quantiles as any) === "NA") return;
                conf.overideValues.min = col.quantiles[tr][0];
                conf.overideValues.max = col.quantiles[tr][1];
            }
        }
    }

    updateResetButtonVisibility(): void {
        if (this.colorLegendFilter || this.getFilter?.()) {
            this.resetButton.style.display = "inline";
        } else {
            this.resetButton.style.display = "none";
        }
    }

    /** Whether the legends sit in the strip above the plot rather than over it. */
    legendsOnTop(): boolean {
        return this.config.legend_layout?.position === "top";
    }

    /** Where `LegendWrapper` should draw this chart's legends. */
    getLegendPlacement(): LegendPlacement {
        return {
            onTop: this.legendsOnTop(),
            band: this.legendBandItems,
            setLayout: (change) => this.setLegendLayout(change),
            onBandChanged: () => this.updateLegendBand(),
        };
    }

    private legendLayoutListeners = new Set<() => void>();

    /**
     * Calls `listener` whenever the legends move above or over the plot, for legends drawn by a
     * chart's React code (`useChartLegend`), which read this with `useSyncExternalStore`.
     */
    subscribeLegendLayout = (listener: () => void) => {
        this.legendLayoutListeners.add(listener);
        return () => {
            this.legendLayoutListeners.delete(listener);
        };
    };

    /** Moves the legends above or over the plot, and saves that with the view. */
    @action setLegendLayout(change: LegendLayoutConfig) {
        this.config.legend_layout = { ...this.config.legend_layout, ...change };
        this.refreshLegends();
        for (const listener of this.legendLayoutListeners) listener();
    }

    /** Draws the chart's legends again. Charts with legends besides the color legend add theirs. */
    refreshLegends() {
        this.setColorLegend();
    }

    /** Shows the strip only while it holds legends. */
    private updateLegendBand() {
        const show = this.legendsOnTop() && this.legendBandItems.childElementCount > 0;
        this.legendBand.classList.toggle("active", show);
        // the strip's own buttons are drawn the first time it's shown
        if (show && !this.legendBandControlsRoot) {
            this.legendBandControlsRoot = createMdvPortal(
                createElement(LegendStripControls, { onFloat: () => this.setLegendLayout({ position: "overlay" }) }),
                this.legendBandControls,
                this,
            );
        }
    }

    /**
     * The plot fills what the strip leaves, so charts are resized when its height changes: legends
     * shown, hidden or minimised, or wrapping onto another row.
     */
    private watchLegendBand() {
        const win = this.__doc__.defaultView ?? window;
        if (typeof win.ResizeObserver === "undefined") return;
        let lastHeight = 0;
        let frame: number | null = null;
        const observer = new win.ResizeObserver(() => {
            // resizing the chart can change the strip again, so do it after the observer's callback
            if (frame !== null) return;
            frame = win.requestAnimationFrame(() => {
                frame = null;
                const height = this.legendBand.offsetHeight;
                if (height === lastHeight) return;
                lastHeight = height;
                this.setSize();
            });
        });
        observer.observe(this.legendBand);
        this.stopWatchingLegendBand = () => {
            observer.disconnect();
            if (frame !== null) win.cancelAnimationFrame(frame);
            frame = null;
        };
    }

    /**
     * adds (or removes) the color legend depending on the chart's
     * config color_legend.display value - assumes chart has a
     * get colorLegend method
     */
    setColorLegend() {
        const cl = this.config.color_legend;
        // remember where the legend floats before it's redrawn, possibly in the strip above the plot
        const floating = this.colorLegendWrapper.getFloatingPosition();
        if (floating && cl) {
            cl.pos = floating;
        }
        if (!cl?.display) {
            const userSize = this.colorLegendWrapper.getUserSize();
            if (this.legend && cl && userSize) {
                cl.size = userSize;
            }
            this.colorLegendWrapper.unmount();
            this.legend = undefined;
            return;
        }
        const spec = this.getColorLegendSpec();
        // Only categorical legends filter. Brushing a continuous legend was confusing
        // (in heat maps and dot plots it doesn't map to what the colours show), so it
        // is off for now, and a range filter saved in an older view isn't restored.
        const filterable = !!spec && this.isColorLegendFilterable() && spec.kind === "categorical";
        if (spec && filterable) {
            restoreColorLegendFilter(this, spec);
        }
        // What the legend's frame was drawn with. While that's unchanged, new contents (another
        // colour column, a filter, a scale option) are shown in place: redrawing it would remount
        // it, which blinks, loses its hover state, and happens on every step of a slider.
        const frameKey = spec
            ? [spec.kind, filterable, this.isColorLegendResizable(), cl.minimized === true, this.legendsOnTop()].join()
            : undefined;
        // (some charts take the legend's element out of the page themselves, which needs a redraw)
        if (spec && this.legend?.isConnected && frameKey === this.colorLegendFrameKey) {
            this.colorLegendWrapper.update(spec, colorLegendSummary(spec));
            return;
        }
        let size: [number, number] | undefined;
        if (this.legend) {
            size = this.colorLegendWrapper.getUserSize() ?? undefined;
            this.colorLegendWrapper.unmount();
        } else {
            size = isLegendSize(cl.size) ? cl.size : undefined;
        }
        this.colorLegendFrameKey = frameKey;
        if (!cl.pos) {
            const box = this._getContentDimensions();
            cl.pos = [box.left, box.top];
        }
        const ll = `${cl.pos[0]}px`;
        const lt = `${cl.pos[1]}px`;
        if (!spec) {
            console.warn("no color legend");
            // keep the user's resize for when a colour is chosen again
            if (size) {
                this.config.color_legend.size = size;
            }
            this.colorLegendWrapper.unmount();
            this.legend = undefined;
            return;
        }
        // reads the spec it's drawn with, which `update` replaces
        const ColorLegendWithInteractions = (props: LegendWrapperComponentProps<ColorLegendSpec>) =>
            createElement(ColorLegend, {
                ...props,
                ...(filterable && {
                    activeCategoricalValue: getActiveCategoricalColorLegendValue(this, props.spec),
                    onCategoricalItemClick: (value: string) =>
                        toggleCategoricalColorLegendFilter(this, props.spec, value),
                    activeContinuousRange: getActiveContinuousColorLegendRange(this, props.spec),
                    onContinuousRangeChange: (range: [number, number] | null) =>
                        setContinuousColorLegendFilter(this, props.spec, range),
                }),
            });
        this.colorLegendWrapper.render(spec, { left: ll, top: lt, size }, ColorLegendWithInteractions, {
            dragHandle: spec.kind === "categorical" ? ".legend-drag-handle" : ".legend-continuous-drag-handle",
            resizable: spec.kind === "categorical" || this.isColorLegendResizable(),
            summary: colorLegendSummary(spec),
            minimized: cl.minimized === true,
            onMinimizedChange: (minimized) => this.setColorLegendMinimized(minimized),
        });
        this.legend = this.colorLegendWrapper.getWrapperElement() ?? undefined;
    }

    /** Minimises or opens the color legend, and saves that with the view. */
    @action setColorLegendMinimized(minimized: boolean) {
        if (this.config.color_legend) this.config.color_legend.minimized = minimized;
        this.setColorLegend();
    }

    getColorFunction(column: FieldName, asArray?: boolean) {
        if (this.colorLegendFilter && this.colorLegendFilter.column !== column) {
            clearColorLegendFilter(this, false);
        }
        this.config.color_by = column;
        const conf = {
            asArray: asArray,
            overideValues: {
                colorLogScale: this.config.log_color_scale,
                fallbackOnZero: this.config.fallbackOnZero,
                hideMissing: this.config.hideMissing,
            },
        };
        this._addTrimmedColor(column, conf);

        const colorFunc = this.dataStore.getColorFunction(column, conf);

        if (!this.config.color_legend) {
            this.config.color_legend = {
                display: true,
            };
        }

        this.setColorLegend();
        return colorFunc;
    }

    /**Checks to see if the column is used in the chart
     * If so, the chart will be removed but no callbacks will be involved
     * @returns `true` if the chart has been removed
     */
    onColumnRemoved(column: FieldName) {
        let cols = this.config.param;
        let isDirty = false;
        if (typeof this.config.param === "string") {
            cols = [this.config.param];
        }
        for (const p of cols) {
            if (column === p) {
                isDirty = true;
                break;
            }
        }
        if (isDirty) {
            this.remove(false);
            return true;
        }
        if (this.colorByColumn) {
            if (this.config.color_by === column) {
                // not an explicit clear: leave any active query so it can recover if the link resolves again
                clearColorLegendFilter(this, false);
                this.config.color_by = undefined;
                this.colorByDefault?.();
            }
        }
        return false;
    }

    onDataAdded(_newSize: number) {
        this.onDataFiltered();
    }

    onDataHighlighted(_data: any) {}
    _tooltip?: HTMLDivElement;
    addToolTip() {
        this._tooltip = createEl(
            "div",
            {
                classes: ["ciview-tooltip"],
                stlyles: {
                    display: "none",
                    position: "absolute",
                },
            },
            this.__doc__.body,
        );
    }

    showToolTip(e: MouseEvent, msg: string) {
        if (!this._tooltip) this.addToolTip();
        if (!this._tooltip) throw "expected tooltip to be added by now";
        this._tooltip.innerHTML = msg;
        this._tooltip.style.display = "inline-block";
        this._tooltip.style.left = `${3 + e.clientX}px`;
        this._tooltip.style.top = `${3 + e.clientY}px`;
    }

    hideToolTip() {
        if (!this._tooltip) return;
        this._tooltip.style.display = "none";
    }

    /** Whether `remove()` has been called. */
    private removed = false;

    /**
     * Just removes the DOM elements, subclasses should do their own cleanup
     */
    remove(notify?: boolean) {
        this.removed = true;
        this.colorLegendWrapper.unmount();
        this.legend = undefined;
        destroyColorLegendFilter(this, notify);
        this.stopWatchingLegendBand?.();
        this.stopWatchingLegendBand = null;
        const controlsRoot = this.legendBandControlsRoot;
        this.legendBandControlsRoot = null;
        if (controlsRoot) queueMicrotask(() => controlsRoot.unmount());
        this.legendBand.remove();
        this.titleBar.remove();
        this.contentDiv.remove();
        this.dataStore.removeListener(this.config.id);
        if (this._tooltip) {
            this._tooltip.remove();
        }
        for (const d of this.dialogs) {
            d.close();
        }
        for (const disposer of this.reactionDisposers) {
            disposer();
        }
        this.menuTooltips.map((t) => t.destroy());
        this.menuTooltips = [];
        if (this._fullscreenChangeHandler) {
            this.__doc__.removeEventListener("fullscreenchange", this._fullscreenChangeHandler);
        }
        // dynamic props?
    }
    removeLayout?(): void;

    /**
     * Sets the params array in the config and redraws the chart.
     *
     * Note that if an active query is set, the first argument will have the concrete column names as strings,
     * as processed by `@loadColumnData`,
     * while the second argument will have the FieldSpecs objects, unprocessed by the decorator.
     */
    //@ts-expect-error - the decorator thinks it might not be setting an array value...
    @loadColumnData
    setParams(params: FieldSpecs) {
        //! now the config will just have string[] - we want to allow things that can understand to have other objects
        this.config.param = params;
        // if we keep liveParams around it could be useful when serialising the chart
        // although how can we be sure that the liveParams are up to date?
        // maybe as a rule, this method is the only way to set the params...
        this.drawChart();
    }
    /**
     * Re-run `colorByColumn` with the current active value, so that an active link (`RowsAsColsQuery`)
     * isn't replaced by the concrete column name it resolved to #297.
     */
    reapplyColorBy() {
        const { color_by } = this.config;
        //@ts-expect-error LegacyColorBy should be gone by here; colorByColumn is decorated to accept queries
        this.colorByColumn?.(this.activeQueries.activeValue("colorByColumn", color_by));
    }

    /** The panels a host may show beside the chart's settings; see `panelHost`. */
    panels(): ChartPanel[] {
        return [];
    }

    /**
     * Returns information about which controls to add to the settings dialog.
     * Subclasses should call this method and then add their own controls e.g.
     * ```
     * getSettings(){
     *     let settings = super.getSettings();
     *     return settings.concat([g({
     *       label:"A value"
     *       type:"slider",
     *       default_value:this.config.value,
     *       max:10,
     *       min:10,
     *       func:x=>{
     *           this.config.value=x;
     *           //update chart
     *       }
     *     })]);
     * }
     * ```
     *
     * wrapping controls with a call to @{link g} will perform type checking
     * todo- specifiy the link to `g` above properly/ document better
     * at the moment it has no other purpose - but it is possbile we may
     * use it for other housekeeping tasks in the future.
     * @returns an array of objects describing tweakable parameters
     */
    getSettings() {
        const settings = this.getGeneralSettings();
        const colorSettings = this.getColorSettingsFolder();
        if (colorSettings) settings.push(colorSettings);
        return settings;
    }

    /** Name, legend and parameter settings: everything `getSettings` returns but colour. */
    getGeneralSettings() {
        const c = this.config;
        const settings: GuiSpecs = [
            {
                type: "text",
                label: "Chart Name",
                current_value: c.title,
                func: (v) => {
                    this.setTitle(v);
                },
            },
            {
                type: "text",
                label: "Chart Legend",
                current_value: c.legend,
                func: (v) => {
                    c.legend = v;
                    this.legendIcon.setAttribute("aria-label", v);
                },
            },
        ];
        const paramsSettings = getParamsGuiSpec(this);
        if (paramsSettings) {
            settings.push(paramsSettings);
        }
        return settings;
    }

    /** The "Color Settings" folder, for charts whose `getColorOptions` allows colouring by a column. */
    getColorSettingsFolder() {
        const c = this.config;
        const colorOptions = this.getColorOptions();

        if (colorOptions.colorby) {
            //cannot color by unique (at the moment)
            const filter =
                colorOptions.colorby === "all"
                    ? ["int32", "text", "integer", "double", "text16", "multitext"]
                    : colorOptions.colorby;

            const colorSettings: GuiSpecs = [];
            const folder = g({
                type: "folder",
                label: "Color Settings",
                current_value: colorSettings,
            });

            // change this to use setting with type: "column" - so it should understand "filter" in a similar way
            colorSettings.push(
                g({
                    label: "Color By",
                    type: "column",
                    // use the active query (if any), not the concrete column name in the config #297
                    //@ts-expect-error LegacyColorBy should be gone by here
                    current_value: this.activeQueries.activeValue("colorByColumn", c.color_by),
                    columnType: filter,
                    func: (x) => {
                        if (x === "_none") {
                            clearColorLegendFilter(this, false);
                            this.activeQueries.clearActiveQuery("colorByColumn");
                            c.color_by = undefined;
                            this.colorByDefault?.();
                        } else {
                            //@ts -expect-error color_by will have been co-erced to string by here as of now, and colorByColumn expects that
                            c.color_by = x;
                            //@ts-expect-error color_by will have been co-erced to string by here as of now
                            this.colorByColumn?.(x);
                        }
                    },
                }),
            );
            if (colorOptions.color_overlay !== undefined) {
                colorSettings.push({
                    label: "Color Overlay",
                    type: "slider",
                    //@ts-expect -error default 0 probably ok here, but maybe review
                    current_value: c.color_overlay || 0,
                    // the colour function doesn't change, so it isn't rebuilt on every step;
                    // charts with an overlay read it from the config as they draw
                    func: (x) => {
                        c.color_overlay = x;
                    },
                });
            }
            colorSettings.push({
                label: "Show Color Legend",
                type: "check",

                current_value: c.color_legend ? c.color_legend.display : true,
                func: (x) => {
                    if (!c.color_by) {
                        return;
                    }
                    if (!c.color_legend) {
                        c.color_legend = { display: true };
                    }
                    c.color_legend.display = x;
                    this.setColorLegend();
                },
            });
            colorSettings.push({
                label: "SymLog Color Scale",
                type: "check",

                current_value: c.log_color_scale || false,
                func: (x) => {
                    c.log_color_scale = x;
                    if (c.color_by) {
                        this.reapplyColorBy();
                    }
                },
            });
            colorSettings.push({
                label: "Treat zero as missing",
                type: "check",

                current_value: c.fallbackOnZero || false,
                func: (x) => {
                    c.fallbackOnZero = x;
                    if (c.color_by) {
                        this.reapplyColorBy();
                    }
                },
            });
            colorSettings.push({
                label: "Hide missing values",
                type: "check",

                current_value: c.hideMissing || false,
                func: (x) => {
                    c.hideMissing = x;
                    if (c.color_by) {
                        this.reapplyColorBy();
                    }
                },
            });
            colorSettings.push({
                type: "radiobuttons",
                label: "Trim Color Scale to Percentile",
                current_value: c.trim_color_scale || "none",
                choices: [
                    ["No Trim", "none"],
                    ["0.001", "0.001"],
                    ["0.01", "0.01"],
                    ["0.05", "0.05"],
                ] as const,
                func: (v) => {
                    //@ts-expect-error we could type this, but it's a bit fussy
                    c.trim_color_scale = v;
                    if (c.color_by) {
                        this.reapplyColorBy();
                    }
                },
            });
            return folder;
        }
        return undefined;
    }

    unpinIcon?: HTMLElement;
    _addUnpinIcon() {
        this.unpinIcon = this.addMenuIcon("fas fa-thumbtack", "unpin chart");
        this.unpinIcon.addEventListener("click", () => {
            this.unpinIcon?.remove();
            this.unpinChart?.();
        });
    }
    settingsDialog?: BaseDialog;
    _openSettingsDialog(e: MouseEvent) {
        if (!this.settingsDialog) {
            // the dialog will set `this.settingsDialog = null` (and remove itself from this.dialogs) when it closes.
            this.settingsDialog = new SettingsDialogReactWrapper(this, [e.pageX, e.pageY]);
            this.dialogs.push(this.settingsDialog);
        }
    }
    isPinned = false;
    pinChart?(): void;
    unpinChart?(): void;
    getChartData?(): any;
    /**
     * @returns an array of `ContextMenuItems`
     */
    addToContextMenu?(): any;
    getContextMenu(_data?: any) {
        let menu: ContextMenuItem[] = [];
        if (this.getImage) {
            menu = menu.concat([
                {
                    text: "create svg image",
                    icon: "far fa-image",
                    func: () => this.downloadImage("svg"),
                },
                {
                    text: "create png image",
                    icon: "far fa-image",
                    func: () => this.downloadImage("png"),
                },
            ]);
        }
        if (this.pinChart && !this.isPinned) {
            menu.push({
                text: "pin chart",
                icon: "fas fa-thumbtack",
                func: () => {
                    this.pinChart?.();
                    this._addUnpinIcon();
                },
            });
        }

        if (this.getChartData) {
            menu.push({
                text: "download data",
                icon: "fas fa-download",
                func: () => this.downloadData(),
            });
        }
        if (this.addToContextMenu) {
            menu = menu.concat(this.addToContextMenu());
        }
        return menu;
    }

    /**
     * Returns the dom element that the chart is attached to
     */
    getDiv() {
        return this.div;
    }
    extra_legends?: any[];
    /**
     * Instructs the chart to use a different document. This is only required if you are
     * going to add the chart to a different browser window
     * @param doc - the document that the chart will use
     */
    changeBaseDocument(doc: Document) {
        //this needs to be reviewed for popout windows
        // - mouse events need to be on the right window ✅
        // - dialogs need to be on the right window ✅ / transferred
        // - fullscreen... some permutations of dialog behaviour / mouse events on deck are a bit odd
        //   ^^ that's not a changeBaseDocument() thing, it's a fullscreen thing...
        this.contextMenu.__doc__ = doc;
        this.menuTooltips.forEach((t) => {
            //for some reason the popout tooltip layer shows in the popout window
            //and needs closing
            setTimeout(() => t.hide(), 20);
        });
        action(() => (this.observable.container = doc.body))();
        this.__doc__ = doc;
        for (const d of this.dialogs) {
            // d.close();
            // how about changing the parent of the dialog?
            // like we do with fullscreen (make sure drag works after this)
            d.setParent(doc.body);
        }
        if (this.legend) {
            (this.legend as HTMLDivElement & { __doc__?: Document }).__doc__ = doc;
        }
        if (this._tooltip) {
            this._tooltip.remove();
            this.addToolTip();
        }
        if (this.extra_legends) {
            for (const l of this.extra_legends) {
                //@ts-expect-error extra_legends
                if (this[l]) {
                    //@ts-expect-error extra_legends
                    this[l].__doc__ = doc;
                }
            }
        }
    }

    /**
     * Only used by HistogramChart as of this writing.
     * Should probably be removed?
     * @deprecated
     */
    _setConfigValue(conf: T, value: keyof T, def: any) {
        if (conf[value] === undefined) {
            conf[value] = def;
        }
        return conf[value];
    }

    drawChart() {}

    /**
     * Returns a copy of the chart's config in serialized form
     * (todo central place for documentation describing this)
     * Note that e.g. `RowsAsColsQuery` objects can exist anywhere in the config object
     * and as long as they implement `toJSON()` correctly they shouldn't need explicit serialisation logic.
     * We rely on `ColumnQueryMapper` for intercepting values passed to JS methods.
     */
    getConfig() {
        if (this.legend) {
            const userSize = this.colorLegendWrapper.getUserSize();
            const pos = this.colorLegendWrapper.getFloatingPosition();
            this.config.color_legend = {
                ...this.config.color_legend,
                display: true,
                ...(pos && { pos }),
                ...(userSize && { size: userSize }),
            };
        }
        // there is a general issue with config.size/position when not using "absolute" layout
        // what would happen if we just remove it in that case???
        return this.activeQueries.serialiseChartConfig();
    }

    /**
     * Note: prefer `toJSON()` for serializing the chart config.
     * Returns a string representation of the chart's config, such that a simple call
     * a simple call to `JSON.stringify(chart)` will return the config.
     *
     * The type alias is hoped to allow for code involved in manipulating the config to be able
     * to know what it is dealing with.
     */
    toString(): SerialString<T> {
        return JSON.stringify(this.getConfig());
    }
    toJSON() {
        return this.getConfig().toJSON();
    }

    getColorOptions(): ColorOptions {
        return {};
    }

    /**
     * Sets the size of the graph. If no parameters are supplied
     * then the graph will be resized based on it container.
     * Subclasses should overide this, but call the super method
     * first which will calculate width and height of the content div
     * @param x - The new width
     * @param y The new height;
     */
    setSize(x?: number, y?: number) {
        //if supplied change the div dimensions
        if (x) {
            this.div.style.height = `${y}px`;
            this.div.style.width = `${x}px`;
        }
        //calculate width and height based on outer div
        this._setDimensions();
    }

    @action _setDimensions() {
        const rect = this.div.getBoundingClientRect();
        const y = Math.round(rect.height);
        const x = Math.round(rect.width);
        this.config.size = [x, y];
        const rect2 = this.contentDiv.getBoundingClientRect();
        this.height = Math.round(rect2.height);
        this.width = x;
    }

    getImage?(callback: (resp: any) => void, im_type: "png" | "svg"): void;
    /** The grids the chart can show besides one view (charts drawn as small multiples), as the toolbar offers them. */
    gridChoices?(): { name: string; value: string }[];
    /** Shows the grid a choice from `gridChoices` names, or one view for "none". */
    showGrid?(value: string): void;
    /**
     * Downloads an image of the chart
     * @param im_type - either svg or png
     */
    downloadImage(im_type: "svg" | "png") {
        const originalColor = this.contentDiv.style.color;
        this.contentDiv.style.color = "black";
        this.getImage?.((resp) => {
            const link = document.createElement("a");
            const name = this.config.title || "image";
            link.download = `${name}.${im_type}`;
            if (im_type === "svg") {
                link.href = `data:image/svg+xml,${encodeURIComponent(resp)}`;
            } else {
                let url = resp.toDataURL("image/png");
                url = url.replace(/^data:image\/png/, "data:application/octet-stream");
                link.href = url;
            }
            link.click();
            link.remove();
            this.contentDiv.style.color = originalColor;
        }, im_type);
    }

    downloadData() {
        const blob = this.getChartData?.();
        if (!blob) throw new Error("No data to download");
        const save = createEl(
            "a",
            {
                download: this.config.title,
                target: "_blank",
                href: window.URL.createObjectURL(blob),
            },
            this.__doc__.body,
        );
        save.click();
        save.remove();
    }

    setTitle(title: string) {
        this.title.textContent = title;
        // avoid issue with mobx autorun mutating this when reacting to config.title change
        if (this.config.title !== title) {
            this.config.title = title;
        }
    }

    getImageFromSVG(
        svg: any | SVGElement,
        callback: (canvas: HTMLCanvasElement, ctx: CanvasRenderingContext2D) => void,
        onError?: (error: unknown) => void,
    ) {
        const copy = svg.cloneNode(true);
        copyStylesInline(copy, svg);
        const canvas = document.createElement("canvas");
        //const bbox = svg.getBBox();
        copy.style.top = "0px";
        canvas.width = svg.width.baseVal.value;
        canvas.height = svg.height.baseVal.value;
        const ctx = canvas.getContext("2d");
        if (!ctx) throw "Could not get 2d context from canvas";
        ctx.clearRect(0, 0, canvas.width, canvas.height);
        const data = new XMLSerializer().serializeToString(copy);
        const DOMURL = window.URL || window.webkitURL || window;
        const img = new Image();
        const svgBlob = new Blob([data], {
            type: "image/svg+xml;charset=utf-8",
        });
        const url = DOMURL.createObjectURL(svgBlob);
        img.src = url;
        img.onload = () => {
            ctx.drawImage(img, 0, 0);
            callback(canvas, ctx);
        };
        img.onerror = (error) => {
            DOMURL.revokeObjectURL(url);
            if (onError) onError(error);
            else console.error("Could not draw the SVG as an image", error);
        };
    }
    /**
     * A dictionary of all the chart types
     */
    static types = chartTypes;
}

export function copyStylesInline(destinationNode: HTMLElement, sourceNode: HTMLElement): void {
    const containerElements = ["svg", "g"];
    for (let cd = 0; cd < destinationNode.childNodes.length; cd++) {
        const child = destinationNode.childNodes[cd] as HTMLElement;
        const sourceChild = sourceNode.childNodes[cd] as HTMLElement;

        if (!child || !sourceChild) continue;

        if (containerElements.includes(child.tagName.toLowerCase())) {
            copyStylesInline(child, sourceChild);
            continue;
        }

        const style = (sourceChild as any).currentStyle || window.getComputedStyle(sourceChild);

        if (!style) continue;

        for (let st = 0; st < style.length; st++) {
            const property = style[st];
            child.style.setProperty(property, style.getPropertyValue(property));
        }
    }
}

export default BaseChart;
