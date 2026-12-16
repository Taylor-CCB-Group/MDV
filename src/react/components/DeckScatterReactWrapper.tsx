import type { OrbitViewState } from "deck.gl";
import { action, makeObservable, observable, reaction, runInAction } from "mobx";
import { observer } from "mobx-react-lite";
import getAxisGuiSpec from "@/charts/dialogs/utils/AxisSettingsGui";
import type DataStore from "@/datastore/DataStore";
import type { FieldSpecs } from "@/lib/columnTypeHelpers";
import { g } from "@/lib/utils";
import type { DeckBackend } from "@/react/spatialdata/deck_backend";
import type { ColumnChangeEvent } from "../../charts/BaseChart";
import BaseChart, { copyStylesInline } from "../../charts/BaseChart";
import type { ColumnName } from "../../charts/charts";
import { serialisableZoom } from "../axisScaling";
import {
    colorFieldsLegendSpec,
    getColorFieldsSettingsFolder,
    migrateColorBy,
    onColorFieldRemoved,
    onColorFieldsDataChanged,
    setUpColorFields,
    withLegacyColorBy,
} from "../colorFields";
import { type AxisScales, type OrbitSelectionView, validAxisScales } from "../orbitView";
import {
    type ScatterPlotConfig,
    type ScatterPlotConfig2D,
    type ScatterPlotConfig3D,
    scatterAxisDefaults,
    scatterDefaults,
} from "../scatter_state";
import { BaseReactChart } from "./BaseReactChart";
import { colorGridSplit } from "./colorGridUtils";
import DeckScatterComponent from "./DeckScatterComponent";
import { isDensityGridShown } from "./densityGridUtils";
import { getCrosshairSetting } from "./pointerCrosshair";
import { getScatterGridSettingsFolder, scatterGridChoices, setScatterGrid } from "./scatterGridSettings";
import { getRenderBackendSettings, getSharedScatterSettings } from "./sharedScatterSettings";

const MainChart = observer(() => {
    return <DeckScatterComponent />;
});

export type DeckScatterConfig = (ScatterPlotConfig2D | ScatterPlotConfig3D) & {
    /** null (or absent) follows the browser's default (see `deck_backend.ts`). */
    render_backend?: DeckBackend | null;
    /** The columns the points are coloured by (see `colorFields.ts`); `color_by` is migrated to this. */
    color_fields: FieldSpecs;
};
export type DeckScatterConfigWithRegion = DeckScatterConfig & { region?: string };
export const DECK_CONTOUR_SCATTER_TYPE = "DeckContourScatter";
const deckContourScatterTypes = new Set([DECK_CONTOUR_SCATTER_TYPE, "DeckDensity"]);

/** The "None" choice of a column dropdown, as the classic scatter plot spells it. */
const NO_COLUMN = "__none__";

const defaultViewState = {
    viewState: {
        target: [0, 0, 0],
        zoom: 0,
        /** not expected to be user-tweakable as of this writing */
        minZoom: -50,
    },
};

function shouldMigrateLegacyContourParameter(originalConfig: DeckScatterConfig) {
    if (originalConfig.dimension === "3d") return false;
    if (!deckContourScatterTypes.has(originalConfig.type)) return false;
    return "category1" in originalConfig || "category2" in originalConfig;
}

function adaptConfig(originalConfig: DeckScatterConfig) {
    // there is probably a less confusing way of writing this...
    //! originalConfig.dimension may be undefined, which lead to a bug with axis settings & broken charts
    // so if it is explicitly "3d", we have no axis settings, otherwise it will be "2d" | undefined
    const defaults = originalConfig.dimension !== "3d" ? { axis: scatterAxisDefaults } : {};
    const config = migrateColorBy({ ...scatterDefaults, ...defaults, ...defaultViewState, ...originalConfig });
    // shown unless turned off, as when BaseChart first coloured a chart by `color_by`
    config.color_legend = config.color_legend ?? { display: true };
    // Must exist before the config is made observable for later changes to be observed, and
    // survive initialiseChartConfig's JSON copy, so null rather than undefined.
    config.render_backend = config.render_backend ?? null;
    // same for the background filter, which is replaced as a whole by its settings
    config.background_filter = config.background_filter ?? null;
    // and the grid, which its toggle sets and clears
    config.grid = config.grid ?? null;
    // and the crosshair, which is on unless turned off
    config.crosshair = config.crosshair ?? null;
    config.grey_other_categories = config.grey_other_categories ?? null;
    config.grid_layout = config.grid_layout ?? null;
    // charts saved before this setting kept both axes at one scale
    if (config.dimension !== "3d") config.axis_scaling = config.axis_scaling ?? "equal";
    else {
        // must exist before the config is made observable; charts saved before these were Z up and unscaled
        config.orbit_axis = config.orbit_axis ?? "Z";
        config.axis_scales = validAxisScales(config.axis_scales);
    }
    const legacyContourParameter = originalConfig.param?.[2];
    if (
        !config.contourParameter &&
        shouldMigrateLegacyContourParameter(originalConfig) &&
        legacyContourParameter &&
        !Array.isArray(legacyContourParameter)
    ) {
        config.contourParameter = legacyContourParameter;
    }
    return config;
}

const RendererStatus = observer(({ chart }: { chart: DeckScatterReact }) => {
    const { activeBackend, backendFallbackReason } = chart;
    const label =
        activeBackend === "webgpu"
            ? "WebGPU"
            : activeBackend === null
              ? "not chosen yet"
              : backendFallbackReason
                ? `WebGL (WebGPU unavailable: ${backendFallbackReason})`
                : "WebGL";
    return <p className="text-sm">Renderer: {label}</p>;
});

export class DeckScatterReact extends BaseReactChart<DeckScatterConfig> {
    /** set to true when this is the source of a viewState change etc to prevent circular update */
    ignoreStateUpdate = false;
    pendingRecenter = false;
    /**
     * A grid was turned on since the chart was made, so it fits its cells when it first shows
     * (see `DeckScatterGridComponent`). A grid restored with a view keeps its view.
     */
    fitGridOnShow = false;
    constructor(dataStore: DataStore, div: HTMLDivElement, originalConfig: DeckScatterConfig) {
        const config = adaptConfig(originalConfig);
        super(dataStore, div, config, MainChart);
        if (!originalConfig.viewState) this.pendingRecenter = true;
        this.reactionDisposers.push(
            reaction(
                () => isDensityGridShown(this.config) || colorGridSplit(this.config) !== null,
                (shown) => {
                    if (shown) this.fitGridOnShow = true;
                },
            ),
        );
        setUpColorFields(this);
        makeObservable(this, {
            pendingRecenter: observable,
            activeBackend: observable,
            backendFallbackReason: observable,
            setActiveBackend: action,
        });
    }
    /** Set by the component in 3D: the camera a selection drawn now would be drawn with. */
    getOrbitSelectionView?: () => OrbitSelectionView | null;
    /** Set by the component: draws the deck canvas again and returns it, for exporting an image. */
    getPlotCanvas?: () => HTMLCanvasElement | null;
    /**
     * The plot is a raster image in both formats; only the axes are vector in an SVG. Vectorising the
     * points (and the density layers, which are drawn on the GPU) would be a larger piece of work.
     */
    getImage(callback: (resp: any) => void, type: "png" | "svg") {
        const plot = this.getPlotCanvas?.();
        if (!plot) {
            console.warn("No plot canvas to export");
            return;
        }
        const axes = this.contentDiv.querySelector<SVGSVGElement>("svg[data-scatter-axes]");
        const base = this.contentDiv.getBoundingClientRect();
        const plotRect = plot.getBoundingClientRect();
        const offsetX = plotRect.left - base.left;
        const offsetY = plotRect.top - base.top;
        // the x axis label can extend below the SVG it is drawn in
        const labelRoom = axes ? 20 : 0;
        const width = Math.round(base.width);
        const height = Math.round(base.height) + labelRoom;
        // the panel colour behind the chart, which the canvas itself leaves transparent
        const background = getComputedStyle(this.contentDiv).backgroundColor;

        if (type === "svg") {
            let axesMarkup = "";
            if (axes) {
                const copy = axes.cloneNode(true) as SVGSVGElement;
                copyStylesInline(copy as unknown as HTMLElement, axes as unknown as HTMLElement);
                copy.setAttribute("height", `${height}`);
                copy.setAttribute("viewBox", `0 0 ${width} ${height}`);
                axesMarkup = new XMLSerializer().serializeToString(copy);
            }
            callback(
                `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">` +
                    `<rect width="${width}" height="${height}" fill="${background}"/>` +
                    `<image x="${offsetX}" y="${offsetY}" width="${plotRect.width}" height="${plotRect.height}" xlink:href="${plot.toDataURL("image/png")}"/>` +
                    axesMarkup +
                    "</svg>",
            );
            window.mdv.chartManager.createInfoAlert(
                "In this SVG the points and density are an embedded image; only the axes are vector.",
                { duration: 6000 },
            );
            return;
        }

        const pixelRatio = plotRect.width > 0 ? plot.width / plotRect.width : 1;
        const out = document.createElement("canvas");
        out.width = Math.round(width * pixelRatio);
        out.height = Math.round(height * pixelRatio);
        const ctx = out.getContext("2d");
        if (!ctx) throw new Error("Could not get 2d context from canvas");
        ctx.fillStyle = background;
        ctx.fillRect(0, 0, out.width, out.height);
        ctx.drawImage(plot, offsetX * pixelRatio, offsetY * pixelRatio, plot.width, plot.height);
        if (!axes) {
            callback(out);
            return;
        }
        // rasterised from the live element, which is what carries the computed styles, so it is
        // made taller for the moment to keep the label
        const originalHeight = axes.getAttribute("height");
        const originalViewBox = axes.getAttribute("viewBox");
        axes.setAttribute("height", `${height}`);
        axes.setAttribute("viewBox", `0 0 ${width} ${height}`);
        const restore = () => {
            if (originalHeight === null) axes.removeAttribute("height");
            else axes.setAttribute("height", originalHeight);
            if (originalViewBox === null) axes.removeAttribute("viewBox");
            else axes.setAttribute("viewBox", originalViewBox);
        };
        try {
            this.getImageFromSVG(
                axes,
                (axesCanvas) => {
                    restore();
                    ctx.drawImage(axesCanvas, 0, 0, out.width, out.height);
                    callback(out);
                },
                (error) => {
                    restore();
                    console.error("Could not draw the axes for the image", error);
                    callback(out);
                },
            );
        } catch (error) {
            restore();
            throw error;
        }
    }

    /** The backend the canvas is drawing with, after any fallback to WebGL; null until the device is chosen. */
    activeBackend: DeckBackend | null = null;
    /** Why WebGPU was requested but not used, when it wasn't. */
    backendFallbackReason: string | null = null;
    setActiveBackend(backend: DeckBackend | null, fallbackReason?: string) {
        this.activeBackend = backend;
        this.backendFallbackReason = fallbackReason ?? null;
    }
    getDebugPanel() {
        return <RendererStatus chart={this} />;
    }
    getDebugSettings() {
        return getRenderBackendSettings(this.config);
    }
    getColorLegendSpec() {
        return colorFieldsLegendSpec(this);
    }

    onDataChanged(data: ColumnChangeEvent) {
        super.onDataChanged(data);
        onColorFieldsDataChanged(this, data.columns);
    }

    onColumnRemoved(column: ColumnName) {
        onColorFieldRemoved(this, column);
        return super.onColumnRemoved(column);
    }

    /** BaseChart's settings, with the colour settings for `color_fields` in place of its own. */
    getBaseSettings() {
        return [...this.getGeneralSettings(), getColorFieldsSettingsFolder(this.config, this.dataStore)];
    }

    getConfig() {
        const c = super.getConfig() as DeckScatterConfig;
        // if we serialize the viewState, we get copies of things like `transition` properties
        // that don't de-serialize properly, so we explicity extract the properties we want
        const viewState = {
            target: c.viewState.target,
            ...serialisableZoom(c.viewState, c.dimension === "2d" ? (c.axis_scaling ?? "equal") : "equal"),
        };
        if (c.dimension === "3d") {
            const v = c.viewState;
            const orbitSerialized = viewState as OrbitViewState;
            orbitSerialized.rotationOrbit = v.rotationOrbit;
            orbitSerialized.rotationX = v.rotationX;
        }
        // null only exists to keep the key observable; leave it out of saved views
        const render_backend = c.render_backend ?? undefined;
        const background_filter = c.background_filter ?? undefined;
        const grid = c.grid ?? undefined;
        const crosshair = c.crosshair ?? undefined;
        const grey_other_categories = c.grey_other_categories ?? undefined;
        return withLegacyColorBy({
            ...c,
            viewState,
            render_backend,
            background_filter,
            grid,
            crosshair,
            grey_other_categories,
        });
    }

    gridChoices() {
        return this.config.dimension === "3d" ? [] : scatterGridChoices(this.config, this.dataStore);
    }

    showGrid(value: string) {
        runInAction(() => setScatterGrid(this.config, value));
    }

    /** Which way is up, and how much to stretch each axis (as the classic 3D scatter could). */
    get3DSettings(c: ScatterPlotConfig3D) {
        const axisNames = ["X", "Y", "Z"];
        return [
            g({
                type: "radiobuttons",
                label: "Up axis",
                choices: [
                    ["Y", "Y"],
                    ["Z", "Z"],
                ],
                current_value: c.orbit_axis ?? "Z",
                func: (value) => {
                    c.orbit_axis = value === "Y" ? "Y" : "Z";
                    // the current view was turned for the other axis
                    this.pendingRecenter = true;
                },
            }),
            ...axisNames.map((name, i) =>
                g({
                    type: "slider",
                    label: `${name} Axis Scale`,
                    min: 0.5,
                    max: 3,
                    continuous: true,
                    current_value: validAxisScales(c.axis_scales)[i],
                    func: (value) => {
                        const scales = [...validAxisScales(c.axis_scales)] as AxisScales;
                        scales[i] = value;
                        c.axis_scales = scales;
                    },
                }),
            ),
        ];
    }

    /** Choose a column and the categories of it to keep; other rows are hidden from this chart only. */
    getBackgroundFilterSettings() {
        const c = this.config;
        const textColumns = this.dataStore.getColumnList("string");
        return [
            g({
                type: "dropdown",
                label: "Background Filter Column",
                current_value: c.background_filter?.column ?? NO_COLUMN,
                values: [[...textColumns, { name: "None", field: NO_COLUMN }], "name", "field"],
                func: (column) => {
                    c.background_filter = column === NO_COLUMN ? null : { column, category: [] };
                },
            }),
            g({
                type: "category_selection",
                label: "Background Filter Categories",
                current_value: [],
                sourceColumn: () => c.background_filter?.column ?? undefined,
                getCurrentValue: () => [c.background_filter?.category ?? []].flat(),
                func: (category: string[]) => {
                    const column = c.background_filter?.column;
                    if (column) c.background_filter = { column, category };
                },
            }),
        ];
    }

    getSettings() {
        const c = this.config;
        const settings = this.getBaseSettings();

        if (c.dimension === "2d") {
            const axisSettings = getAxisGuiSpec(c);
            settings.push(axisSettings);
            settings.push(
                g({
                    type: "radiobuttons",
                    label: "Axis scaling",
                    choices: [
                        ["Equal (same scale on both axes)", "equal"],
                        ["Fit (each axis to the chart)", "fit"],
                    ],
                    current_value: c.axis_scaling ?? "equal",
                    func: (value) => {
                        //@ts-expect-error value is a string, but we have a narrow "equal" | "fit" type
                        c.axis_scaling = value;
                        // the current view is for the other scaling
                        this.pendingRecenter = true;
                    },
                }),
            );
            settings.push(getCrosshairSetting(c));
            settings.push(getScatterGridSettingsFolder(c, this.dataStore, () => this.contentDiv));
        } else {
            settings.push(...this.get3DSettings(c));
        }
        return settings.concat([
            ...this.getBackgroundFilterSettings(),
            ...getSharedScatterSettings(c, {
                chart: this,
                includeDensitySettings: deckContourScatterTypes.has(c.type),
                includePointShape: true,
            }),
            g({
                type: "button",
                label: "Center Plot",
                current_value: null,
                func: () => {
                    // what should we do to trigger a re-center?
                    // we also want some logic so that this will happen when a new chart is loaded
                    // we don't really want it to be a serialized property... so we have observable state
                    // that isn't in the config, but is in the chart.
                    this.pendingRecenter = true;
                },
            }),
        ]);
    }
}

BaseChart.types["DeckScatter"] = {
    name: "2D Scatter Plot (new)",
    class: DeckScatterReact,
    allow_user_add: false,
    params: [
        {
            type: "number",
            name: "x axis",
        },
        {
            type: "number",
            name: "y axis",
        },
        // {
        //     type: "_multi_column:number",
        //     name: "density fields"
        // }
    ],
};
BaseChart.types["DeckDensity"] = {
    name: "Scatter Plot + Density",
    class: DeckScatterReact,
    allow_user_add: false,
    params: [
        {
            type: "number",
            name: "x axis",
        },
        {
            type: "number",
            name: "y axis",
        },
    ],
};
// The 2D scatter plot offered in the Add Chart dialog; density is an option that is off by default.
BaseChart.types[DECK_CONTOUR_SCATTER_TYPE] = {
    ...BaseChart.types["DeckDensity"],
    name: "2D Scatter Plot",
    allow_user_add: true,
    init: (config: ScatterPlotConfig) => {
        // new charts show columns with very different ranges properly; see `AxisScaling`
        config.axis_scaling = "fit";
    },
};
// The 3D scatter plot offered in the Add Chart dialog; saved classic 3D scatters load as this
// (`wgl_3d_scatter_plot`, see `legacyCharts.ts`).
BaseChart.types["DeckScatter3D"] = {
    name: "3D Scatter Plot",
    class: DeckScatterReact,
    params: [
        {
            type: "number",
            name: "x axis",
        },
        {
            type: "number",
            name: "y axis",
        },
        {
            type: "number",
            name: "z axis",
        },
        // todo 3d density with isosurface rendering...
    ],
    init: (config: ScatterPlotConfig) => {
        config.dimension = "3d";
        // y up, as the classic 3D scatter had it
        (config as ScatterPlotConfig3D).orbit_axis = "Y";
    },
};
BaseChart.types["wgl_scatter_plot_dev"] = {
    name: "2D Scatter Plot (no density)",
    class: DeckScatterReact,
    legacy: true,
    params: [
        {
            type: "number",
            name: "x axis",
        },
        {
            type: "number",
            name: "y axis",
        },
    ],
};
// an older name for `DeckScatter3D`, which saved charts of this type load as
BaseChart.types["wgl_3d_scatter_plot_dev"] = {
    name: "3D Scatter Plot (Deck)",
    class: DeckScatterReact,
    allow_user_add: false,
    legacy: true,
    params: [
        {
            type: "number",
            name: "x axis",
        },
        {
            type: "number",
            name: "y axis",
        },
        {
            type: "number",
            name: "z axis",
        },
    ],
    init: (config: ScatterPlotConfig) => {
        //! charts loaded from other configs may not have a dimension set
        // and won't pass through the init function
        config.dimension = "3d";
    },
};

export type VivMdvReactType = typeof DeckScatterReact;
// we rely on the side-effect of this import to register the chart type
///- will register otherwise, but this tricks HMR into working...
export default 42;
