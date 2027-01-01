import { action, observable } from "mobx";

/**
 * Settings for this browser rather than for a project: stored in localStorage, so they
 * apply to every project opened here and are never saved with a project or view. They are
 * observable, so anything reading them in an `observer` updates when one changes. The Settings
 * dialog lists every setting in `browserSettings`, in the section its `section` names.
 *
 * Only choice settings exist so far; add other kinds alongside `defineChoiceSetting` when a
 * setting needs one.
 */

export type SettingChoice<T extends string> = { value: T; label: string };

/**
 * The Settings dialog section a setting is listed in: Preferences for how someone works, Data
 * quality for how data problems are shown, and Debug and diagnostics › Technical settings for
 * rendering, diagnostic and testing switches.
 */
export type SettingSection = "preferences" | "dataQuality" | "technical";

export type ChoiceSettingDefinition<T extends string> = {
    /** localStorage key. */
    key: string;
    label: string;
    description?: string;
    choices: readonly SettingChoice<T>[];
    defaultValue: T;
    /** A value stored by an older form of this setting, read when there is no current value. */
    legacy?: () => T | undefined;
    /** A feature preview: listed only while "Feature previews" is on, or while it is not at its default. */
    preview?: boolean;
    /** Where the Settings dialog lists it; Preferences unless given. */
    section?: SettingSection;
};

export type BrowserSetting<T extends string = string> = ChoiceSettingDefinition<T> & {
    get(): T;
    set(value: T): void;
    /** Whether a value has been chosen in this browser, rather than the default applying. */
    isChosen(): boolean;
};

function readStorage(key: string): string | null {
    try {
        return window.localStorage?.getItem(key) ?? null;
    } catch {
        return null;
    }
}

function writeStorage(key: string, value: string) {
    try {
        window.localStorage?.setItem(key, value);
    } catch (error) {
        console.warn(`Could not save browser setting '${key}'`, error);
    }
}

export function defineChoiceSetting<T extends string>(definition: ChoiceSettingDefinition<T>): BrowserSetting<T> {
    const isChoice = (value: string | null): value is T => definition.choices.some((choice) => choice.value === value);
    const stored = readStorage(definition.key);
    const box = observable.box<T>(isChoice(stored) ? stored : (definition.legacy?.() ?? definition.defaultValue));
    const chosen = observable.box(isChoice(stored));
    return {
        ...definition,
        get: () => box.get(),
        set: action((value: T) => {
            if (!isChoice(value)) return;
            box.set(value);
            chosen.set(true);
            writeStorage(definition.key, value);
        }),
        isChosen: () => chosen.get(),
    };
}

export type RenderBackend = "webgl" | "webgpu";

/** Which deck.gl backend SpatialData charts and scatter plots use when a chart does not choose one itself. */
export const renderBackendSetting = defineChoiceSetting<RenderBackend>({
    key: "mdv.settings.renderBackend",
    section: "technical",
    label: "Default rendering backend",
    description:
        "Used by SpatialData charts and scatter plots whose own Rendering backend setting (in the chart's debug dialog) is left " +
        "at the default. Where WebGPU is unavailable or fails, those charts use WebGL. On " +
        "WebGPU, image contrast and brightness are not yet supported. ?webgpu or ?webgpu=0 " +
        "in the URL overrides this for one page load.",
    choices: [
        { value: "webgpu", label: "WebGPU" },
        { value: "webgl", label: "WebGL" },
    ],
    defaultValue: "webgpu",
    // the dev flag this setting replaced
    legacy: () => (readStorage("MDV_WEBGPU") === "1" ? "webgpu" : undefined),
});

/**
 * Where large datasets' range and polygon filters, and the list of rows passing all filters, are
 * worked out; see `src/datastore/gpuRangeFilter.ts`. Without WebGPU, the workers are used either way.
 */
export const gpuFilteringSetting = defineChoiceSetting<"gpu" | "workers">({
    key: "mdv.settings.gpuFiltering",
    section: "technical",
    label: "Filtering",
    description:
        "Where range and polygon filters, and the rows passing all filters, are worked out for large datasets " +
        "(small ones are filtered directly). The GPU is much faster for polygons and large datasets; rows lying " +
        "exactly on a polygon's edge may occasionally be decided differently. Where WebGPU is unavailable, " +
        "background workers are used. Applies to the next filter change.",
    choices: [
        { value: "gpu", label: "GPU (WebGPU)" },
        { value: "workers", label: "Background workers" },
    ],
    defaultValue: "gpu",
});

/** Diagnostics for WebGPU validation errors; see `src/react/spatialdata/webgpu_trace.ts`. */
export const webgpuTraceSetting = defineChoiceSetting<"off" | "on">({
    key: "mdv.settings.webgpuTrace",
    section: "technical",
    label: "WebGPU call tracing",
    description:
        "For diagnosing WebGPU errors: records recent command encoder calls, reports passes " +
        "left open when an encoder is finished, and adds both to a chart's Copy details. " +
        "Slows rendering a little. Takes effect when the page is reloaded.",
    choices: [
        { value: "off", label: "Off" },
        { value: "on", label: "On (after reload)" },
    ],
    defaultValue: "off",
});

/** Whether the Add Chart dialog offers chart types marked `legacy` in their `BaseChart.types` entry. */
export const legacyChartsSetting = defineChoiceSetting<"hide" | "show">({
    key: "mdv.settings.legacyCharts",
    label: "Legacy charts",
    section: "technical",
    description:
        "For testing the older chart types: show chart types that have been superseded (such as the classic " +
        "scatter plots) in the Add Chart dialog. Existing charts of those types are unaffected.",
    choices: [
        { value: "hide", label: "Hide" },
        { value: "show", label: "Show" },
    ],
    defaultValue: "hide",
});

/**
 * Whether features still taking shape are offered: chart types marked `preview` in their `BaseChart.types`
 * entry, and settings marked `preview` here.
 */
export const featurePreviewsSetting = defineChoiceSetting<"hide" | "show">({
    key: "mdv.settings.featurePreviews",
    label: "Feature previews",
    description:
        "Offer features that are still taking shape, marked Preview where they appear. Their behaviour " +
        "and saved settings may change. Existing charts of a preview type load either way.",
    choices: [
        { value: "hide", label: "Hide" },
        { value: "show", label: "Show" },
    ],
    defaultValue: "hide",
});

export const showFeaturePreviews = () => featurePreviewsSetting.get() === "show";

/** Whether projects open in the workspace preview instead of the panes; see `src/react/workspace/`. */
export const workspacePreviewSetting = defineChoiceSetting<"off" | "on">({
    key: "mdv.settings.workspacePreview",
    label: "Workspace preview",
    preview: true,
    description:
        "Show the first one-view workspace prototype with real project charts. This is an in-memory preview; " +
        "changes are not saved, and switching it on or off takes effect after reloading the project.",
    choices: [
        { value: "off", label: "Off" },
        { value: "on", label: "On (after reload)" },
    ],
    defaultValue: "off",
});

/**
 * Developer switch: whether the workspace preview builds its charts itself (`RegistryRuntime`)
 * instead of hosting those `ChartManager` builds in panes. Views it saves go to `views_v2.json` (ADR 0028).
 */
export const workspaceRuntimeSetting = defineChoiceSetting<"panes" | "workspace">({
    key: "mdv.settings.workspaceRuntime",
    label: "Workspace runtime",
    preview: true,
    description:
        "For developers: with the Workspace preview on, build the view's charts in the workspace itself " +
        "rather than in the old panes. Views saved here are kept in the workspace's own format. Takes effect after reloading the project.",
    choices: [
        { value: "panes", label: "Panes" },
        { value: "workspace", label: "Workspace (after reload)" },
    ],
    defaultValue: "panes",
});

/** Whether charts of a `legacy` type are loaded as their current equivalent; see `src/charts/legacyCharts.ts`. */
export const convertLegacyChartsSetting = defineChoiceSetting<"off" | "on">({
    key: "mdv.settings.convertLegacyCharts",
    label: "Convert legacy charts",
    description:
        "Load charts of a superseded type (such as the classic scatter plots) as their current equivalent; " +
        "turning this on also converts the charts already open. The conversion is saved if the view is saved, " +
        "and turning this off does not undo it. Charts with no equivalent, " +
        "or that the equivalent could not show faithfully, are left as they are.",
    choices: [
        { value: "off", label: "Off" },
        { value: "on", label: "On" },
    ],
    defaultValue: "off",
});

/**
 * What a plain drag does on the charts with a selection toolbar (scatter plots, SpatialData): the
 * tool a chart starts with. Either way, ⌘-drag (Ctrl-drag off a Mac) or a right-button drag moves
 * the view, and the toolbar's drawing tools draw. Offered in a chart the first time a plain drag
 * moves its view (see `ViewGestureHint`).
 */
export const chartDragSetting = defineChoiceSetting<"view" | "select">({
    key: "mdv.settings.chartDrag",
    label: "Dragging on charts",
    description:
        "What a plain drag does on scatter plots and spatial charts, until another tool is chosen " +
        "in the chart's toolbar. Either way, ⌘-drag (Ctrl-drag off a Mac) or a right-button drag " +
        "moves the view, and a click on empty space clears a selection.",
    choices: [
        { value: "view", label: "Move the view" },
        { value: "select", label: "Draw a selection" },
    ],
    defaultValue: "view",
});

/**
 * Whether the SpatialData layer dialog notes how a layer's element is stored (no pyramid,
 * oversized chunks, no length unit). Either way they are listed in Settings › Data › Data quality, and
 * never light a chart's menu pip; see `data_quality.ts`.
 */
export const dataQualityNotesSetting = defineChoiceSetting<"compact" | "hidden">({
    key: "mdv.settings.dataQualityNotes",
    section: "dataQuality",
    label: "Data quality notes in layer dialog",
    description:
        "Whether a SpatialData layer's properties note how its element is stored, when that makes it " +
        "slow or leaves its scale unknown: as one collapsed line, or not at all. Settings › Data › " +
        "Data quality lists them for every store either way.",
    choices: [
        { value: "compact", label: "One collapsed line" },
        { value: "hidden", label: "Hidden" },
    ],
    defaultValue: "compact",
});

/** Every browser setting, in the order the Settings dialog lists them. */
export const browserSettings: readonly BrowserSetting[] = [
    chartDragSetting,
    convertLegacyChartsSetting,
    featurePreviewsSetting,
    workspacePreviewSetting,
    workspaceRuntimeSetting,
    dataQualityNotesSetting,
    renderBackendSetting,
    gpuFilteringSetting,
    webgpuTraceSetting,
    legacyChartsSetting,
];

/** A setting is listed unless it is a preview, previews are hidden, and it is at its default (so it can always be turned back). */
export const isSettingListed = (setting: BrowserSetting) =>
    !setting.preview || showFeaturePreviews() || setting.get() !== setting.defaultValue;

/** The Settings dialog section a setting is listed in. */
export const settingSection = (setting: BrowserSetting): SettingSection => setting.section ?? "preferences";
