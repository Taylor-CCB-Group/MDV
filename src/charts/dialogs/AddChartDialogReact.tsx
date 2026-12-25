import {
    Button,
    Dialog,
    DialogActions,
    DialogContent,
    DialogTitle,
    Divider,
    IconButton,
    Paper,
    Typography,
} from "@mui/material";
import Autocomplete from "@mui/material/Autocomplete";
import Grid from "@mui/material/Grid2";
import TextField from "@mui/material/TextField";
import { action, observable, reaction, toJS } from "mobx";
import { observer } from "mobx-react-lite";
import { useCallback, useEffect, useMemo, useState } from "react";
import JsonView from "react18-json-view";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import {
    columnMatchesType,
    type FieldSpec,
    type FieldSpecs,
    flattenFields,
    isMultiColumn,
} from "@/lib/columnTypeHelpers";
import type { Param } from "@/lib/columnTypeHelpers.js";
import { g, isArray } from "@/lib/utils.js";
import ColumnSelectionComponent from "@/react/components/ColumnSelectionComponent.js";
import { AbstractComponent } from "@/react/components/SettingsDialogComponent.js";
import { DataStoreContext, useDataStore } from "@/react/context.js";
import { createMdvPortal } from "@/react/react_utils";
import type DataStore from "../../datastore/DataStore.js";
import { BaseDialog } from "../../utilities/Dialog.js";
import BaseChart from "../BaseChart";
import { serialiseConfig } from "../chartConfigUtils.js";
import type { ExtraControl, GuiSpec, GuiValueTypes } from "../charts.js";
import "react18-json-view/src/style.css";
// If dark mode is needed, import `dark.css`.
import "react18-json-view/src/dark.css";
import "../../utilities/css/JsonDialogStyles.css";
import { Close as CloseIcon } from "@mui/icons-material";
import { ErrorBoundary } from "react-error-boundary";
import { preloadLazyChartTypesForPicker } from "@/charts/lazyChartRegistrations";
import { isLegacyChartType } from "@/charts/legacyCharts";
import { legacyChartsSetting, showFeaturePreviews } from "@/lib/browserSettings";
import { PreviewChip } from "@/react/components/BrowserSettingsSection";
import ErrorComponentReactWrapper from "@/react/components/ErrorComponentReactWrapper.js";

// Draft chart config: param slots are FieldSpec / FieldSpecs until we emit a flat `param` for ChartManager.

type AddChartParamSlot = FieldSpec | FieldSpecs;
type AddChartParamSlots = Array<AddChartParamSlot | undefined>;

type ChartConfig = {
    title: string;
    legend: string;
    param: AddChartParamSlots;
    type: string;
    extra: Record<string, unknown>;
    _updated: Date;
};

function getSingleParamSlot(slot: AddChartParamSlot | undefined): FieldSpec | undefined {
    if (slot === undefined) return undefined;
    return isArray(slot) ? slot[0] : slot;
}

function getMultiParamSlot(slot: AddChartParamSlot | undefined): FieldSpecs | undefined {
    if (slot === undefined) return undefined;
    return isArray(slot) ? slot : [slot];
}

function normaliseParamSlot(slot: AddChartParamSlot | undefined, multiple: boolean): AddChartParamSlot | undefined {
    return multiple ? getMultiParamSlot(slot) : getSingleParamSlot(slot);
}

function buildChartPropsFromDialogState(
    draft: ChartConfig,
    liveSlots: AddChartParamSlots,
    dataStore: DataStore,
    chartType: (typeof BaseChart.types)[string] | undefined,
): { chartProps: Record<string, unknown>; extra: Record<string, unknown> } {
    const { extra, _updated, ...props } = draft;
    const mergedExtra = { ...extra };
    for (const c of chartType?.extra_controls?.(dataStore) ?? []) {
        if (!(c.name in mergedExtra) && c.defaultVal !== undefined) mergedExtra[c.name] = c.defaultVal;
    }
    const flatParam = chartType?.params?.length
        ? chartType.params.flatMap((p, i) => {
              const slot = liveSlots[i];
              if (slot === undefined) return [];
              const n = normaliseParamSlot(slot, isMultiColumn(p.type));
              if (n === undefined) return [];
              return isArray(n) ? n : [n];
          })
        : [];
    const chartProps: Record<string, unknown> = { ...props, param: flatParam };
    Object.assign(chartProps, mergedExtra);
    const typeKey = Object.entries(BaseChart.types).find(([, t]) => t.name === draft.type)?.[0];
    if (typeKey !== undefined) chartProps.type = typeKey;
    return { chartProps, extra: mergedExtra };
}

function slotMatchesParamType(
    slot: AddChartParamSlot | undefined,
    type: Param | Param[],
    dataStore: DataStore,
): boolean {
    const normalisedSlot = normaliseParamSlot(slot, isMultiColumn(type));
    if (normalisedSlot === undefined) return false;

    const fieldNames = flattenFields(normalisedSlot);
    if (fieldNames.length === 0) {
        return isArray(normalisedSlot);
    }

    return fieldNames.every((fieldName) => {
        const column = dataStore.columnIndex[fieldName];
        return column ? columnMatchesType(column, type) : false;
    });
}

function getDefaultParamSlot(type: Param | Param[], dataStore: DataStore): AddChartParamSlot | undefined {
    const matchingColumn = dataStore.columns.find((column) => columnMatchesType(column, type));
    if (!matchingColumn) {
        return isMultiColumn(type) ? [] : undefined;
    }

    return isMultiColumn(type) ? [matchingColumn.field] : matchingColumn.field;
}

// biome-ignore lint/correctness/noUnusedVariables: parked: see the commented-out <ChartPreview> below
const ChartPreview = observer(({ config }: { config: ChartConfig }) => {
    const dataStore = useDataStore();
    const chartType = useMemo(() => Object.values(BaseChart.types).find((t) => t.name === config.type), [config.type]);
    const scratchProps = useMemo(() => {
        const draft = toJS(config);
        const { chartProps, extra } = buildChartPropsFromDialogState(draft, config.param, dataStore, chartType);
        if (chartType?.init) {
            try {
                chartType.init(chartProps, dataStore, extra);
            } catch (e) {
                return e;
            }
        }
        return chartProps;
    }, [config, config._updated, dataStore, chartType]);
    const { _updated, ...configWithoutUpdated } = toJS(config);
    return (
        <div className="grid grid-cols-2 px-3 py-5">
            {/* <h2>Chart Preview</h2> */}
            <JsonView
                style={{
                    backgroundColor: "transparent",
                    fontSize: "0.875rem",
                    fontFamily: "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace",
                }}
                src={configWithoutUpdated}
                collapseStringsAfterLength={10}
                collapsed={1}
            />
            <JsonView
                style={{
                    backgroundColor: "transparent",
                    fontSize: "0.875rem",
                    fontFamily: "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace",
                }}
                src={scratchProps}
                collapsed={1}
            />
        </div>
    );
});

const ParamSelection = observer(
    ({
        config,
        index,
        param,
    }: {
        config: ChartConfig;
        index: number;
        param: { type: Param | Param[]; name: string };
    }) => {
        const currentSlot = config.param[index];

        return (
            <>
                <Typography fontSize="small">{param.name}:</Typography>
                {isMultiColumn(param.type) ? (
                    <ColumnSelectionComponent
                        placeholder={param.name}
                        multiple={true}
                        setSelectedColumn={action((column: FieldSpecs) => {
                            config.param[index] = column;
                            config._updated = new Date();
                        })}
                        type={param.type}
                        current_value={getMultiParamSlot(currentSlot)}
                    />
                ) : (
                    <ColumnSelectionComponent
                        placeholder={param.name}
                        multiple={false}
                        setSelectedColumn={action((column: FieldSpec) => {
                            config.param[index] = column;
                            config._updated = new Date();
                        })}
                        type={param.type}
                        current_value={getSingleParamSlot(currentSlot)}
                    />
                )}
            </>
        );
    },
);

/** given an (observable) ExtraControl, return an (observable) GuiSpec
 * adapted so we can use SettingsDialogComponent widgets
 * When the returned GuiSpec is updated, the property of config corresponding to the control is updated
 */
/** The column chosen in another extra control, or undefined while it has none (or "None"). */
function getChosenColumn(extra: Record<string, unknown>, columnControl: string): string | undefined {
    const value = extra[columnControl];
    return typeof value === "string" && value !== "" && value !== "__none__" ? value : undefined;
}

function controlToGuiSpec<T extends keyof GuiValueTypes>(
    control: ExtraControl<T>,
    onChange: (v?: GuiValueTypes[T]) => void,
    extra: Record<string, unknown>,
): GuiSpec<T> {
    const draftSpec = {
        type: control.type,
        label: control.label,
        current_value: control.defaultVal,
        // values: control.values,
    } satisfies Partial<GuiSpec<T>>;
    if (draftSpec.type === "dropdown" || draftSpec.type === "multidropdown") {
        // we run into this irritating logic with format that dropdown values can come in
        // >the props.values may be a tuple of [valueObjectArray, textKey, valueKey],
        // or an array of length 1 - [string[]]
        //const useObjectKeys = Array.isArray(control.values) && control.values.length === 3;
        if (!control.values || control.values.length === 0)
            throw new Error(`Dropdown control '${control.label}' has no values`);
        const values = control.values;
        // if (!control.defaultVal) draftSpec.current_value = useObjectKeys ? values[0][0][values[0][2]] : values[0][0];
        // todo - add some type predicate so we know we're assigning the right type
        //@ts-expect-error controlToGuiSpec WIP
        if (!control.defaultVal) draftSpec.current_value = values[0]["name"];
        //(draftSpec as any).values = control.values; //doesn't give runtime error, doesn't work
        (draftSpec as any).values = [values, "name", "value"];
    }
    if (draftSpec.type === "radiobuttons") {
    } //todo test
    //bad bad bad <<< how did we end up needing "as string", "as any"???
    //if (draftSpec.type === "check" && !control.defaultVal) (draftSpec as any).current_value = false;
    // if ((draftSpec as any).type === "checkbox" && !control.defaultVal) (draftSpec as any).current_value = false;
    if ((draftSpec.type as string) === "checkbox") (draftSpec as any).type = "check";
    if (draftSpec.type === "column" && control.optional) {
        // the picker empties `current_value` itself when cleared; the reaction below passes that on
        Object.assign(draftSpec, { current_value: control.defaultVal ?? "", clear: () => {} });
    }
    const { columnControl } = control;
    if (columnControl) {
        // categories of the column chosen in another control; `extra` is observable, so the
        // choices follow that control as it changes. The selection itself lives on the spec,
        // like any other extra control's value, and reaches `extra` through the reaction below.
        // (No `getCurrentValue` pointing at `extra`: the widget checks it before that reaction
        // has run, sees the old value, and clears the new selection.)
        Object.assign(draftSpec, {
            current_value: control.defaultVal ?? [],
            sourceColumn: () => getChosenColumn(extra, columnControl),
        });
    }
    const spec = observable(draftSpec);
    // if (!spec.current_value) throw new Error(`current_value should be set - no default in '${JSON.stringify(control)}'`);
    // strict typescript warns us about spec.current_value being potentially undefined, and it's dead right.
    // IMO much of the faffing around I'm doing getting this all to work could be avoided with better types.
    reaction(() => spec.current_value, onChange);
    //@ts-expect-error controlToGuiSpec WIP
    return g(spec);
}
function useGuiSpecControl<T extends keyof GuiValueTypes>(control: ExtraControl<T>, config: ChartConfig): GuiSpec<T> {
    const spec = useMemo(() => {
        const val = controlToGuiSpec(
            control,
            (v) => {
                config.extra[control.name] = v;
            },
            config.extra,
        );
        config.extra[control.name] = val.current_value;
        return val;
    }, [control, config]);
    return spec;
}

const ExtraControlComponent = observer(
    ({ control, config }: { control: ExtraControl<keyof GuiValueTypes>; config: ChartConfig }) => {
        const spec = useGuiSpecControl(control, config);
        if (control.columnControl && !getChosenColumn(config.extra, control.columnControl)) return null;
        return (
            <Paper elevation={6}>
                <AbstractComponent props={spec} />
            </Paper>
        );
    },
);

/** Adds the chart the dialog made; by default, to `ChartManager`'s view. */
export type AddChart = (dataSource: string, config: Record<string, unknown>) => void;

const addToChartManager: AddChart = (dataSource, config) => {
    if (!window.mdv.chartManager) throw new Error("chartManager not found");
    window.mdv.chartManager.addChart(dataSource, config, true);
};

type ConfigureChartProps = { config: ChartConfig; onDone: () => void; add: AddChart };

const ConfigureChart = observer(({ config, onDone, add }: ConfigureChartProps) => {
    const dataStore = useDataStore();
    const [lazyTypesReady, setLazyTypesReady] = useState(false);

    useEffect(() => {
        let cancelled = false;
        // Load lazily-registered chart types for the add-chart picker only when this dialog is opened.
        void preloadLazyChartTypesForPicker().finally(() => {
            if (!cancelled) {
                setLazyTypesReady(true);
            }
        });
        return () => {
            cancelled = true;
        };
    }, []);

    const showLegacy = legacyChartsSetting.get() === "show";
    const showPreviews = showFeaturePreviews();
    const chartTypes = useMemo(() => {
        lazyTypesReady;
        return Object.values(BaseChart.types).filter((t) => {
            if (t.allow_user_add === false) return false;
            if (!showLegacy && isLegacyChartType(t, dataStore)) return false;
            if (!showPreviews && t.preview) return false;
            if (t.required) {
                console.log(t.name, "required", t.required);
                if (typeof t.required === "function") {
                    return t.required(dataStore);
                }
                // nb `t.required.every(r => r in dataStore)` seems like it should work,
                // but since we're in glorious JS land, we have things like `dataStore['interactions'] = undefined`
                // which means that `'interactions' in dataStore` is true, but `!!dataStore['interactions']` is false.
                //@ts-expect-error DataStore string index on things 'required' for chart types
                return t.required.every((r) => !!dataStore[r]);
            }
            return true;
        });
    }, [dataStore, lazyTypesReady, showLegacy, showPreviews]);
    const chartNames = chartTypes.map((t) => t.name).sort((a, b) => a.localeCompare(b));
    const previewNames = new Set(chartTypes.filter((t) => t.preview).map((t) => t.name));
    // const [chartTypeName, setChartTypeName] = useState(chartNames[0]);
    // biome-ignore lint/correctness/useExhaustiveDependencies: need to figure out mobx/biome linting...
    const setChartTypeName = useCallback(
        action((chartTypeName: string) => {
            config.type = chartTypeName;
            const chartType = chartTypes.find((t) => t.name === config.type);
            if (!chartType) throw new Error(`Chart type ${config.type} not found`);
            const slotStr = (s: AddChartParamSlot | undefined) => (s === undefined ? "undefined" : JSON.stringify(s));
            if (chartType.params) {
                // we could have some metadata on the column like `{intendedFor: "X axis"}` etc
                const previousParams = toJS(config.param);
                config.param = Array.from({ length: chartType.params.length }, () => undefined);
                for (const [i, p] of chartType.params.entries()) {
                    const previousParam = previousParams[i];
                    if (slotMatchesParamType(previousParam, p.type, dataStore)) {
                        const normalisedSlot = normaliseParamSlot(previousParam, isMultiColumn(p.type));
                        console.log(`[${config.type}, ${p.name}] using previous selection: ${slotStr(normalisedSlot)}`);
                        config.param[i] = normalisedSlot;
                    } else {
                        // we could try to be a bit clever about finding a suitable column, like "x"...
                        const defaultSlot = getDefaultParamSlot(p.type, dataStore);
                        if (defaultSlot === undefined) {
                            // we should let the user know - highlight the dropdown or something
                            console.warn(`[${config.type}, ${p.name}] No column found for type '${p.type}'`);
                            continue;
                        }
                        console.log(`[${config.type}, ${p.name}] using default selection: ${slotStr(defaultSlot)}`);
                        config.param[i] = defaultSlot;
                    }
                }
            } else {
                config.param = [];
            }
            config._updated = new Date();
        }),
        [config, chartTypes, dataStore],
    );
    const chartType = chartTypes.find((t) => t.name === config.type);
    const extraControls = useMemo(() => {
        return chartType
            ?.extra_controls?.(dataStore)
            .map((control) => <ExtraControlComponent key={control.name} control={control} config={config} />);
    }, [chartType, dataStore, config]);

    const addChart = useCallback(() => {
        if (!chartType) throw new Error("No chart type selected");
        const draft = toJS(config);
        const { chartProps, extra } = buildChartPropsFromDialogState(draft, config.param, dataStore, chartType);
        if (chartType.init) {
            chartType.init(chartProps, dataStore, extra);
        }

        add(dataStore.name, serialiseConfig(chartProps));
        onDone();
    }, [config, dataStore, onDone, chartType, add]);
    return (
        <ErrorBoundary
            FallbackComponent={({ error }) => (
                <div className="flex items-center" style={{ width: 600, height: 420 }}>
                    <ErrorComponentReactWrapper
                        error={{ message: error.message, stack: error.stack }}
                        extraMetaData={config}
                        title={
                            chartType?.name
                                ? `Error creating '${chartType?.name}'. Click to view details`
                                : "Something went wrong. Click to view details"
                        }
                    />
                </div>
            )}
        >
            <DialogContent dividers>
                <Grid container spacing={2} sx={{ paddingBottom: 2, width: "100%" }}>
                    <Grid size={6}>
                        <Grid container direction={"column"} spacing={1}>
                            <Typography variant="h6">Chart Type</Typography>
                            <Autocomplete
                                options={chartNames}
                                value={config.type}
                                onChange={(_, value) => value && setChartTypeName(value)}
                                renderInput={(params) => <TextField {...params} label="Chart Type" />}
                                renderOption={({ key, ...props }, option) => (
                                    <li key={key} {...props}>
                                        {option}
                                        {previewNames.has(option) && <PreviewChip />}
                                    </li>
                                )}
                                sx={{ pt: 1 }}
                            />
                            {previewNames.has(config.type) && (
                                <Typography variant="body2" color="text.secondary" component="div">
                                    <PreviewChip /> Still taking shape: its behaviour and saved settings may change.
                                </Typography>
                            )}
                            <TextField
                                label="Title"
                                size="small"
                                onChange={action((e) => (config.title = e.target.value))}
                            />
                            <TextField
                                label="Description"
                                size="small"
                                multiline
                                aria-multiline
                                rows={6}
                                onChange={action((e) => (config.legend = e.target.value))}
                            />
                        </Grid>
                    </Grid>
                    <Grid size={6}>
                        <Grid container direction={"column"} spacing={1} sx={{ gap: 1 }}>
                            {chartType?.params && <Typography variant="h6">Columns</Typography>}
                            {chartType?.params?.map((p, i) => (
                                <ParamSelection key={p.name} config={config} index={i} param={p} />
                            ))}
                            {extraControls && <h2>Extra Controls</h2>}
                            {extraControls}
                            {/* <Dialog open={false}>
                            <JsonView src={chartType} collapsed/>
                        </Dialog> */}
                        </Grid>
                    </Grid>
                </Grid>
                <Divider />
                {/* NOTE - before config._updated was added, this causes update when config.legend chages,
                otherwise not unless we spread config... and then nested `config.params[i] = c` updates didn't work */}
                {/* <ChartPreview config={{...config}} /> */}
            </DialogContent>
            <DialogActions sx={{ justifyContent: "center" }}>
                <Button variant="contained" onClick={addChart} disabled={!chartType}>
                    Add Chart
                </Button>
            </DialogActions>
        </ErrorBoundary>
    );
});

const AddChartDialogComponent = observer(
    ({
        dataStore,
        config,
        onDone,
        add,
    }: {
        dataStore: DataStore;
        config: ChartConfig;
        onDone: () => void;
        add: AddChart;
    }) => {
        // prompt, e.g.: "dot-plot of gene expression"
        return (
            <>
                <DataStoreContext.Provider value={dataStore}>
                    {/* <div className="align-top"> */}
                    <ConfigureChart config={config} onDone={onDone} add={add} />
                    {/* </div> */}
                    {/* NOTE - before config._updated was added, this causes update when config.legend chages,
                    otherwise not unless we spread config... and then nested `config.params[i] = c` updates didn't work */}
                    {/* <div>
                        <p>Chart Preview: "{config.legend}"</p>
                        <JsonView src={{...config}} />
                    </div> */}
                    {/* <ChartPreview config={{...config}} /> */}
                </DataStoreContext.Provider>
            </>
        );
    },
);
/** we could standardise this more for reuse... but not sure we want this to be modal, actually */
const Wrapper = (props: { dataStore: DataStore; modal: boolean; onDone: () => void; add: AddChart }) => {
    // how to manage this state?
    // it is currently possible for multiple dialogs to be open at once, with different states
    // this should not be allowed.
    // then we could use zustand without bothering with faff of multiple store contexts
    // the only consequence of allowing multiple dialogs to be open would be that they'd share state
    // but that could actually be bad in that they are all associated with a particular dataStore
    const [config] = useState(() =>
        observable.object({
            title: "",
            legend: "",
            type: "",
            param: [],
            extra: {},
            _updated: new Date(),
        } satisfies ChartConfig),
    );
    const [open, setOpen] = useState(true);
    useEffect(() => {
        if (!props.modal) return;
        const handleKeyDown = (event: KeyboardEvent) => {
            if (event.key === "Escape") {
                setOpen(false);
                props.onDone();
            }
        };
        window.addEventListener("keydown", handleKeyDown);
        return () => {
            window.removeEventListener("keydown", handleKeyDown);
        };
    }, [props.modal, props.onDone]);
    //p-4 mt-2 z-50 text-center border-2 border-dashed rounded-lg ${isDragOver ? "bg-gray-300 dark:bg-slate-800" : "bg-white dark:bg-black"} min-w-[90%]
    if (!props.modal) {
        return <AddChartDialogComponent {...props} config={config} />;
    }
    return (
        <Dialog
            open={open}
            disableEscapeKeyDown={true}
            PaperProps={{
                style: {
                    //copied from FileUploadDialog, should maybe be part of theme.
                    //     backgroundColor: "var(--fade_background_color)",
                    //     backdropFilter: "blur(1px)",
                    border: "1px solid var(--border_menu_bar_color)",
                },
            }}
            fullWidth
            onClose={() => {
                setOpen(false);
                props.onDone();
            }}
        >
            <DialogTitle>
                Add Chart in "{getDataSourceDisplayName(props.dataStore)}"
                <IconButton
                    aria-label="close"
                    onClick={() => {
                        setOpen(false);
                        props.onDone();
                    }}
                    sx={{
                        position: "absolute",
                        right: 8,
                        top: 8,
                    }}
                >
                    <CloseIcon />
                </IconButton>
            </DialogTitle>
            <AddChartDialogComponent {...props} config={config} />
        </Dialog>
    );
};
class AddChartDialogReact extends BaseDialog {
    root: ReturnType<typeof createMdvPortal>;
    /** @param add adds the chart made; by default, to `ChartManager`'s view */
    constructor(dataStore: DataStore, add: AddChart = addToChartManager) {
        super(
            {
                title: `Add Chart in '${getDataSourceDisplayName(dataStore)}'`,
                width: 600,
                height: 420,
            },
            null,
        );
        const modal = true; //doesn't work on fullscreen panel as of writing, also needs some redesign of "add chart" button in particular
        this.root = createMdvPortal(
            <Wrapper dataStore={dataStore} modal={modal} onDone={() => this.close()} add={add} />,
            this.dialog,
            this,
        );
        this.outer.style.display = modal ? "none" : "block";
    }
    close(): void {
        super.close();
        this.root.unmount();
    }
}
// https://github.com/Taylor-CCB-Group/MDV/discussions/44
// BaseDialog.experiment["AddChartDialogReact"] = AddChartDialogReact;
export default AddChartDialogReact;
