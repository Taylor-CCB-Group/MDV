import { Clear } from "@mui/icons-material";
import CheckBoxIcon from "@mui/icons-material/CheckBox";
import CheckBoxOutlineBlankIcon from "@mui/icons-material/CheckBoxOutlineBlank";
import {
    Box,
    Button,
    Chip,
    Divider,
    FormControl,
    FormControlLabel,
    IconButton,
    InputAdornment,
    Paper,
    type PaperProps,
    Radio,
    RadioGroup,
    Slider,
    Typography,
} from "@mui/material";
import Autocomplete from "@mui/material/Autocomplete";
import Checkbox from "@mui/material/Checkbox";
import TextField from "@mui/material/TextField";
import { action, autorun, makeAutoObservable, runInAction } from "mobx";
import { observer } from "mobx-react-lite";
import type { Dispatch, SetStateAction } from "react";
import { createContext, useCallback, useContext, useEffect, useId, useMemo, useRef, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import { v4 as uuid } from "uuid";
import type BaseChart from "@/charts/BaseChart";
import type { BaseConfig, SettingsDialogState as PersistedSettingsDialogState } from "@/charts/BaseChart";
import { Accordion, AccordionContent, AccordionItem, AccordionTrigger } from "@/components/ui/accordion";
import type { FieldSpecs } from "@/lib/columnTypeHelpers";
import { inferGenericColumnSelectionProps } from "@/lib/columnTypeHelpers";
import { AUTOCOMPLETE_OPTIONS_LIMIT, AUTOCOMPLETE_TAGS_LIMIT } from "@/lib/constants";
import { g, isArray, notEmpty } from "@/lib/utils";
import type { AnyGuiSpec, Disposer, DropDownValues, GridBySpec, GuiSpec, GuiSpecType } from "../../charts/charts";
import { ChartProvider } from "../context";
import { useCloseOnIntersection, usePasteHandler } from "../hooks";
import { useFilteredGroupedSettings } from "../hooks/useFilteredGroupedSettings";
import ColumnSelectionComponent from "./ColumnSelectionComponent";
import CustomTooltip from "./CustomTooltip";
import { useLiveCategorySelectionValues } from "./categorySelectionHooks";
import { getCategorySelectionDropdownKey } from "./categorySelectionUtils";
import { withColorColumn, withOtherGridColumns } from "./colorGridUtils";
import ErrorComponentReactWrapper from "./ErrorComponentReactWrapper";
import GridByControl from "./GridByControl";
import GridLayoutWidget from "./settings-widgets/GridLayoutWidget";

const SettingsSearchContext = createContext("");
const SEARCH_HINT_DURATION_MS = 4000;

/**
 * Where a setting's label goes. Most sit in a narrow column beside their control, right-aligned;
 * a label too long for that column would wrap a word or two a line, so it goes above the control
 * instead, or, for a checkbox, after the checkbox, in the controls' column.
 */
type LabelPlacement = "beside" | "above" | "after";

/** Labels longer than this many characters wrap to three or more lines beside their control. */
const LONG_LABEL_LENGTH = 30;

export function labelPlacementFor(spec: Pick<AnyGuiSpec, "type" | "label">): LabelPlacement {
    if (spec.label.length <= LONG_LABEL_LENGTH) return "beside";
    return spec.type === "check" ? "after" : "above";
}

const LabelPlacementContext = createContext<LabelPlacement>("beside");

export const MLabel = observer(({ props }: { props: AnyGuiSpec; htmlFor?: string }) => {
    const above = useContext(LabelPlacementContext) === "above";
    return (
        <Typography
            fontSize="small"
            sx={
                above
                    ? { paddingBottom: 0.5 }
                    : { alignSelf: "center", justifySelf: "end", textAlign: "right", paddingRight: 2 }
            }
        >
            {props.label}
        </Typography>
    );
});

const TextComponent = ({ props }: { props: GuiSpec<"text"> }) => (
    <>
        <MLabel props={props} />
        <TextField
            value={props.current_value}
            onChange={action((e) => {
                props.current_value = e.target.value;
                if (props.func) props.func(e.target.value);
            })}
            className="w-full"
        />
    </>
);

const TextBoxComponent = ({ props }: { props: GuiSpec<"textbox"> }) => (
    <>
        <MLabel props={props} />
        <div />
        <textarea
            value={props.current_value}
            onChange={action((e) => {
                props.current_value = e.target.value;
                if (props.func) props.func(e.target.value);
            })}
            className="w-full col-span-2"
        />
    </>
);

const SliderComponent = ({ props }: { props: GuiSpec<"slider"> }) => (
    <>
        <MLabel props={props} />
        <Slider
            value={props.current_value}
            min={props.min || 0}
            max={props.max || 1}
            step={props.step || 0.01} //todo - infer default step from min/max
            onChange={action((_, value) => {
                // const value = Number.parseFloat(e.target.value);
                if (Array.isArray(value)) throw new Error("slider callback should have multiple values");
                props.current_value = value;
                if (props.func) props.func(value);
            })}
            size="small"
        />
    </>
);

const SpinnerComponent = ({ props }: { props: GuiSpec<"spinner"> }) => (
    <>
        <MLabel props={props} />
        <input
            className="p-1"
            type="number"
            value={props.current_value}
            min={props.min || 0}
            max={props.max}
            step={props.step || 1}
            onChange={action((e) => {
                const value = (props.current_value = Number.parseInt(e.target.value));
                if (props.func) props.func(value);
            })}
        />
    </>
);
export type ColumnSelectionSpec = GuiSpec<"column"> | GuiSpec<"multicolumn">;

/**
 *
 *
 * The situation with trying to marshall types of column widgets, for settings vs addChartDialog,
 * is making this all a bit of a mess. There should be a simpler way to express this stuff - which
 * may reviewing the ways widgets are defined in different contexts.
 */
function isMultiSpec(props: ColumnSelectionSpec): props is GuiSpec<"multicolumn"> {
    return props.type === "multicolumn";
}

/**
 * Wrap the ColumnSelectionComponent in a setting GUI component.
 *
 * nb, for some weird reason if this is defined in ColumnSelectionComponent.tsx HMR doesn't work...
 */
export const ColumnSelectionSettingGui = observer(({ props }: { props: ColumnSelectionSpec }) => {
    const gridBy = isMultiSpec(props) ? props.gridBy : undefined;
    const props2 = useMemo(
        () =>
            inferGenericColumnSelectionProps({
                // fixing this stuff is high priority
                //@ts-expect-error ColumnSelection setSelectedColumn(v: never)???
                setSelectedColumn: action((v) => {
                    props.current_value = v;
                    props.func?.(v);
                }),
                type: props.columnType, //is it ok for this to be optional?
                multiple: isMultiSpec(props),
                optional: !!props.clear,
                clearSelectedColumn: props.clear
                    ? action(() => {
                          props.current_value = "";
                          props.clear?.();
                      })
                    : undefined,
            }),
        [props],
    );
    // read on each render, not in the memo above, so the picker follows the value as it changes
    const current_value = props.current_value;
    if (isMultiSpec(props) && gridBy) return <GridByColumnSetting props={props} gridBy={gridBy} />;
    return (
        <>
            <MLabel props={props} />
            <ColumnSelectionComponent {...props2} current_value={current_value} />
        </>
    );
});

/**
 * A column property the chart can be a grid of (see `GuiSpec.gridBy`). Its picker always takes
 * one column, of any type: the colour column. Under it, a switch makes the chart a grid of it, a
 * cell per category of a categorical column, or per numeric column; for the latter, a second
 * picker adds the grid's other columns. The value is the colour column, then those.
 */
const GridByColumnSetting = observer(({ props, gridBy }: { props: GuiSpec<"multicolumn">; gridBy: GridBySpec }) => {
    const split = gridBy.get();
    const available = gridBy.available();
    const specs = props.current_value;
    const first = specs[0];
    const setValue = action((next: FieldSpecs) => {
        props.current_value = next;
        props.func?.(next);
    });
    const others = specs.slice(1);
    return (
        <>
            <MLabel props={props} />
            <div className="grid w-full gap-1">
                <ColumnSelectionComponent
                    multiple={false}
                    type={props.columnType}
                    current_value={first}
                    setSelectedColumn={(column) => {
                        setValue(withColorColumn(specs, column, split === "columns"));
                        // the split follows the new column's type
                        if (gridBy.get()) gridBy.set(true);
                    }}
                />
                <GridByControl split={split} available={available} onChange={gridBy.set} />
                {split === "columns" && (
                    <ColumnSelectionComponent
                        multiple
                        type="number"
                        current_value={others}
                        placeholder="Other columns in the grid"
                        exclude={typeof first === "string" ? [first] : undefined}
                        setSelectedColumn={(columns) => setValue(withOtherGridColumns(specs, columns))}
                    />
                )}
            </div>
        </>
    );
});

const icon = <CheckBoxOutlineBlankIcon fontSize="small" />;
const checkedIcon = <CheckBoxIcon fontSize="small" />;

// nb this is not the same as `GuiSpec<"dropdown" | "multidropdown">`
export type DropdownSpec = GuiSpec<"dropdown"> | GuiSpec<"multidropdown">;
export type CategorySelectionSpec = GuiSpec<"category_selection"> | GuiSpec<"single_category_selection">;
// type DropdownSpec = GuiSpec<"dropdown" | "multidropdown">;
function getOptionAsObjectHelper(values: DropDownValues) {
    const useObjectKeys = values.length === 3;
    const [_valueObjectArray, labelKey, valueKey] = useObjectKeys ? values : ["X", "X", "X"];
    if (labelKey === undefined || valueKey === undefined)
        throw new Error("DropdownAutocompleteComponent requires labelKey and valueKey for useObjectKeys");
    type Option = { label: string; value: string; original: any };
    // might put some more elaborate types here on original at some point
    return (original: string | any): Option => {
        const isString = typeof original === "string";
        if (isString === useObjectKeys)
            throw new Error("DropdownAutocompleteComponent requires values to be either all strings or all objects");
        if (isString) {
            return { label: original, value: original, original };
        }
        const label: string = original[labelKey];
        const value: string = original[valueKey];
        return { label, value, original };
    };
}
function useDropdownOptions(props: DropdownSpec) {
    // this check should be redundant with current types, but leaving it in for now
    if (!props.values)
        throw new Error(
            "DropdownAutocompleteComponent requires props.values - probable logic error in type definitions",
        );
    const toOption = useCallback(getOptionAsObjectHelper(props.values), []);
    type OptionType = ReturnType<typeof toOption>;
    const NO_OPTIONS = [{ label: "No options (error - sorry...)", value: "", original: "" }];
    // useMemo here was problematic because the values array is a stable reference...
    // *mobx can be a pain* or at least it goes against the grain of react and functional programming
    //! is always recomputing this when we hit this hook a problem? should test with large datasets
    // actually seemed to be ok, but useMemo works if we're more careful about the dependencies
    const options = useMemo(() => props.values?.[0].map(toOption) || NO_OPTIONS, [props.values[0], toOption]);

    // bit of a faff with sometimes getting a one-item array, sometimes a single item...
    const getSingleOption = useCallback((option: OptionType | OptionType[] | undefined) => {
        if (!option) return NO_OPTIONS[0];
        const a = isArray(option);
        if (a && option.length > 1) {
            console.warn(
                "ideally we shouldn't have to deal with arrays at all here, but we only expect one value when we do",
            );
        }
        return isArray(option) ? option[0] : option;
    }, []);
    // coerce to single option
    const single = getSingleOption;
    // get label for option
    // -- do we need `| OptionType[]` here - perhaps `getSingleOption` can go away as well?
    const label = useCallback((option: OptionType | OptionType[]) => single(option).label, [single]);
    // const label = useCallback((option: OptionType) => single(option).label, [single]);
    // get value for option
    const val = useCallback((option: OptionType | OptionType[]) => single(option).value, [single]);

    // ------
    // deal with cases where the options have changed (e.g. values from a different column
    // when a different "contour parameter" is selected by another GUI element)
    // so available values may be incompatible with props.current_value
    // ------
    // if 'multiple' is true, make sure we get an array even if one / zero values selected.
    // this should now be handled by type-predicate isMultidropdown
    // const multiple = isMultidropdown(props);
    const v = props.current_value;
    const validVal = useCallback((v: string) => options.some((item) => item.value === v), [options]);
    const isVArray = isArray(v);
    const allValid = isVArray ? v.every(validVal) : validVal(v);
    const okValue = allValid ? v : isVArray ? v.filter(validVal) : null;
    //map from 'value' string to option object
    const okOption = (
        isArray(okValue) ? okValue.map((v) => options.find((o) => o.value === v)) : [options.find((o) => o.value === v)]
    ).filter(notEmpty);
    // : options.find((o) => o.value === v); //not-multiple...

    return { options, single, label, val, okOption };
}
function isMultidropdown(props: DropdownSpec): props is GuiSpec<"multidropdown"> {
    const multi = props.type === "multidropdown";
    if (multi !== isArray(props.current_value))
        throw new Error("current_value should be an array if (and only if) type is multidropdown");
    return multi;
}
export const DropdownAutocompleteComponent = observer(
    ({
        props, //: propsAmbiguous,
    }: {
        props: DropdownSpec;
    }) => {
        // todo review 'virtualization' for large lists
        const id = useId();
        const [open, setOpen] = useState(false);
        const ref = useRef<HTMLInputElement>(null);
        // const props = inferDropdownType(propsAmbiguous);
        const multiple = isMultidropdown(props);
        // the props.values may be a tuple of [valueObjectArray, textKey, valueKey], or an array of length 1 - [string[]]
        if (!props.values) throw new Error("DropdownAutocompleteComponent requires props.values");
        //todo handle multitext / tags properly.

        const { options, single, label, val, okOption } = useDropdownOptions(props);

        useCloseOnIntersection(ref, () => setOpen(false));

        type Option = (typeof options)[number]; // hopefully we can improve `{ original: any }`
        // still not entirely sure about the type for onChange...
        type OVal = Option | Option[] | (Option | Option[])[] | null;

        const handleValueChange = useCallback(
            (newValue: Option | Option[] | null) => {
                if (multiple) {
                    const valueArray = Array.isArray(newValue) ? newValue : newValue ? [newValue] : [];
                    const valueStrings = valueArray.map(val);
                    props.current_value = valueStrings;
                    props.func?.(valueStrings);
                } else {
                    const valueSingle = Array.isArray(newValue) ? newValue[0] : newValue;
                    if (valueSingle) {
                        const valueString = val(valueSingle);
                        props.current_value = valueString;
                        props.func?.(valueString);
                    }
                }
            },
            [multiple, props, val],
        );

        const handlePaste = usePasteHandler({
            options,
            currentValue: okOption.filter((option): option is Option => option !== undefined),
            setValue: handleValueChange,
            multiple,
            getValue: (option: Option) => option,
            getLabel: (option: Option) => label(option),
        });

        return (
            <>
                <MLabel htmlFor={id} props={props} />
                <Autocomplete
                    className="w-full"
                    multiple={multiple}
                    size="small"
                    id={id}
                    options={useMemo(() => {
                        // Moving the selected options to the top
                        const singleOption = okOption.length ? [okOption[0]] : [];
                        const selectedSet = new Set((multiple ? okOption : singleOption).map((option) => val(option)));
                        const selected = options.filter((o) => selectedSet.has(val(o)));
                        const unselected = options.filter((o) => !selectedSet.has(val(o)));
                        return [...selected, ...unselected];
                    }, [options, okOption, multiple, val])}
                    disableCloseOnSelect={multiple}
                    getOptionLabel={label}
                    value={multiple ? okOption.filter((a) => a !== undefined) : okOption.length > 0 ? okOption : null}
                    open={open}
                    onOpen={() => setOpen(true)}
                    onClose={() => setOpen(false)}
                    ref={ref}
                    onChange={action((_, value: OVal) => {
                        //added type annotation above because mobx seems to fluff the inference to `never`
                        if (value === null) return;
                        if (isArray(value)) {
                            if (!multiple) throw new Error("shouldn't get an array here");
                            const vals = value.map(val);
                            props.current_value = vals;
                            props.func?.(vals);
                            return;
                        }
                        if (multiple) throw new Error("shouldn't get a single value here");
                        const v = val(value);
                        props.current_value = v;
                        if (props.func) props.func(v);
                    })}
                    isOptionEqualToValue={(option, value) => single(option).original === single(value).original}
                    renderOption={(props, option, { selected }) => {
                        if (!option) return null; //FFS let's switch to Rust or something
                        // we could potentially render something richer here - like color swatches or icons
                        // if we had a richer sense of the data in context
                        // ^^ e.g. if we had a `GuiSpec<'category'>` it could have it's own internal logic for
                        // managing internal state, and also use a richer component here.
                        const { key, ...optionProps } = props as typeof props & {
                            key: string;
                        }; //questionable mui types?
                        if (multiple)
                            return (
                                <li key={key} {...optionProps}>
                                    <Checkbox
                                        icon={icon}
                                        checkedIcon={checkedIcon}
                                        style={{ marginRight: 8 }}
                                        checked={selected}
                                    />
                                    {label(option)}
                                </li>
                            );
                        return (
                            <li key={key} {...optionProps}>
                                {label(option)}
                            </li>
                        );
                    }}
                    renderTags={(tagValue, getTagProps) => {
                        if (!isArray(tagValue)) return null;

                        if (tagValue.length > AUTOCOMPLETE_TAGS_LIMIT) {
                            return (
                                <div>
                                    <Typography variant="button" color="textSecondary">
                                        {tagValue.length} selected
                                    </Typography>
                                </div>
                            );
                        }

                        //seems to be a material-ui bug with not properly handling key / props...
                        //https://stackoverflow.com/questions/75818761/material-ui-autocomplete-warning-a-props-object-containing-a-key-prop-is-be
                        const tags = tagValue.map((option, index) =>
                            !option ? null : (
                                <Chip {...getTagProps({ index })} key={val(option)} label={label(option)} />
                            ),
                        );

                        return <div className="max-h-32 overflow-auto pr-3">{tags}</div>;
                    }}
                    renderInput={(params) => {
                        const { InputProps } = params;
                        return (
                            <TextField
                                {...params}
                                placeholder={okOption.length === 0 ? "Type or paste to search and select" : ""}
                                slotProps={{
                                    input: {
                                        ...InputProps,
                                        onPaste: handlePaste,
                                        sx: {
                                            "& .MuiInputBase-input::placeholder": {
                                                fontSize: "0.75rem",
                                            },
                                        },
                                    },
                                }}
                                // label="Checkboxes"
                                // placeholder={props.label}
                            />
                        );
                    }}
                    PaperComponent={useMemo(
                        () => (paperProps: PaperProps) => {
                            const { children, ...restPaperProps } = paperProps;
                            const showMessage = options.length > AUTOCOMPLETE_OPTIONS_LIMIT;
                            return (
                                <Paper {...restPaperProps}>
                                    {showMessage && (
                                        <>
                                            <Box
                                                py={1}
                                                px={2}
                                                sx={{
                                                    textAlign: "center",
                                                    fontSize: "0.8rem",
                                                    color: "text.secondary",
                                                    backgroundColor: "var(--menu_bar_color)",
                                                    border: "2px solid var(--fade_background_color)",
                                                }}
                                            >
                                                Showing first {AUTOCOMPLETE_OPTIONS_LIMIT} of {options.length} options.
                                            </Box>
                                            <Divider />
                                        </>
                                    )}
                                    {children}
                                </Paper>
                            );
                        },
                        [options.length],
                    )}
                />
            </>
        );
    },
);

function areStringArraysEqual(a: string[], b: string[]) {
    return a.length === b.length && a.every((value, index) => value === b[index]);
}

function isMultiCategorySelection(props: CategorySelectionSpec): props is GuiSpec<"category_selection"> {
    return props.type === "category_selection";
}

function normalizeCategorySelectionValue(value: string | string[] | undefined, multiple: boolean) {
    if (multiple) {
        return isArray(value) ? value.filter((item): item is string => typeof item === "string") : [];
    }
    return typeof value === "string" ? value : "";
}

function cloneCategorySelectionValue(value: string | string[]) {
    return isArray(value) ? [...value] : value;
}

const CategorySelectionSettingGui = observer(({ props }: { props: CategorySelectionSpec }) => {
    const multiple = isMultiCategorySelection(props);
    const [dropdownKey, setDropdownKey] = useState("");
    const [dropdownSpec] = useState<DropdownSpec>(
        () =>
            makeAutoObservable(
                g({
                    type: multiple ? "multidropdown" : "dropdown",
                    label: props.label,
                    current_value: normalizeCategorySelectionValue(props.current_value, multiple),
                    values: [[] as string[]],
                    func: action((value: string | string[]) => {
                        const nextValue = cloneCategorySelectionValue(value);
                        dropdownSpec.current_value = nextValue;
                        props.current_value = nextValue as never;
                        props.func?.(nextValue as never);
                    }),
                }),
            ) as DropdownSpec,
    );
    const liveSourceColumn = props.sourceColumn?.();
    const availableValues = useLiveCategorySelectionValues(
        typeof liveSourceColumn === "string" ? liveSourceColumn : undefined,
    );

    useEffect(() => {
        return autorun(() => {
            const sourceColumn = props.sourceColumn?.();
            const rawSelection = normalizeCategorySelectionValue(
                props.getCurrentValue?.() ?? props.current_value,
                multiple,
            );
            setDropdownKey((previousKey) => {
                const nextKey = getCategorySelectionDropdownKey(
                    typeof sourceColumn === "string" ? sourceColumn : undefined,
                    availableValues,
                );
                return previousKey === nextKey ? previousKey : nextKey;
            });

            runInAction(() => {
                dropdownSpec.values = [availableValues];
            });

            if (multiple) {
                const currentSelection = Array.isArray(rawSelection) ? rawSelection : [];
                const nextValue = currentSelection.filter((value) => availableValues.includes(value));
                if (!isArray(dropdownSpec.current_value)) {
                    throw new Error("expected multidropdown spec for multi category selection");
                }
                const currentDropdownValue = dropdownSpec.current_value;
                const currentPropsValue = props.current_value;
                runInAction(() => {
                    if (!areStringArraysEqual(currentDropdownValue, nextValue)) {
                        dropdownSpec.current_value = nextValue;
                    }
                    if (!isArray(currentPropsValue) || !areStringArraysEqual(currentPropsValue, nextValue)) {
                        props.current_value = nextValue;
                    }
                });
                if (!areStringArraysEqual(currentSelection, nextValue)) {
                    queueMicrotask(() => {
                        props.func?.(nextValue);
                    });
                }
                return;
            }

            const currentSelection = typeof rawSelection === "string" ? rawSelection : "";
            const nextValue = availableValues.includes(currentSelection) ? currentSelection : "";
            if (isArray(dropdownSpec.current_value)) {
                throw new Error("expected dropdown spec for single category selection");
            }
            runInAction(() => {
                if (dropdownSpec.current_value !== nextValue) {
                    dropdownSpec.current_value = nextValue;
                }
                if (isArray(props.current_value) || props.current_value !== nextValue) {
                    props.current_value = nextValue;
                }
            });
            if (currentSelection !== nextValue) {
                queueMicrotask(() => {
                    props.func?.(nextValue);
                });
            }
        });
    }, [availableValues, dropdownSpec, multiple, props]);

    return <DropdownAutocompleteComponent key={dropdownKey} props={dropdownSpec} />;
});
// removed unused DropdownComponent...

const CheckboxComponent = ({ props }: { props: GuiSpec<"check"> }) => {
    const placement = useContext(LabelPlacementContext);
    const checkbox = (
        <Checkbox
            checked={props.current_value || false}
            onChange={action((e) => {
                props.current_value = e.target.checked;
                if (props.func) props.func(e.target.checked);
            })}
            size="small"
            disableRipple
            sx={{ padding: 0 }}
        />
    );
    if (placement !== "after") {
        return (
            <>
                <MLabel props={props} />
                {checkbox}
            </>
        );
    }
    return (
        <>
            <span />
            <FormControlLabel
                control={checkbox}
                label={props.label}
                slotProps={{ typography: { fontSize: "small" } }}
                sx={{ marginX: 0, gap: 1, alignItems: "flex-start", "& .MuiCheckbox-root": { marginTop: "1px" } }}
            />
        </>
    );
};

const RadioButtonComponent = ({ props }: { props: GuiSpec<"radiobuttons"> }) => {
    const choices = useMemo(() => props.choices?.map((v) => ({ v, id: uuid() })) || [], [props.choices]);
    return (
        <>
            <MLabel props={props} />
            <FormControl margin="dense">
                <RadioGroup
                    row
                    // aria-labelledby=""
                    value={props.current_value}
                    onChange={action((e) => {
                        props.current_value = e.target.value;
                        if (props.func) props.func(e.target.value);
                    })}
                >
                    {choices.map(({ v, id }) => {
                        const cid = `${id}-${v[0]}`;
                        return (
                            <FormControlLabel
                                key={cid}
                                control={<Radio size="small" />}
                                label={v[0]}
                                value={v[1]}
                                style={{ minWidth: "unset" }}
                            />
                        );
                    })}
                </RadioGroup>
            </FormControl>
            <div className="ciview-radio-group" style={{ display: "none" }}>
                {choices.map(({ v, id }) => (
                    <span key={id}>
                        <span className="m-1">{v[0]}</span>
                        <input
                            type="radio"
                            value={v[1]}
                            // biome-ignore lint/suspicious/noDoubleEquals: number == string is ok here
                            checked={v[1] == props.current_value}
                            onChange={action((e) => {
                                props.current_value = e.currentTarget.value;
                                if (props.func) props.func(e.currentTarget.value);
                            })}
                        />
                    </span>
                ))}
            </div>
        </>
    );
};

const DoubleSliderComponent = ({ props }: { props: GuiSpec<"doubleslider"> }) => (
    <>
        <MLabel props={props} />
        <Slider
            value={props.current_value}
            min={props.min || 0}
            max={props.max || 1}
            onChange={action((_, value) => {
                if (!Array.isArray(value)) {
                    throw "doubleslider callback should have multiple values";
                }
                props.current_value = value as [number, number];
                if (props.func) props.func(value as [number, number]);
            })}
            size="small"
            // sx={{ padding: 0, paddingRight: 10 }}
        />
    </>
);

const ButtonComponent = ({ props }: { props: GuiSpec<"button"> }) => (
    <>
        <MLabel props={props} />
        <Button
            variant="contained"
            onClick={() => {
                //@ts-expect-error button `func(v: never)` - passing `undefined as never` works, is there a nicer way to write this / define GuiValueTypes?
                if (props.func) props.func();
            }}
        >
            {/* the button's own text when it has one, so it need not repeat the label beside it */}
            {props.current_value || props.label}
        </Button>
    </>
);

type FolderOpenState = {
    isOpen: boolean;
    isOpenBeforeSearch: boolean;
    appliedSearchTerm: string;
};

type FolderStateById = Record<string, FolderOpenState>;
type SettingsDialogState = PersistedSettingsDialogState;

type SettingsFolderStateContextValue = {
    folderStates: FolderStateById;
    setFolderStates: Dispatch<SetStateAction<FolderStateById>>;
};

const SettingsFolderStateContext = createContext<SettingsFolderStateContextValue | null>(null);

function getInitialSettingsDialogState<T extends BaseConfig>(chart: BaseChart<T>): SettingsDialogState {
    return (
        chart.settingsDialogState || {
            searchTerm: "",
            folderStates: {},
        }
    );
}

export function createInitialFolderOpenState({
    defaultOpen,
    searchTerm,
}: {
    defaultOpen: boolean;
    searchTerm: string;
}): FolderOpenState {
    const currentQuery = searchTerm.trim();
    if (currentQuery.length > 0) {
        return {
            isOpen: true,
            isOpenBeforeSearch: defaultOpen,
            appliedSearchTerm: currentQuery,
        };
    }

    return {
        isOpen: defaultOpen,
        isOpenBeforeSearch: defaultOpen,
        appliedSearchTerm: "",
    };
}

export function resolveFolderOpenState({
    defaultOpen,
    searchTerm,
    folderState,
}: {
    defaultOpen: boolean;
    searchTerm: string;
    folderState?: FolderOpenState;
}): FolderOpenState {
    if (!folderState) {
        return createInitialFolderOpenState({
            defaultOpen,
            searchTerm,
        });
    }

    return getFolderOpenStateForSearchChange({
        currentSearchTerm: searchTerm,
        folderState,
    });
}

export function getFolderOpenStateForSearchChange({
    currentSearchTerm,
    folderState,
}: {
    currentSearchTerm: string;
    folderState: FolderOpenState;
}): FolderOpenState {
    const currentQuery = currentSearchTerm.trim();
    const previousQuery = folderState.appliedSearchTerm;

    if (currentQuery.length === 0) {
        if (previousQuery.length === 0) {
            return folderState;
        }
        return {
            ...folderState,
            isOpen: folderState.isOpenBeforeSearch,
            appliedSearchTerm: "",
        };
    }

    if (previousQuery.length === 0) {
        return {
            isOpen: true,
            isOpenBeforeSearch: folderState.isOpen,
            appliedSearchTerm: currentQuery,
        };
    }

    if (currentQuery !== previousQuery) {
        return {
            ...folderState,
            isOpen: true,
            appliedSearchTerm: currentQuery,
        };
    }

    return folderState;
}

const FolderComponent = ({ props }: { props: GuiSpec<"folder"> }) => {
    const searchTerm = useContext(SettingsSearchContext);
    const folderStateContext = useContext(SettingsFolderStateContext);
    if (!folderStateContext) {
        throw new Error("FolderComponent must be used within SettingsFolderStateContext");
    }

    // When the dialog first opens (and search is empty), expand "General" so the user sees settings immediately.
    const defaultOpen = props.label === "General";
    const { folderStates, setFolderStates } = folderStateContext;
    const folderId = (props as GuiSpec<"folder"> & { _stableId?: string })._stableId || `${props.type}:${props.label}`;
    const folderState = resolveFolderOpenState({
        defaultOpen,
        searchTerm,
        folderState: folderStates[folderId],
    });
    const settings = useMemo(
        () =>
            props.current_value.map((setting) => ({
                setting,
                id:
                    (setting as AnyGuiSpec & { _stableId?: string })._stableId ||
                    `${props.label}:${setting.type}:${setting.label}`,
            })),
        [props.current_value, props.label],
    );

    useEffect(() => {
        setFolderStates((previousStates) => {
            const nextState = resolveFolderOpenState({
                defaultOpen,
                searchTerm,
                folderState: previousStates[folderId],
            });
            const previousState = previousStates[folderId];

            if (
                previousState &&
                nextState.isOpen === previousState.isOpen &&
                nextState.isOpenBeforeSearch === previousState.isOpenBeforeSearch &&
                nextState.appliedSearchTerm === previousState.appliedSearchTerm
            ) {
                return previousStates;
            }

            return {
                ...previousStates,
                [folderId]: nextState,
            };
        });
    }, [defaultOpen, folderId, searchTerm, setFolderStates]);

    if (settings.length === 0) return null;
    return (
        <Paper
            variant="outlined"
            className="w-full col-span-2"
            sx={{
                backgroundColor: (theme) =>
                    theme.palette.mode === "dark" ? "rgba(255,255,255,0.03)" : "rgba(0,0,0,0.02)",
                borderColor: (theme) => theme.palette.divider,
                borderWidth: 1,
                borderStyle: "solid",
                borderRadius: 1,
                overflow: "hidden",
                paddingX: 2,
                paddingBottom: 0,
            }}
        >
            <Accordion
                type="single"
                collapsible
                className="w-full"
                value={folderState.isOpen ? props.label : ""}
                onValueChange={(value) => {
                    setFolderStates((previousStates) => {
                        const previousState = resolveFolderOpenState({
                            defaultOpen,
                            searchTerm,
                            folderState: previousStates[folderId],
                        });
                        const nextState = {
                            ...previousState,
                            isOpen: value === props.label,
                        };

                        if (
                            previousStates[folderId] &&
                            nextState.isOpen === previousState.isOpen &&
                            nextState.isOpenBeforeSearch === previousState.isOpenBeforeSearch &&
                            nextState.appliedSearchTerm === previousState.appliedSearchTerm
                        ) {
                            return previousStates;
                        }

                        return {
                            ...previousStates,
                            [folderId]: nextState,
                        };
                    });
                }}
                //uncomment to expand by default
                // defaultValue={props.label}
            >
                <AccordionItem value={props.label} className="border-b-0">
                    <AccordionTrigger>{props.label}</AccordionTrigger>
                    <AccordionContent>
                        {settings.map(({ setting, id }) => (
                            <AbstractComponent key={id} props={setting} />
                        ))}
                    </AccordionContent>
                </AccordionItem>
            </Accordion>
        </Paper>
    );
};

/**
 * Recursively collects all disposers from a GuiSpec tree.
 * Handles nested folders and collects disposers from all specs in the tree.
 */
export function collectDisposers(specs: AnyGuiSpec[]): Disposer[] {
    const disposers: Disposer[] = [];

    function traverse(spec: AnyGuiSpec) {
        // Collect disposers from this spec if it has any
        if (spec._disposers && Array.isArray(spec._disposers)) {
            disposers.push(...spec._disposers);
        }

        // If this is a folder, recursively traverse its contents
        if (spec.type === "folder" && Array.isArray(spec.current_value)) {
            spec.current_value.forEach(traverse);
        }
    }

    specs.forEach(traverse);
    return disposers;
}

const Components: {
    [K in GuiSpecType]: React.FC<{ props: GuiSpec<K> }>;
} = {
    text: observer(TextComponent),
    textbox: observer(TextBoxComponent),
    slider: observer(SliderComponent),
    spinner: observer(SpinnerComponent),
    dropdown: DropdownAutocompleteComponent,
    category_selection: CategorySelectionSettingGui,
    single_category_selection: CategorySelectionSettingGui,
    // consider having component specifically for column/category selection <<<<
    // the column selection can make use of column groups
    // category selection can have some logic for multitext / tags
    // both can have the ability to reactively update their options based on the current data
    // 'multidropdown': observer(DropdownComponent),
    multidropdown: DropdownAutocompleteComponent,
    check: observer(CheckboxComponent),
    radiobuttons: observer(RadioButtonComponent),
    doubleslider: observer(DoubleSliderComponent),
    button: observer(ButtonComponent),
    folder: observer(FolderComponent),
    column: ColumnSelectionSettingGui,
    multicolumn: ColumnSelectionSettingGui,
    // settings widgets (see `SettingsWidget`)
    grid_layout: GridLayoutWidget,
} as const;

// how close is this to something we could use from AddChartDialog?
/**
 * A component for rendering a GUI setting.
 */
export const AbstractComponent = observer(({ props }: { props: AnyGuiSpec | GuiSpec<GuiSpecType> }) => {
    // would like to lose this `as` cast - maybe a newer/future typescript might manage it better?
    const Component = Components[props.type] as React.FC<{
        props: typeof props;
    }>;
    if (!(props.type in Components)) {
        //todo use zod to validate the props object
        console.error(`Unknown component type: '${props.type}'`);
        const errorObj = { props, error: `Unknown component type: ${props.type}` };
        return (
            <div className="col-span-3 w-full">
                <ErrorComponentReactWrapper
                    title={errorObj.error}
                    error={{ message: errorObj.error }}
                    extraMetaData={errorObj.props}
                />
            </div>
        );
    }
    const placement = labelPlacementFor(props);
    return (
        <div
            className={
                placement === "above" ? "flex flex-col items-stretch p-2 pr-4" : "grid p-2 pr-4 justify-items-start"
            }
            style={placement === "above" ? undefined : { gridTemplateColumns: "1fr 2fr" }}
        >
            <LabelPlacementContext.Provider value={placement}>
                <ErrorBoundary
                    FallbackComponent={({ error }) => (
                        <div className="col-span-3 w-full">
                            <ErrorComponentReactWrapper
                                error={{ message: error.message, stack: error.stack }}
                                extraMetaData={props}
                                title={`Error displaying '${props.label}'. Click to view details`}
                            />
                        </div>
                    )}
                >
                    <Component props={props} />
                </ErrorBoundary>
            </LabelPlacementContext.Provider>
        </div>
    );
});

/**
 * Settings outside the settings dialog: renders `specs` with the same controls, with its
 * own folder open/closed state, and disposes the specs' reactions when it unmounts.
 * Build `specs` once per mount (e.g. `useMemo`): the controls write into those objects.
 */
export function SettingsGuiList({ specs }: { specs: AnyGuiSpec[] }) {
    const [folderStates, setFolderStates] = useState<FolderStateById>({});
    useEffect(() => {
        const disposers = collectDisposers(specs);
        return () => {
            for (const disposer of disposers) {
                try {
                    disposer();
                } catch (e) {
                    console.error("Error disposing reaction:", e);
                }
            }
        };
    }, [specs]);
    // Observable, as `useFilteredGroupedSettings` makes them for the settings dialog: the
    // controls write `current_value` and re-render by observing it.
    const items = useMemo(() => {
        const wrap = { items: specs.map((setting) => ({ setting, id: uuid() })) };
        makeAutoObservable(wrap);
        return wrap.items;
    }, [specs]);
    return (
        <SettingsFolderStateContext.Provider value={{ folderStates, setFolderStates }}>
            {items.map(({ setting, id }) => (
                <AbstractComponent key={id} props={setting} />
            ))}
        </SettingsFolderStateContext.Provider>
    );
}

type SettingsProps<T extends BaseConfig> = {
    chart: BaseChart<T>;
    /** shown in a panel that stays open and scrolls by itself, so it must not take the focus or limit its height */
    docked?: boolean;
};

export default observer(<T extends BaseConfig>({ chart, docked = false }: SettingsProps<T>) => {
    const [dialogState, setDialogState] = useState<SettingsDialogState>(() => getInitialSettingsDialogState(chart));
    const { searchTerm, folderStates } = dialogState;
    // The search box is focused when the dialog opens; show a hint briefly so people know what it's for.
    const [searchHintOpen, setSearchHintOpen] = useState(!docked);
    useEffect(() => {
        const timer = setTimeout(() => setSearchHintOpen(false), SEARCH_HINT_DURATION_MS);
        return () => clearTimeout(timer);
    }, []);
    const setSearchTerm = useCallback((value: string) => {
        setDialogState((previousState) => {
            if (previousState.searchTerm === value) {
                return previousState;
            }
            return {
                ...previousState,
                searchTerm: value,
            };
        });
    }, []);
    const setFolderStates = useCallback<Dispatch<SetStateAction<FolderStateById>>>((value) => {
        setDialogState((previousState) => {
            const nextFolderStates = typeof value === "function" ? value(previousState.folderStates) : value;
            if (nextFolderStates === previousState.folderStates) {
                return previousState;
            }
            return {
                ...previousState,
                folderStates: nextFolderStates,
            };
        });
    }, []);
    // Get the raw settings first so we can collect disposers from the same objects
    const rawSettings = useMemo(() => {
        return chart.getSettings();
    }, [chart]);
    const settings = useFilteredGroupedSettings(rawSettings, searchTerm);

    // Collect and dispose all disposers when the component unmounts
    // Use the same rawSettings that are used for rendering
    useEffect(() => {
        const disposers = collectDisposers(rawSettings);

        // Cleanup function: dispose all collected disposers when dialog closes
        return () => {
            disposers.forEach((disposer) => {
                try {
                    disposer();
                } catch (e) {
                    console.error("Error disposing reaction:", e);
                }
            });
        };
    }, [rawSettings]);

    useEffect(() => {
        chart.settingsDialogState = dialogState;
    }, [chart, dialogState]);

    return (
        <ChartProvider chart={chart}>
            <SettingsSearchContext.Provider value={searchTerm}>
                <SettingsFolderStateContext.Provider value={{ folderStates, setFolderStates }}>
                    <div className={docked ? "w-full" : "w-full max-h-[80vh]"}>
                        <CustomTooltip
                            tooltipText="Start typing to find a setting by name or folder"
                            tooltipProps={{
                                open: searchHintOpen,
                                onOpen: () => setSearchHintOpen(true),
                                onClose: () => setSearchHintOpen(false),
                                placement: "bottom",
                            }}
                        >
                            <Box sx={{ p: 1 }}>
                                <TextField
                                    autoFocus={!docked}
                                    fullWidth
                                    size="small"
                                    variant="outlined"
                                    label="Search Settings by Folder or Name"
                                    value={searchTerm}
                                    onChange={(e) => {
                                        setSearchHintOpen(false);
                                        setSearchTerm(e.target.value);
                                    }}
                                    sx={{ backgroundColor: "transparent" }}
                                    slotProps={{
                                        input: {
                                            endAdornment:
                                                searchTerm.trim().length > 0 ? (
                                                    <InputAdornment position="end">
                                                        <IconButton
                                                            aria-label="clear search"
                                                            onMouseDown={(e) => e.preventDefault()}
                                                            onClick={() => setSearchTerm("")}
                                                        >
                                                            <Clear />
                                                        </IconButton>
                                                    </InputAdornment>
                                                ) : null,
                                        },
                                    }}
                                />
                            </Box>
                        </CustomTooltip>
                        {settings.length === 0 && (
                            <Typography variant="body1" color="text.secondary" sx={{ marginTop: 1, p: 1 }}>
                                {searchTerm.trim().length > 0
                                    ? "No settings match your search."
                                    : "No settings available."}
                            </Typography>
                        )}
                        <Divider sx={{ marginY: 0.75, opacity: 0.6 }} />
                        {settings.map(({ setting, id }) => (
                            <AbstractComponent key={id} props={setting} />
                        ))}
                    </div>
                </SettingsFolderStateContext.Provider>
            </SettingsSearchContext.Provider>
        </ChartProvider>
    );
});
