import { observer } from "mobx-react-lite";
import { type ReactNode, useEffect, useState } from "react";
import { z } from "zod";
import { type ComputedNodeSpec, type InputRef, outputTable } from "../computedSpec";
import type { ComputedGraphRuntime } from "../graphRuntime";
import { editNodeParams } from "../nodeEdits";
import { type ChannelRef, channelKey, type ImageRead, ImageReadSchema } from "../ops/zonalStats";
import type { ParamField } from "../paramFields";
import { AcquiredAreaToggle, ChannelChecklist, LevelPicker } from "./ImageReadPickers";

/**
 * Editors for a node's params in the graph view's inspector, chosen by the field's `.meta()`
 * widget, else by its kind. Every edit goes through `editNodeParams`, so the op's schema and the
 * graph check it; a refused edit changes nothing and its reason shows beside the field.
 */

type EditorProps = {
    field: ParamField;
    /** What the field is called: its `.meta()` label, else its key. */
    label: string;
    spec: ComputedNodeSpec;
    runtime: ComputedGraphRuntime;
    /** Edit the field's value; refused edits show their reason. Whether it was applied. */
    apply(value: unknown): boolean;
    /** Say why a value can't be applied, without trying it; with no reason, clear what was said. */
    refuse(error: string | undefined): void;
};
type Editor = (props: EditorProps) => ReactNode;

/** A typed value: applied on Enter or when the field loses focus, so a long run isn't restarted per keystroke. */
function useDraft(value: unknown) {
    const shown = value === undefined ? "" : String(value);
    const [draft, setDraft] = useState(shown);
    const [from, setFrom] = useState(shown);
    // the node changed (another edit, an undo elsewhere): show what it holds now
    if (from !== shown) {
        setFrom(shown);
        setDraft(shown);
    }
    // `reset` shows the value again: clearing a field to its default may not change what it holds
    return { draft, setDraft, changed: draft !== shown, reset: () => setDraft(shown) };
}

/** Whether a field may be left out: optional, or with a default it then takes. */
const omittable = (field: ParamField) => field.schema !== undefined && z.safeParse(field.schema, undefined).success;

const NumberEditor: Editor = ({ field, label, apply, refuse }) => {
    const { draft, setDraft, changed, reset } = useDraft(field.value);
    const commit = () => {
        if (!changed) return;
        const v = Number(draft);
        // emptied: an optional number goes back to being left out (a patch grid's stride, say),
        // showing the default it then takes
        if (draft.trim() === "" && omittable(field)) {
            if (apply(undefined)) reset();
        } else if (draft.trim() === "" || !Number.isFinite(v)) refuse(`${label}: enter a number`);
        else apply(v);
    };
    return (
        <span className="gv-editor">
            <input
                type="number"
                className="gv-input"
                aria-label={label}
                value={draft}
                min={field.min}
                max={field.max}
                step={field.meta.step ?? (field.kind === "integer" ? 1 : "any")}
                onChange={(e) => {
                    setDraft(e.target.value);
                    refuse(undefined);
                }}
                onBlur={commit}
                onKeyDown={(e) => e.key === "Enter" && commit()}
            />
            {field.meta.units && <span className="gv-muted">{field.meta.units}</span>}
        </span>
    );
};

const StringEditor: Editor = ({ field, label, apply, refuse }) => {
    const { draft, setDraft, changed } = useDraft(field.value);
    const commit = () => changed && apply(draft);
    return (
        <input
            type="text"
            className="gv-input"
            aria-label={label}
            value={draft}
            onChange={(e) => {
                setDraft(e.target.value);
                refuse(undefined);
            }}
            onBlur={commit}
            onKeyDown={(e) => e.key === "Enter" && commit()}
        />
    );
};

const BooleanEditor: Editor = ({ field, label, apply }) => (
    <input
        type="checkbox"
        aria-label={label}
        checked={field.value === true}
        onChange={(e) => apply(e.target.checked)}
    />
);

const EnumEditor: Editor = ({ field, label, apply }) => {
    const options = field.options ?? [];
    return (
        <select
            className="gv-input"
            aria-label={label}
            value={String(field.value ?? "")}
            onChange={(e) => apply(options.find((o) => String(o) === e.target.value))}
        >
            {options.map((o) => (
                <option key={String(o)} value={String(o)}>
                    {String(o)}
                </option>
            ))}
        </select>
    );
};

/** A list ticked from options: in the order ticked, as a list param keeps it. */
function Checklist({
    label,
    options,
    value,
    onChange,
}: {
    label: string;
    options: readonly (string | number)[];
    value: readonly unknown[];
    onChange(next: unknown[]): void;
}) {
    if (!options.length) return <span className="gv-muted">nothing to pick from</span>;
    return (
        <fieldset className="gv-checklist" aria-label={label}>
            {options.map((o) => (
                <label key={String(o)} className="gv-check">
                    <input
                        type="checkbox"
                        checked={value.includes(o)}
                        onChange={(e) => onChange(e.target.checked ? [...value, o] : value.filter((v) => v !== o))}
                    />
                    <span className="gv-mono">{String(o)}</span>
                </label>
            ))}
        </fieldset>
    );
}

const asList = (v: unknown): unknown[] => (Array.isArray(v) ? v : []);

const EnumListEditor: Editor = ({ field, label, apply }) => (
    <Checklist label={label} options={field.options ?? []} value={asList(field.value)} onChange={apply} />
);

/** A checkbox that is ticked, unticked, or partly ticked (`"some"`). */
function TriCheck({ label, state, onChange }: { label: string; state: boolean | "some"; onChange(on: boolean): void }) {
    return (
        <label className="gv-check">
            <input
                type="checkbox"
                checked={state === true}
                ref={(el) => {
                    if (el) el.indeterminate = state === "some";
                }}
                onChange={(e) => onChange(e.target.checked)}
            />
            <span className="gv-mono">{label}</span>
        </label>
    );
}

/** A column as `<group>_<statistic>`: zonal statistics' `<image>_<channel>_<stat>`, say. */
const splitColumn = (c: string) => {
    const at = c.lastIndexOf("_");
    return { group: c.slice(0, at), stat: c.slice(at + 1) };
};

const unique = (xs: string[]) => [...new Set(xs)];

/**
 * Columns picked by statistic and by group (a channel, for zonal statistics), the picked
 * columns being every picked group's picked statistics; each column can still be picked alone.
 * A statistic only some picked groups have is partly ticked; ticking it fills it in.
 */
function GroupedColumns({
    label,
    columns,
    value,
    onChange,
}: {
    label: string;
    columns: string[];
    value: string[];
    onChange(next: string[]): void;
}) {
    const split = columns.map((c) => ({ c, ...splitColumn(c) }));
    const groups = unique(split.map((x) => x.group));
    const stats = unique(split.map((x) => x.stat));
    const picked = new Set(value);
    const pickedGroups = new Set(split.filter((x) => picked.has(x.c)).map((x) => x.group));
    const pickedStats = new Set(split.filter((x) => picked.has(x.c)).map((x) => x.stat));
    // kept in the table's order; a column no longer offered stays at the end until unticked
    const ordered = (next: Set<string>) => [
        ...columns.filter((c) => next.has(c)),
        ...value.filter((v) => !columns.includes(v) && next.has(v)),
    ];
    const state = (cells: string[]): boolean | "some" => {
        const n = cells.filter((c) => picked.has(c)).length;
        return n === 0 ? false : n === cells.length ? true : "some";
    };
    const set = (cells: string[], on: boolean) => {
        const next = new Set(value);
        for (const c of cells) {
            if (on) next.add(c);
            else next.delete(c);
        }
        onChange(ordered(next));
    };
    // a statistic for the groups picked, or for every group when none is
    const ofStat = (stat: string) =>
        split.filter((x) => x.stat === stat && (!pickedGroups.size || pickedGroups.has(x.group))).map((x) => x.c);
    const ofGroup = (group: string) =>
        split.filter((x) => x.group === group && (!pickedStats.size || pickedStats.has(x.stat))).map((x) => x.c);
    const missing = value.filter((v) => !columns.includes(v));
    return (
        <div className="gv-grouped">
            <fieldset className="gv-checklist" aria-label={`${label}: statistics`}>
                {stats.map((stat) => (
                    <TriCheck
                        key={stat}
                        label={stat}
                        state={pickedGroups.size ? state(ofStat(stat)) : false}
                        onChange={(on) =>
                            set(on ? ofStat(stat) : split.filter((x) => x.stat === stat).map((x) => x.c), on)
                        }
                    />
                ))}
            </fieldset>
            <fieldset className="gv-checklist" aria-label={`${label}: channels`}>
                {groups.map((group) => (
                    <TriCheck
                        key={group}
                        label={group}
                        state={pickedStats.size ? state(ofGroup(group)) : false}
                        onChange={(on) =>
                            set(on ? ofGroup(group) : split.filter((x) => x.group === group).map((x) => x.c), on)
                        }
                    />
                ))}
            </fieldset>
            <details className="gv-each">
                <summary>
                    Each column ({value.length} of {columns.length})
                </summary>
                <Checklist
                    label={`${label}: each column`}
                    options={[...columns, ...missing]}
                    value={value}
                    onChange={(next) => onChange(next.filter((v) => typeof v === "string"))}
                />
            </details>
        </div>
    );
}

/**
 * `columns`: columns of the tables the node reads whole, through `node` edges with no port,
 * less those it already reads through a port edge (an anchor screen's anchor). Columns named
 * `<group>_<statistic>` are picked by statistic and group.
 */
const ColumnsWidget: Editor = ({ field, label, spec, runtime, apply }) => {
    const byPort = new Set(
        Object.values(spec.inputs).flatMap((ref) => (ref.kind === "node" && ref.port ? [ref.port] : [])),
    );
    const columns = Object.values(spec.inputs)
        .flatMap((ref) => {
            const from = ref.kind === "node" && !ref.port ? runtime.spec(ref.node) : undefined;
            return (from && outputTable(from)?.columns.map((c) => c.field)) ?? [];
        })
        .filter((c) => !byPort.has(c));
    const value = asList(field.value).filter((v) => typeof v === "string");
    const split = columns.map(splitColumn);
    const grouped =
        columns.length > 1 &&
        split.every((x) => x.group && x.stat) &&
        unique(split.map((x) => x.group)).length < columns.length;
    if (grouped) return <GroupedColumns label={label} columns={columns} value={value} onChange={apply} />;
    // a column chosen before but no longer offered stays listed, so it can be unticked
    const missing = value.filter((v) => !columns.includes(v));
    return <Checklist label={label} options={[...columns, ...missing]} value={value} onChange={apply} />;
};

type ImageInfo = { channels: readonly (string | undefined)[]; levelCount: number };

type ImageSample = { sample: string; datasource: string };

/**
 * The sample whose image the inspector lists, for a node run per sample reading an image with no
 * region: the one sample it covers, else the first it has computed. Observable (through
 * `sampleRuns`), so read it in an observer.
 */
function inspectedSample(runtime: ComputedGraphRuntime, spec: ComputedNodeSpec): ImageSample | undefined {
    const p = spec.partition;
    if (!p) return undefined;
    const sample =
        p.only?.[0] ??
        runtime
            .sampleRuns(spec.id)
            .map(([s]) => s)
            .sort()[0];
    return sample === undefined ? undefined : { sample, datasource: p.datasource };
}

/** Why a region-less image's channels can't be listed yet: no sample to read them from. */
const NO_SAMPLE = "It's read per sample: its channels are listed once a sample has been computed.";

/** What `ref` declares, read once per image (for `at`'s sample where it names no region); undefined while it loads. */
type ImageInfoState = { key: string; info?: ImageInfo; error?: string; waiting?: string };

function useImageInfo(
    runtime: ComputedGraphRuntime,
    ref: InputRef | undefined,
    at: ImageSample | undefined,
): ImageInfoState {
    const perSample = ref?.kind === "image" && ref.region === undefined;
    const key = ref?.kind === "image" ? `${ref.region ?? at?.sample}\0${ref.element}` : "";
    const [state, setState] = useState<ImageInfoState>({ key: "" });
    // the ref is identified by its key
    // biome-ignore lint/correctness/useExhaustiveDependencies: a new ref object with the same key is the same image
    useEffect(() => {
        if (ref?.kind !== "image" || (perSample && !at)) return;
        const abort = new AbortController();
        runtime.describeImage(ref, perSample ? at : undefined, abort.signal).then(
            (info) => !abort.signal.aborted && setState({ key, info }),
            (e) => !abort.signal.aborted && setState({ key, error: e instanceof Error ? e.message : String(e) }),
        );
        return () => abort.abort();
    }, [runtime, key]);
    if (perSample && !at) return { key, waiting: NO_SAMPLE };
    return state.key === key ? state : { key };
}

/** The image read by each port of an `images` param, parsed. */
function imageReads(value: unknown): [string, ImageRead][] {
    const out: [string, ImageRead][] = [];
    if (!value || typeof value !== "object") return out;
    for (const [port, read] of Object.entries(value)) {
        const parsed = ImageReadSchema.safeParse(read);
        if (parsed.success) out.push([port, parsed.data]);
    }
    return out;
}

/** One image's read: channels by OME label and acquired area; the mask and per-channel settings shown. */
const ImageReadEditor = observer(function ImageReadEditor({
    port,
    read,
    spec,
    runtime,
    onChange,
}: {
    port: string;
    read: ImageRead;
    spec: ComputedNodeSpec;
    runtime: ComputedGraphRuntime;
    onChange(read: ImageRead): void;
}) {
    const ref = spec.inputs[port];
    const { info, error, waiting } = useImageInfo(runtime, ref, inspectedSample(runtime, spec));
    const toggle = (channel: ChannelRef, on: boolean) => {
        const channels = on ? [...read.channels, channel] : read.channels.filter((c) => c !== channel);
        // what was set for a channel no longer read goes with it
        const kept = new Set(channels.map(channelKey));
        const keep = <T,>(r: Record<string, T>) => Object.fromEntries(Object.entries(r).filter(([c]) => kept.has(c)));
        onChange({ ...read, channels, support: keep(read.support), valid: keep(read.valid) });
    };
    const settings = [
        read.mask ? `mask: ${read.mask} (picked in the layer's settings)` : "",
        Object.keys(read.support).length ? `support set for ${Object.keys(read.support).join(", ")}` : "",
        Object.keys(read.valid).length ? `valid values set for ${Object.keys(read.valid).join(", ")}` : "",
    ].filter(Boolean);
    return (
        <div className="gv-image-read">
            <div className="gv-mono">{ref?.kind === "image" ? ref.element : port}</div>
            {error && <div className="gv-muted">Can't read the image's channels: {error}</div>}
            {waiting && <div className="gv-muted">{waiting}</div>}
            <ChannelChecklist
                id={`${spec.id}-${port}-channels`}
                labels={info?.channels ?? read.channels.map((c) => (typeof c === "string" ? c : undefined))}
                value={read.channels}
                onToggle={toggle}
                disabled={!info}
            />
            <AcquiredAreaToggle value={read.acquiredArea} onChange={(on) => onChange({ ...read, acquiredArea: on })} />
            {settings.map((s) => (
                <div key={s} className="gv-muted">
                    {s}
                </div>
            ))}
        </div>
    );
});

/** `imageRead`: what a node reads of each image, by port. */
const ImageReadWidget: Editor = ({ field, spec, runtime, apply }) => {
    const reads = imageReads(field.value);
    return (
        <div className="gv-image-reads">
            {reads.map(([port, read]) => (
                <ImageReadEditor
                    key={port}
                    port={port}
                    read={read}
                    spec={spec}
                    runtime={runtime}
                    onChange={(next) => apply(Object.fromEntries(reads.map(([p, r]) => [p, p === port ? next : r])))}
                />
            ))}
        </div>
    );
};

/** The image inputs a node reads pixels of: those its `images` param names, else all of them. */
function readImages(spec: ComputedNodeSpec): InputRef | undefined {
    const named = spec.params.images && typeof spec.params.images === "object" ? Object.keys(spec.params.images) : [];
    const ports = named.length ? named : Object.keys(spec.inputs);
    return ports.map((p) => spec.inputs[p]).find((r) => r?.kind === "image");
}

/** `pyramidLevel`: a level the node's image has; above 0, a coarse preview. */
const PyramidLevelWidget: Editor = (props) => <PyramidLevel {...props} />;

const PyramidLevel = observer(function PyramidLevel({ field, spec, runtime, apply }: EditorProps) {
    const { info } = useImageInfo(runtime, readImages(spec), inspectedSample(runtime, spec));
    const level = typeof field.value === "number" ? field.value : 0;
    return (
        <LevelPicker
            id={`${spec.id}-level`}
            levelCounts={[info?.levelCount ?? level + 1]}
            value={level}
            onChange={apply}
        />
    );
});

/** MDV's widgets, by the name a param's `.meta().widget` gives; an unknown name falls back to the kind's editor. */
const WIDGETS: Record<string, Editor> = {
    imageRead: ImageReadWidget,
    pyramidLevel: PyramidLevelWidget,
    columns: ColumnsWidget,
};

function editorFor(field: ParamField): Editor | undefined {
    if (!field.editable) return undefined;
    const widget = field.meta.widget && WIDGETS[field.meta.widget];
    if (widget) return widget;
    switch (field.kind) {
        case "number":
        case "integer":
            return NumberEditor;
        case "string":
            return StringEditor;
        case "boolean":
            return BooleanEditor;
        case "enum":
            return EnumEditor;
        case "array":
            return field.options ? EnumListEditor : undefined;
        default:
            return undefined;
    }
}

/**
 * A node's params, each with its editor where it can be edited and its read-only renderer where
 * it can't. Mount one per node (key it by the node's id), so a field's error belongs to its node.
 */
export const EditableParams = observer(function EditableParams({
    runtime,
    spec,
    fields,
    readOnly,
}: {
    runtime: ComputedGraphRuntime;
    spec: ComputedNodeSpec;
    fields: ParamField[];
    /** How a field that can't be edited is drawn. */
    readOnly(field: ParamField): ReactNode;
}) {
    const [errors, setErrors] = useState<Record<string, string | undefined>>({});
    if (!fields.length) return <div className="gv-muted">None</div>;
    const setError = (key: string, error: string | undefined) => setErrors((e) => ({ ...e, [key]: error }));
    return (
        <dl className="gv-params">
            {fields.map((field) => {
                const Edit = editorFor(field);
                const label = field.meta.label ?? field.key;
                const error = errors[field.key];
                return (
                    <div key={field.key}>
                        <dt title={field.meta.label ? field.key : undefined}>{label}</dt>
                        <dd>
                            {Edit ? (
                                <Edit
                                    field={field}
                                    label={label}
                                    spec={spec}
                                    runtime={runtime}
                                    apply={(value) => {
                                        const r = editNodeParams(runtime, spec.id, { [field.key]: value });
                                        setError(field.key, r.ok ? undefined : r.error);
                                        return r.ok;
                                    }}
                                    refuse={(e) => setError(field.key, e)}
                                />
                            ) : (
                                readOnly(field)
                            )}
                            {field.fromDefault && <span className="gv-tag">default</span>}
                            {field.unknown && <span className="gv-tag">not in the op's schema</span>}
                            {field.meta.help && <div className="gv-muted gv-help">{field.meta.help}</div>}
                            {error && (
                                <div role="alert" className="gv-field-error">
                                    {error}
                                </div>
                            )}
                        </dd>
                    </div>
                );
            })}
        </dl>
    );
});
