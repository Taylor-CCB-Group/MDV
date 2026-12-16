import { observer } from "mobx-react-lite";
import { type ReactNode, type SyntheticEvent, useEffect, useRef, useState } from "react";
import { cn } from "@/lib/utils";
import type { InputRef, Partition } from "../computedSpec";
import type {
    GraphViewItem,
    GraphViewModel,
    GraphViewNode,
    GraphViewSourceItem,
    GraphViewTable,
    NodeState,
    SampleState,
} from "../graphView";
import type { GraphViewItemRef } from "../graphViewState";
import type { ParamField, ParamKind } from "../paramFields";

type Select = (item: GraphViewItemRef) => void;

/** How an item is named on its card and in links. */
export function itemTitle(item: GraphViewItem): string {
    if (item.kind === "node") return item.spec.label ?? item.spec.id;
    if (item.kind === "table") return item.name;
    return item.title;
}

/** Which samples a node runs over, short enough for its card: "per sample of cells", or "only A, B". */
export function partitionText(partition: Partition): string {
    const { only } = partition;
    if (!only) return `per sample of ${partition.datasource}`;
    const named = only.slice(0, 3).join(", ");
    return `only ${named}${only.length > 3 ? ` +${only.length - 3} more` : ""}`;
}

type Tone = "idle" | "running" | "done" | "error";

/** A node run per sample, summed over its samples: failed if any failed, running while any runs. */
function samplesSummary(samples: { state: SampleState }[]): { text: string; tone: Tone } {
    const plural = (n: number) => `${n} sample${n === 1 ? "" : "s"}`;
    const count = (kind: SampleState["kind"]) => samples.filter((s) => s.state.kind === kind).length;
    const pulled = samples.length - count("notPulled");
    if (pulled === 0) {
        const kept = samples.filter((s) => s.state.kind === "notPulled" && s.state.kept).length;
        return { text: kept ? `Not pulled · ${plural(kept)} kept` : "Not pulled", tone: "idle" };
    }
    if (count("failed")) return { text: `Failed · ${count("failed")} of ${plural(pulled)}`, tone: "error" };
    if (count("running") || count("waiting")) {
        return { text: `Running · ${count("done")} of ${plural(pulled)} done`, tone: "running" };
    }
    return { text: `Done · ${plural(pulled)}`, tone: "done" };
}

/*
 * The header, chips, sections and help below are styled with Tailwind utilities on the workspace's tokens
 * (`lab-*` in `tailwind-theme.css`); the rest of the graph view is still styled by `graphView.css`, which also
 * sets those tokens when the graph view is shown outside the workspace.
 */

/** A small label on the soft tint: a param value, an input's name, a name in help. */
const tinted = "rounded-sm bg-lab-accent-soft";
const mono = "font-mono text-[12px]";
const prose = "my-1 leading-[1.4]";

/** An op's category, as a chip. */
export function CategoryChip({ category }: { category: string }) {
    return (
        <span className="justify-self-start rounded-full border border-lab-accent/35 px-1.5 text-[10.5px] text-lab-accent">
            {category}
        </span>
    );
}

/** An input's name, as a chip. */
function PortChip({ name }: { name: string }) {
    return <span className={cn(tinted, "mx-1 px-1 font-mono text-[11px]")}>{name}</span>;
}

/** A note after a param's value, such as "default". */
function Tag({ children }: { children: ReactNode }) {
    return (
        <span className="ml-1.5 rounded-sm border border-lab-line-strong px-1 text-[10.5px] text-lab-muted">
            {children}
        </span>
    );
}

/** The inspector's heading: the selected item's name. */
function Title({ children }: { children: ReactNode }) {
    return <h3 className="m-0 text-[16px]">{children}</h3>;
}

/** A foldable part of the inspector, open unless `open` is false. */
function Section({
    title,
    open = true,
    onToggle,
    children,
}: {
    title: string;
    open?: boolean;
    onToggle?: (e: SyntheticEvent<HTMLDetailsElement>) => void;
    children: ReactNode;
}) {
    return (
        <details open={open} onToggle={onToggle} className="border-t border-lab-line-strong pt-1">
            <summary className="mt-1.5 mb-0.5 cursor-pointer text-[11px] uppercase tracking-[0.06em] text-lab-muted">
                {title}
            </summary>
            {children}
        </details>
    );
}

/** Help prose, with `backticked` names (params, inputs) set as code. */
function Prose({ text }: { text: string }) {
    return (
        <p className={prose}>
            {text.split("`").map((part, i) =>
                i % 2 ? (
                    // biome-ignore lint/suspicious/noArrayIndexKey: the parts of one fixed string
                    <code key={i} className={cn(tinted, "px-0.75 text-[11px]")}>
                        {part}
                    </code>
                ) : (
                    part
                ),
            )}
        </p>
    );
}

/**
 * Display maths from LaTeX, rendered by KaTeX, which is loaded the first time any is shown. Until
 * then, or if it can't load, the source is shown as it is.
 */
function MathBlock({ tex }: { tex: string }) {
    const target = useRef<HTMLDivElement>(null);
    const [rendered, setRendered] = useState(false);
    useEffect(() => {
        let live = true;
        setRendered(false);
        Promise.all([import("katex"), import("katex/dist/katex.min.css")])
            .then(([{ default: katex }]) => {
                if (!live || !target.current) return;
                katex.render(tex, target.current, { displayMode: true, throwOnError: false });
                setRendered(true);
            })
            .catch(() => {});
        return () => {
            live = false;
        };
    }, [tex]);
    return (
        <>
            <div ref={target} data-math className="my-1.5 block overflow-x-auto" hidden={!rendered} />
            {!rendered && (
                <code data-math className={cn("my-1.5 block overflow-x-auto", mono)}>
                    {tex}
                </code>
            )}
        </>
    );
}

/** An op's help, folded; its maths (and so KaTeX) mounts only once Help is first opened. Keyed by node, so each node starts folded. */
function HelpSection({ detail, math }: { detail?: string; math?: string }) {
    const [opened, setOpened] = useState(false);
    return (
        <Section title="Help" open={false} onToggle={(e) => e.currentTarget.open && setOpened(true)}>
            {detail && <Prose text={detail} />}
            {math && opened && <MathBlock tex={math} />}
        </Section>
    );
}

/** One line for a node's state, short enough for its card. */
export function stateBadge(state: NodeState): { text: string; tone: Tone } {
    switch (state.kind) {
        case "perSample":
            return samplesSummary(state.samples);
        case "notPulled":
            return { text: "Not pulled", tone: "idle" };
        case "waiting":
            return { text: "Waiting", tone: "running" };
        case "running":
            return {
                text: state.progress ? `Running · ${state.progress.done} of ${state.progress.total}` : "Running",
                tone: "running",
            };
        case "done":
            return { text: "Done", tone: "done" };
        case "failed":
            return { text: "Failed", tone: "error" };
        case "cantRun":
            return { text: "Can't run", tone: "error" };
    }
}

/** A node's state in full, for the inspector: what it's doing, or why it isn't. */
export function stateText(state: NodeState): string {
    const stale = " The result shown is for its previous params or inputs.";
    switch (state.kind) {
        case "notPulled":
            return `Not pulled: a node computes only while a view uses its table or a layer draws it.${state.kept ? " Its last result is kept." : ""}`;
        case "waiting":
            return "Waiting for its inputs.";
        case "running": {
            const p = state.progress;
            const progress = p ? ` · ${p.phase ? `${p.phase} ` : ""}${p.done} of ${p.total}` : "";
            return `Running${progress}.${state.stale ? stale : ""}`;
        }
        case "done":
            return "Done.";
        case "failed":
            return `Failed: ${state.error}${state.stale ? stale : ""}`;
        case "cantRun":
            return `Can't run here: ${state.message}`;
        case "perSample":
            return state.samples.length
                ? `${samplesSummary(state.samples).text}.`
                : "Not pulled: a sample computes only while a layer draws its region or a view uses its table.";
    }
}

const json = (v: unknown) => (typeof v === "string" ? v : JSON.stringify(v));

/** Draws one param's value. V4 replaces these, kind by kind, with editors. */
export type ParamRenderer = (props: { field: ParamField }) => ReactNode;

const Scalar: ParamRenderer = ({ field }) =>
    field.value === undefined ? (
        <span className="gv-muted">unset</span>
    ) : (
        <span className="gv-mono">{json(field.value)}</span>
    );

/** The read-only renderers, by param kind. */
export const readOnlyParamRenderers: Record<ParamKind, ParamRenderer> = {
    number: Scalar,
    integer: Scalar,
    string: Scalar,
    enum: Scalar,
    // a stored value the schema refuses keeps the schema's kind, but is shown as it was stored
    boolean: ({ field }) =>
        typeof field.value === "boolean" ? <span>{field.value ? "yes" : "no"}</span> : <Scalar field={field} />,
    array: ({ field }) =>
        Array.isArray(field.value) ? (
            <span className="inline-flex flex-wrap gap-1">
                {field.value.map((v, i) => (
                    // biome-ignore lint/suspicious/noArrayIndexKey: values may repeat; their order is what identifies them
                    <span key={i} className={cn(tinted, "px-1.25", mono)}>
                        {json(v)}
                    </span>
                ))}
            </span>
        ) : (
            <Scalar field={field} />
        ),
    record: ({ field }) => <Entries value={field.value} />,
    object: ({ field }) => <Entries value={field.value} />,
    other: Scalar,
};

function Entries({ value }: { value: unknown }) {
    if (!value || typeof value !== "object") return <span className="gv-mono">{json(value)}</span>;
    const entries = Object.entries(value);
    if (!entries.length) return <span className="gv-muted">none</span>;
    return (
        <dl className="gv-entries">
            {entries.map(([k, v]) => (
                <div key={k}>
                    <dt className="gv-mono">{k}</dt>
                    <dd className="gv-mono">{json(v)}</dd>
                </div>
            ))}
        </dl>
    );
}

/** A node's params as fields, each drawn by the renderer for its kind. */
export function ParamList({
    fields,
    renderers = readOnlyParamRenderers,
}: {
    fields: ParamField[];
    renderers?: Record<ParamKind, ParamRenderer>;
}) {
    if (!fields.length) return <div className="gv-muted">None</div>;
    return (
        <dl className="gv-params">
            {fields.map((field) => {
                const Render = renderers[field.kind];
                return (
                    <div key={field.key}>
                        <dt>{field.key}</dt>
                        <dd>
                            <Render field={field} />
                            {field.fromDefault && <Tag>default</Tag>}
                            {field.unknown && <Tag>not in the op's schema</Tag>}
                        </dd>
                    </div>
                );
            })}
        </dl>
    );
}

/** What a host ref reads, in words: the fields beyond the item it names. */
/**
 * How an input reads what it names. Under a node run per sample (`partition`), what it reads from
 * the partition's datasource is that sample's: its rows, and its frame unless the ref fixes a region.
 */
export function describeRef(ref: InputRef, partition?: Partition): string {
    const each = (datasource: string) => (partition?.datasource === datasource ? ", each sample's" : "");
    switch (ref.kind) {
        case "column":
            return `column ${json(ref.field)} of ${ref.datasource}${each(ref.datasource)}`;
        case "columns":
            return `columns ${ref.fields.map(json).join(", ")} of ${ref.datasource}${each(ref.datasource)}`;
        case "rows":
            return `rows of ${ref.datasource}: ${typeof ref.rows === "string" ? ref.rows : `gate ${ref.rows.gate}`}${each(ref.datasource)}`;
        case "domain":
            return `${domainText(ref.ref)} of ${ref.datasource}`;
        case "frame": {
            const scale = ref.micrometresPerUnit === undefined ? "" : `, ${ref.micrometresPerUnit} µm per unit`;
            return `frame of ${ref.datasource}${ref.region ? `, region ${ref.region}` : each(ref.datasource)}${scale}`;
        }
        case "image":
            return ref.region ? `image ${ref.element} in ${ref.region}` : `image ${ref.element}, each sample's`;
        case "raster":
            return `channel ${ref.channel} of ${ref.element} in ${ref.region}${ref.level === undefined ? "" : `, level ${ref.level}`}, as earlier MDVs saved it`;
        case "regions":
            return `shapes ${ref.element} in ${ref.region}`;
        case "node":
            return ref.port ? `port ${ref.port} of ${ref.node}` : `output of ${ref.node}`;
    }
}

function domainText(ref: Extract<InputRef, { kind: "domain" }>["ref"]): string {
    switch (ref.kind) {
        case "selection":
            return `selection of chart ${ref.chartId}`;
        case "gate":
            return `gate ${ref.gateId}`;
        case "region":
            return ref.region ? `region ${ref.region}` : "region";
    }
}

function partitionOf(model: GraphViewModel, node: string): Partition | undefined {
    const item = model.byKey.get(`node:${node}`);
    return item?.kind === "node" ? item.spec.partition : undefined;
}

function Link({ model, itemKey, onSelect }: { model: GraphViewModel; itemKey: string; onSelect: Select }) {
    const item = model.byKey.get(itemKey);
    if (!item) return <span className="gv-mono">{itemKey}</span>;
    return (
        <button type="button" className="gv-link" onClick={() => onSelect({ key: item.key })}>
            {itemTitle(item)}
        </button>
    );
}

function NodeInspector({ model, node, onSelect }: { model: GraphViewModel; node: GraphViewNode; onSelect: Select }) {
    const { spec, op } = node;
    const table = model.edges.find((e) => e.from === node.key && e.label === "writes")?.to;
    const badge = stateBadge(node.state);
    return (
        <>
            <Title>{itemTitle(node)}</Title>
            {spec.label && <div className={cn(mono, "text-lab-muted")}>{spec.id}</div>}
            <div className="my-0.5 flex flex-wrap items-center gap-1.5">
                {op && <span className="font-semibold">{op.label}</span>}
                <CategoryChip category={node.category} />
            </div>
            <div className={mono}>
                {spec.op} v{spec.opVersion}
            </div>
            {op?.describe && <p className={prose}>{op.describe}</p>}
            {node.olderVersion !== undefined && op && (
                <div className="gv-muted">
                    Saved with version {node.olderVersion} of its op; this MDV runs version {op.version}.
                </div>
            )}
            {spec.partition && (
                <div className="gv-muted">
                    Runs once per sample of {spec.partition.datasource}
                    {spec.partition.only && `: ${partitionText(spec.partition)}`}
                </div>
            )}
            <div className={`gv-status gv-${badge.tone}`}>{stateText(node.state)}</div>
            {node.state.kind === "perSample" && node.state.samples.length > 0 && (
                <ul className="gv-links" aria-label="Samples">
                    {node.state.samples.map(({ sample, state }) => (
                        <li key={sample}>
                            <span className="gv-mono">{sample}</span>{" "}
                            <span className={`gv-status gv-${stateBadge(state).tone}`}>{stateText(state)}</span>
                        </li>
                    ))}
                </ul>
            )}
            {(op?.help?.detail || op?.help?.math) && (
                <HelpSection key={node.spec.id} detail={op.help.detail} math={op.help.math} />
            )}
            <Section title="Inputs">
                {node.inputs.length ? (
                    <ul className="gv-links">
                        {node.inputs.map((input) => (
                            <li key={input.name}>
                                <PortChip name={input.name} />
                                {input.port?.label && input.port.label !== input.name && (
                                    <span className="gv-port-label"> {input.port.label}</span>
                                )}
                                {" ← "}
                                <Link model={model} itemKey={input.from} onSelect={onSelect} />
                                <span className="gv-muted"> · {describeRef(input.ref, spec.partition)}</span>
                                {input.port?.describe && (
                                    <div className="gv-muted gv-port-help">{input.port.describe}</div>
                                )}
                            </li>
                        ))}
                    </ul>
                ) : (
                    <div className="gv-muted">None</div>
                )}
            </Section>
            <Section title="Params">
                <ParamList fields={node.params} />
            </Section>
            <Section title="Output">
                {table ? (
                    <div>
                        writes <Link model={model} itemKey={table} onSelect={onSelect} />
                    </div>
                ) : (
                    <div className="gv-muted">
                        {spec.output.kind === "value" ? `a ${spec.output.type} value` : spec.output.kind}
                    </div>
                )}
            </Section>
        </>
    );
}

function tableStatus(table: GraphViewTable): string {
    const b = table.binding;
    if (!b) return "Not held in this view: it's computed only while a view uses it or a layer draws it.";
    const rows = b.rows === undefined ? "" : ` · ${b.rows.toLocaleString()} rows`;
    if (b.status === "computing") return `Computing${rows}`;
    if (b.status === "error") return `Failed: ${b.error ?? "unknown error"}${rows}`;
    return `Ready${rows}`;
}

function TableInspector({
    model,
    table,
    onSelect,
}: {
    model: GraphViewModel;
    table: GraphViewTable;
    onSelect: Select;
}) {
    const tone = table.binding?.status === "error" ? "error" : table.binding?.status === "ready" ? "done" : "idle";
    return (
        <>
            <Title>{table.name}</Title>
            <div className="gv-muted">
                Derived table · key <span className="gv-mono">{table.keyColumn}</span>
            </div>
            <div className={`gv-status gv-${tone}`}>{tableStatus(table)}</div>
            <Section title="Columns">
                <ul className="gv-links">
                    {table.columns.map((c) => (
                        <li key={c.field}>
                            <span className="gv-mono">{c.field}</span>
                            {" ← "}
                            <Link model={model} itemKey={`node:${c.node}`} onSelect={onSelect} />
                        </li>
                    ))}
                </ul>
            </Section>
        </>
    );
}

const SOURCE_KIND: Record<GraphViewSourceItem["source"], string> = {
    datasource: "Datasource",
    image: "Image or labels element",
    shapes: "Shapes element",
};

function SourceInspector({
    model,
    source,
    onSelect,
}: {
    model: GraphViewModel;
    source: GraphViewSourceItem;
    onSelect: Select;
}) {
    return (
        <>
            <Title>{source.title}</Title>
            <div className="gv-muted">
                {SOURCE_KIND[source.source]}
                {source.region && ` in ${source.region}`}
                {source.eachSample && ", each sample's"}
            </div>
            <Section title="Read by">
                <ul className="gv-links">
                    {source.reads.map((r) => (
                        <li key={`${r.node}\0${r.input}`}>
                            <Link model={model} itemKey={`node:${r.node}`} onSelect={onSelect} />
                            <PortChip name={r.input} />
                            <span className="gv-muted"> · {describeRef(r.ref, partitionOf(model, r.node))}</span>
                        </li>
                    ))}
                </ul>
            </Section>
        </>
    );
}

/** The inspector for the selected item: a node, a table or a source. */
export const GraphViewInspector = observer(function GraphViewInspector({
    model,
    item,
    onSelect,
}: {
    model: GraphViewModel;
    item: GraphViewItem | undefined;
    onSelect: Select;
}) {
    if (!item) {
        return (
            <div className="gv-muted">
                Select a node, table or source. What's saved is how each table is made, not its rows.
            </div>
        );
    }
    return (
        <div className="gv-inspector">
            {item.kind === "node" && <NodeInspector model={model} node={item} onSelect={onSelect} />}
            {item.kind === "table" && <TableInspector model={model} table={item} onSelect={onSelect} />}
            {item.kind === "source" && <SourceInspector model={model} source={item} onSelect={onSelect} />}
        </div>
    );
});
