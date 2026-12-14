import { observer } from "mobx-react-lite";
import type { ReactNode } from "react";
import type { InputRef } from "../computedSpec";
import type {
    GraphViewItem,
    GraphViewModel,
    GraphViewNode,
    GraphViewSourceItem,
    GraphViewTable,
    NodeState,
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

/** One line for a node's state, short enough for its card. */
export function stateBadge(state: NodeState): { text: string; tone: "idle" | "running" | "done" | "error" } {
    switch (state.kind) {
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
    boolean: ({ field }) =>
        field.value === undefined ? <Scalar field={field} /> : <span>{field.value ? "yes" : "no"}</span>,
    array: ({ field }) =>
        Array.isArray(field.value) ? (
            <span className="gv-chips">
                {field.value.map((v, i) => (
                    // biome-ignore lint/suspicious/noArrayIndexKey: values may repeat; their order is what identifies them
                    <span key={i} className="gv-chip gv-mono">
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
                            {field.fromDefault && <span className="gv-tag">default</span>}
                            {!field.schema && <span className="gv-tag">not in the op's schema</span>}
                        </dd>
                    </div>
                );
            })}
        </dl>
    );
}

/** What a host ref reads, in words: the fields beyond the item it names. */
export function describeRef(ref: InputRef): string {
    switch (ref.kind) {
        case "column":
            return `column ${json(ref.field)} of ${ref.datasource}`;
        case "columns":
            return `columns ${ref.fields.map(json).join(", ")} of ${ref.datasource}`;
        case "rows":
            return `rows of ${ref.datasource}: ${typeof ref.rows === "string" ? ref.rows : `gate ${ref.rows.gate}`}`;
        case "domain":
            return `${ref.ref.kind} of ${ref.datasource}`;
        case "frame":
            return `frame of ${ref.datasource}${ref.region ? `, region ${ref.region}` : ""}`;
        case "image":
            return `image ${ref.element} in ${ref.region}`;
        case "raster":
            return `channel ${ref.channel} of ${ref.element} in ${ref.region}, as earlier MDVs saved it`;
        case "regions":
            return `shapes ${ref.element} in ${ref.region}`;
        case "node":
            return ref.port ? `port ${ref.port} of ${ref.node}` : `output of ${ref.node}`;
    }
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
            <h3 className="gv-title">{itemTitle(node)}</h3>
            {spec.label && <div className="gv-muted gv-mono">{spec.id}</div>}
            <div className="gv-mono">
                {spec.op} v{spec.opVersion}
            </div>
            {node.olderVersion !== undefined && op && (
                <div className="gv-muted">
                    Saved with version {node.olderVersion} of its op; this MDV runs version {op.version}.
                </div>
            )}
            <div className={`gv-status gv-${badge.tone}`}>{stateText(node.state)}</div>
            <details open className="gv-section">
                <summary>Inputs</summary>
                {node.inputs.length ? (
                    <ul className="gv-links">
                        {node.inputs.map((input) => (
                            <li key={input.name}>
                                <span className="gv-port">{input.name}</span>
                                {" ← "}
                                <Link model={model} itemKey={input.from} onSelect={onSelect} />
                                <span className="gv-muted"> · {describeRef(input.ref)}</span>
                            </li>
                        ))}
                    </ul>
                ) : (
                    <div className="gv-muted">None</div>
                )}
            </details>
            <details open className="gv-section">
                <summary>Params</summary>
                <ParamList fields={node.params} />
            </details>
            <details open className="gv-section">
                <summary>Output</summary>
                {table ? (
                    <div>
                        writes <Link model={model} itemKey={table} onSelect={onSelect} />
                    </div>
                ) : (
                    <div className="gv-muted">
                        {spec.output.kind === "value" ? `a ${spec.output.type} value` : spec.output.kind}
                    </div>
                )}
            </details>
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
            <h3 className="gv-title">{table.name}</h3>
            <div className="gv-muted">
                Derived table · key <span className="gv-mono">{table.keyColumn}</span>
            </div>
            <div className={`gv-status gv-${tone}`}>{tableStatus(table)}</div>
            <details open className="gv-section">
                <summary>Columns</summary>
                <ul className="gv-links">
                    {table.columns.map((c) => (
                        <li key={c.field}>
                            <span className="gv-mono">{c.field}</span>
                            {" ← "}
                            <Link model={model} itemKey={`node:${c.node}`} onSelect={onSelect} />
                        </li>
                    ))}
                </ul>
            </details>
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
            <h3 className="gv-title">{source.title}</h3>
            <div className="gv-muted">
                {SOURCE_KIND[source.source]}
                {source.region && ` in ${source.region}`}
            </div>
            <details open className="gv-section">
                <summary>Read by</summary>
                <ul className="gv-links">
                    {source.reads.map((r) => (
                        <li key={`${r.node}\0${r.input}`}>
                            <Link model={model} itemKey={`node:${r.node}`} onSelect={onSelect} />
                            <span className="gv-port">{r.input}</span>
                            <span className="gv-muted"> · {describeRef(r.ref)}</span>
                        </li>
                    ))}
                </ul>
            </details>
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
