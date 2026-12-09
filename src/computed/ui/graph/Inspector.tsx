import {
    Alert,
    Button,
    Checkbox,
    FormControl,
    FormControlLabel,
    InputLabel,
    MenuItem,
    Select,
    TextField,
    Typography,
} from "@mui/material";
import type { ParamSpec } from "intraspatial/graph";
import { observer } from "mobx-react-lite";
import { type ReactNode, useState } from "react";
import { useChartManager } from "@/react/hooks";
import { type InputRef, outputTable } from "../../computedSpec";
import type { ProjectComputed } from "../../derivedDataSources";
import { patchGridNodeSpec } from "../../ops/patchGrid";
import { PatchStatsPanel, ScreenControls } from "../PatchStatsPanel";
import { PatchGridParamFields, patchGridOptions, patchGridSources, useFrameUnit } from "../patchGridControls";
import { zonalNodesFor } from "../patchStats";
import { NodeStatusLine } from "./GraphItemNode";
import { type GraphItem, type GraphModel, itemId } from "./graphModel";
import { opEntry } from "./opCatalog";

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

function Section({ title, children }: { title: string; children: ReactNode }) {
    return (
        <div className="grid gap-1">
            <Typography variant="overline" sx={{ lineHeight: 1.6, color: "text.secondary", fontWeight: 600 }}>
                {title}
            </Typography>
            {children}
        </div>
    );
}

/** An input in words: what it reads, by name. */
export function describeRef(ref: InputRef): string {
    switch (ref.kind) {
        case "node":
            return ref.port ? `${ref.node} · ${ref.port}` : ref.node;
        case "column":
            return `${ref.datasource} · ${typeof ref.field === "string" ? ref.field : "a query"}`;
        case "columns":
            return `${ref.datasource} · ${ref.fields.length} column${ref.fields.length === 1 ? "" : "s"}`;
        case "rows":
            return `${ref.datasource} · ${typeof ref.rows === "string" ? `${ref.rows} rows` : `gate ${ref.rows.gate}`}`;
        case "domain":
            return `${ref.datasource} · ${ref.ref.kind}`;
        case "frame":
            return `${ref.datasource}${ref.region ? ` · ${ref.region}` : ""}, in µm`;
        case "raster":
            return `${ref.element} · ${ref.channel}${ref.level ? ` at 1/${2 ** ref.level}` : ""}`;
        case "regions":
            return `${ref.element} (shapes) · ${ref.region}`;
    }
}

/** A control for one `ParamSpec`: numbers and ints as fields, enums as selects, bools as checkboxes. */
function ParamField({ spec, value, onChange }: { spec: ParamSpec; value: unknown; onChange(v: unknown): void }) {
    const label = spec.describe ? `${spec.describe}${spec.units ? ` (${spec.units})` : ""}` : spec.name;
    if (spec.type === "bool") {
        return (
            <FormControlLabel
                control={<Checkbox size="small" checked={!!value} onChange={(e) => onChange(e.target.checked)} />}
                label={label}
            />
        );
    }
    if (spec.type === "enum") {
        return (
            <FormControl fullWidth size="small">
                <InputLabel>{label}</InputLabel>
                <Select label={label} value={String(value ?? spec.default)} onChange={(e) => onChange(e.target.value)}>
                    {(spec.options ?? []).map((o) => (
                        <MenuItem key={o} value={o}>
                            {o}
                        </MenuItem>
                    ))}
                </Select>
            </FormControl>
        );
    }
    return (
        <TextField
            label={label}
            type="number"
            size="small"
            defaultValue={typeof value === "number" ? value : (spec.default as number)}
            slotProps={{ htmlInput: { min: spec.min, max: spec.max, step: spec.type === "int" ? 1 : spec.step } }}
            onChange={(e) => {
                const v = spec.type === "int" ? Number.parseInt(e.target.value, 10) : Number.parseFloat(e.target.value);
                if (!Number.isFinite(v)) return;
                if (spec.min !== undefined && v < spec.min) return;
                if (spec.max !== undefined && v > spec.max) return;
                onChange(v);
            }}
        />
    );
}

/** The params the catalogue lists for an op, each edited in place: the node re-keys and recomputes. */
const GenericParams = observer(function GenericParams({
    computed,
    nodeId,
    specs,
}: {
    computed: ProjectComputed;
    nodeId: string;
    specs: readonly ParamSpec[];
}) {
    const [error, setError] = useState<string>();
    const params = computed.runtime.spec(nodeId)?.params ?? {};
    return (
        <div className="grid gap-2">
            {specs.map((p) => (
                <ParamField
                    key={`${nodeId}:${p.name}`}
                    spec={p}
                    value={params[p.name]}
                    onChange={(v) => {
                        try {
                            computed.runtime.setParams(nodeId, { [p.name]: v });
                            setError(undefined);
                        } catch (e) {
                            setError(message(e));
                        }
                    }}
                />
            ))}
            {error && <Alert severity="error">{error}</Alert>}
        </div>
    );
});

/** A patch grid's cells, region, size and minimum cells, as the layer panel edits them. */
const PatchGridEditor = observer(function PatchGridEditor({
    computed,
    nodeId,
}: {
    computed: ProjectComputed;
    nodeId: string;
}) {
    const cm = useChartManager();
    const options = patchGridOptions(computed, nodeId);
    const unit = useFrameUnit(options?.cells, options?.region);
    const [error, setError] = useState<string>();
    if (!options) return null;
    const source = patchGridSources(cm.dataSources.map((d) => d.dataStore)).find((s) => s.name === options.cells);
    // statistics read this region's images: another region would pair them with other patches
    const hasStats = zonalNodesFor(computed.runtime, nodeId).length > 0;
    const update = (patch: Partial<typeof options>) => {
        try {
            computed.runtime.replaceNode(patchGridNodeSpec({ ...options, ...patch }));
            setError(undefined);
        } catch (e) {
            setError(message(e));
        }
    };
    return (
        <div className="grid gap-2">
            {source && source.regions.length > 0 && (
                <FormControl fullWidth size="small">
                    <InputLabel id={`${nodeId}-region`}>Region</InputLabel>
                    <Select
                        labelId={`${nodeId}-region`}
                        label="Region"
                        value={options.region ?? ""}
                        disabled={hasStats}
                        onChange={(e) => update({ region: e.target.value, regionField: source.regionField })}
                    >
                        {source.regions.map((r) => (
                            <MenuItem key={r} value={r}>
                                {r}
                            </MenuItem>
                        ))}
                    </Select>
                </FormControl>
            )}
            {hasStats && (
                <Typography variant="caption" color="text.secondary">
                    Locked: Zonal stats reads this region's images.
                </Typography>
            )}
            <div>
                <PatchGridParamFields
                    size={options.size}
                    minCells={options.minCells ?? 1}
                    unit={unit}
                    onChange={update}
                />
            </div>
            {error && <Alert severity="error">{error}</Alert>}
        </div>
    );
});

/** The editor for a node's own settings: the op's inspector where it has one, else its catalogue params. */
function NodeSettings({ computed, nodeId }: { computed: ProjectComputed; nodeId: string }) {
    const spec = computed.runtime.spec(nodeId);
    if (!spec) return null;
    const entry = opEntry(spec.op);
    switch (spec.op) {
        case "patchGrid":
            return <PatchGridEditor computed={computed} nodeId={nodeId} />;
        case "zonalStats": {
            const regions = spec.inputs.regions;
            const grid = regions?.kind === "node" ? patchGridOptions(computed, regions.node) : undefined;
            if (!grid || regions?.kind !== "node") break;
            return (
                <PatchStatsPanel
                    computed={computed}
                    patchNode={regions.node}
                    cells={grid.cells}
                    region={grid.region}
                    screen={false}
                />
            );
        }
        case "anchorScreen": {
            const table = spec.inputs.table;
            if (table?.kind !== "node") break;
            return (
                <div className="grid gap-3">
                    <ScreenControls computed={computed} zonalNode={table.node} />
                    {entry?.params && <GenericParams computed={computed} nodeId={nodeId} specs={entry.params} />}
                </div>
            );
        }
    }
    if (entry?.params) return <GenericParams computed={computed} nodeId={nodeId} specs={entry.params} />;
    return (
        <Typography variant="caption" component="pre" sx={{ m: 0, whiteSpace: "pre-wrap" }}>
            {JSON.stringify(spec.params, null, 2)}
        </Typography>
    );
}

const NodeInspector = observer(function NodeInspector({
    computed,
    nodeId,
    model,
    onSelect,
}: {
    computed: ProjectComputed;
    nodeId: string;
    model: GraphModel;
    onSelect(id: string): void;
}) {
    const spec = computed.runtime.spec(nodeId);
    const [copied, setCopied] = useState(false);
    if (!spec) return <Typography variant="body2">This node has been removed.</Typography>;
    const table = outputTable(spec);
    const entry = opEntry(spec.op);
    const out = spec.output;
    const columns = out.kind === "columns" ? out.columns : (table?.columns ?? []);
    return (
        <div className="grid gap-3">
            <div>
                <Typography variant="overline" sx={{ color: "text.secondary", fontWeight: 600 }}>
                    {entry?.label ?? spec.op}
                </Typography>
                <Typography variant="subtitle1" sx={{ fontWeight: 600, lineHeight: 1.3 }}>
                    {spec.label ?? spec.id}
                </Typography>
                {table && (
                    <Typography variant="caption" color="text.secondary" component="div">
                        Writes to{" "}
                        <Button
                            size="small"
                            sx={{ p: 0, minWidth: 0 }}
                            onClick={() => onSelect(itemId.table(table.name))}
                        >
                            {table.name}
                        </Button>
                        , keyed on {table.key}
                    </Typography>
                )}
                <NodeStatusLine computed={computed} nodeId={nodeId} />
            </div>
            <Section title="Inputs">
                {Object.entries(spec.inputs).map(([port, ref]) => (
                    <Typography key={port} variant="body2" sx={{ wordBreak: "break-word" }}>
                        <b>{port}</b> ←{" "}
                        {ref.kind === "node" && model.items.some((i) => i.id === itemId.node(ref.node)) ? (
                            <Button
                                size="small"
                                sx={{ p: 0, minWidth: 0 }}
                                onClick={() => onSelect(itemId.node(ref.node))}
                            >
                                {describeRef(ref)}
                            </Button>
                        ) : (
                            describeRef(ref)
                        )}
                    </Typography>
                ))}
            </Section>
            <Section title="Settings">
                <NodeSettings computed={computed} nodeId={nodeId} />
            </Section>
            {columns.length > 0 && (
                <Section title="Output">
                    <Typography variant="body2" sx={{ fontFamily: "monospace", fontSize: 12, wordBreak: "break-word" }}>
                        {columns.map((c) => c.field).join("  ")}
                    </Typography>
                </Section>
            )}
            <div>
                <Button
                    size="small"
                    onClick={() =>
                        navigator.clipboard?.writeText(JSON.stringify(spec, null, 2)).then(
                            () => setCopied(true),
                            () => setCopied(false),
                        )
                    }
                >
                    {copied ? "Copied" : "Copy spec"}
                </Button>
            </div>
        </div>
    );
});

function TableInspector({
    item,
    model,
    rows,
    onSelect,
}: {
    item: Extract<GraphItem, { kind: "table" }>;
    model: GraphModel;
    rows: number | undefined;
    onSelect(id: string): void;
}) {
    const ds = item.table;
    const usedBy = model.links.filter((l) => l.source === item.id).map((l) => l.target);
    const title = (id: string) => model.items.find((i) => i.id === id)?.title ?? id;
    return (
        <div className="grid gap-3">
            <div>
                <Typography variant="overline" sx={{ color: "text.secondary", fontWeight: 600 }}>
                    Derived table
                </Typography>
                <Typography variant="subtitle1" sx={{ fontWeight: 600, lineHeight: 1.3 }}>
                    {ds.name}
                </Typography>
                <Typography variant="caption" color="text.secondary">
                    {rows !== undefined ? `${rows.toLocaleString()} rows` : "Not computed yet"} · key {ds.key}
                </Typography>
            </div>
            <Section title="Written by">
                {ds.nodes.map((n) => (
                    <Button
                        key={n}
                        size="small"
                        sx={{ justifyContent: "flex-start" }}
                        onClick={() => onSelect(itemId.node(n))}
                    >
                        {title(itemId.node(n))} · {ds.columns.filter((c) => c.node === n).length} columns
                    </Button>
                ))}
                <Typography variant="caption" color="text.secondary">
                    A new result is applied once every writer has finished, so rows and columns always match.
                </Typography>
            </Section>
            {usedBy.length > 0 && (
                <Section title="Used by">
                    {usedBy.map((id) => (
                        <Button
                            key={id}
                            size="small"
                            sx={{ justifyContent: "flex-start" }}
                            onClick={() => onSelect(id)}
                        >
                            {title(id)}
                        </Button>
                    ))}
                </Section>
            )}
            <Section title="Columns">
                <Typography variant="body2" sx={{ fontFamily: "monospace", fontSize: 12, wordBreak: "break-word" }}>
                    {ds.columns.map((c) => c.field).join("  ")}
                </Typography>
            </Section>
        </div>
    );
}

function InfoInspector({ kind, title, body }: { kind: string; title: string; body: string }) {
    return (
        <div className="grid gap-1">
            <Typography variant="overline" sx={{ color: "text.secondary", fontWeight: 600 }}>
                {kind}
            </Typography>
            <Typography variant="subtitle1" sx={{ fontWeight: 600, lineHeight: 1.3 }}>
                {title}
            </Typography>
            <Typography variant="body2" color="text.secondary">
                {body}
            </Typography>
        </div>
    );
}

/** The panel beside the graph: what the selected item is, and its settings where it has any. */
export function Inspector({
    computed,
    item,
    model,
    rows,
    onSelect,
}: {
    computed: ProjectComputed;
    item: GraphItem;
    model: GraphModel;
    rows: number | undefined;
    onSelect(id: string): void;
}) {
    switch (item.kind) {
        case "node":
            return <NodeInspector computed={computed} nodeId={item.nodeId} model={model} onSelect={onSelect} />;
        case "table":
            return <TableInspector item={item} model={model} rows={rows} onSelect={onSelect} />;
        case "datasource":
            return (
                <InfoInspector
                    kind="Datasource"
                    title={item.title}
                    body="A stored datasource. Select it and add a patch grid to lay patches over its cells."
                />
            );
        case "image":
            return (
                <InfoInspector
                    kind="SpatialData image"
                    title={item.title}
                    body={`Region ${item.region}. Channels read: ${item.channels.map(String).join(", ")}. Read tile by tile at the level each node asks for.`}
                />
            );
        case "shapes":
            return <InfoInspector kind="SpatialData shapes" title={item.title} body={`Region ${item.region}.`} />;
        case "chart":
            return (
                <InfoInspector
                    kind="Chart"
                    title={item.title}
                    body={`A ${item.chartType} chart on ${item.datasource}. Saved with the view; it reads the table's columns by name.`}
                />
            );
    }
}
