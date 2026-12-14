import DeleteIcon from "@mui/icons-material/Delete";
import {
    Alert,
    Button,
    Checkbox,
    Chip,
    FormControl,
    FormControlLabel,
    IconButton,
    InputLabel,
    LinearProgress,
    ListItemText,
    MenuItem,
    Select,
    TextField,
    Typography,
} from "@mui/material";
import { observer } from "mobx-react-lite";
import { type ReactNode, useEffect, useState } from "react";
import { useChartManager } from "@/react/hooks";
import { spatialDataUrlForRegion } from "@/react/spatialdata/shared_spatial_data";
import { sharedSpatialDataReader } from "@/react/spatialdata/spatial_data_reader";
import { spatialRegionKeys } from "@/spatial_stats/regionSpatialData";
import { type ComputedNodeSpec, outputTable } from "../computedSpec";
import type { ProjectComputed } from "../derivedDataSources";
import { appViewSource } from "../pruneNodes";
import {
    addZonalChannel,
    portName,
    removeScreen,
    removeZonalChannel,
    type SupportChoice,
    screenChoice,
    screenNodeFor,
    screenNodeSpec,
    setMinSupportFraction,
    setZonalLevel,
    zonalEdit,
    zonalNodesFor,
} from "./patchStats";

/** The rasters of a SpatialData store, for the pickers: images with their channels, and labels. */
type Rasters = {
    images: { name: string; channels: string[] }[];
    labels: string[];
    /** Pyramid levels of each image and labels element. */
    levels: Record<string, number>;
};

/**
 * The rasters of the store behind `cells`' region. What it returns is for the current `cells` and
 * `region` only: while another store is read, it returns nothing, not the last one's.
 */
function useRasters(cells: string, region: string | undefined): { region?: string; rasters?: Rasters; error?: string } {
    const source = `${cells}\0${region ?? ""}`;
    const [state, setState] = useState<{ source?: string; region?: string; rasters?: Rasters; error?: string }>({});
    useEffect(() => {
        let current = true;
        const ds = window.mdv.chartManager.getDataSource(cells);
        const key = region ?? spatialRegionKeys(ds)[0];
        const url = key ? spatialDataUrlForRegion(ds.regions?.all_regions?.[key]) : null;
        if (!key || !url) {
            setState({ source, error: `"${cells}" has no SpatialData store to read images from` });
            return;
        }
        sharedSpatialDataReader()
            .read(url)
            .promise.then(
                (sdata) => {
                    if (!current) return;
                    const images = Object.entries(sdata.images ?? {}).map(([name, el]) => ({
                        name,
                        channels: el.channels.map((c, i) => c.label ?? String(i)),
                    }));
                    const levels: Record<string, number> = {};
                    for (const [name, el] of [
                        ...Object.entries(sdata.images ?? {}),
                        ...Object.entries(sdata.labels ?? {}),
                    ]) {
                        levels[name] = Math.max(1, el.scaleLevels.length);
                    }
                    setState({
                        source,
                        region: key,
                        rasters: { images, labels: Object.keys(sdata.labels ?? {}), levels },
                    });
                },
                (e) => current && setState({ source, error: `Could not read the SpatialData store: ${e}` }),
            );
        return () => {
            current = false;
        };
    }, [cells, region, source]);
    return state.source === source ? state : {};
}

/**
 * An image's channels as picker options. The value is the channel's index, so two channels with
 * one label stay apart; the ref names a channel by its label where that is unique (readable, and
 * what older specs hold), else by index, and so does its port.
 */
function channelOptions(labels: readonly string[]) {
    return labels.map((label, index) => {
        const unique = labels.indexOf(label) === labels.lastIndexOf(label) && label !== String(index);
        return { value: String(index), label, ref: unique ? label : index, name: unique ? label : `${label}_${index}` };
    });
}

function Labeled({ id, label, children }: { id: string; label: string; children: ReactNode }) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>{label}</InputLabel>
            {children}
        </FormControl>
    );
}

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** Support choices as select values: `none`, `labels:<element>`, `image:<element>`. */
const supportValue = (s: SupportChoice) => (s.kind === "none" ? "none" : `${s.kind}:${s.element}`);
/** `removeScreen` in the running app: its view's panes and saved views; a refusal shows. */
async function removeScreenHere(
    computed: ProjectComputed,
    cm: ReturnType<typeof useChartManager>,
    screen: ComputedNodeSpec,
    setError: (e: string) => void,
    opts?: { alsoRemove?: string[]; unchangedNodes?: string[] },
) {
    const refused = await removeScreen(computed, screen, {
        ...opts,
        paneShown: (table) => !!cm.viewData.dataSources[table],
        views: appViewSource(cm),
    });
    if (refused) setError(refused);
}

function parseSupport(v: string): SupportChoice {
    const [kind, ...rest] = v.split(":");
    const element = rest.join(":");
    if (kind === "labels") return { kind: "labels", element };
    if (kind === "image") return { kind: "image", element };
    return { kind: "none" };
}

/**
 * Statistics of raster channels per patch (a `zonalStats` node writing to the patch table, so its
 * columns can colour the layer), and the anchor screen over them (an `anchorScreen` node whose
 * table opens in the view). Both recompute live as the patch grid changes.
 */
export const PatchStatsPanel = observer(function PatchStatsPanel({
    computed,
    patchNode,
    cells,
    region,
    onColorBy,
}: {
    computed: ProjectComputed;
    patchNode: string;
    cells: string;
    /** The sample (a region of `cells`) whose images the statistics read, if the chart shows one. */
    region?: string;
    /** Colour the layer by a column, as a channel is added. */
    onColorBy(field: string): void;
}) {
    const cm = useChartManager();
    const runtime = computed.runtime;
    const zonal = zonalNodesFor(runtime, patchNode)
        .map(zonalEdit)
        .find((e) => e !== undefined);
    // statistics already made read their sample's images; new ones, the chart's sample
    const sample = zonal?.partition?.only?.[0] ?? region;
    const { region: rasterRegion, rasters, error: rasterError } = useRasters(cells, sample);
    const run = zonal ? runtime.run(zonal.id, zonal.partition ? sample : undefined) : undefined;
    const [element, setElement] = useState("");
    const [channel, setChannel] = useState("");
    const [support, setSupport] = useState<SupportChoice>({ kind: "none" });
    const [error, setError] = useState<string>();
    // the choices belong to one store: another cells datasource or region starts them again
    const [choicesFor, setChoicesFor] = useState(rasterRegion);
    if (choicesFor !== rasterRegion) {
        setChoicesFor(rasterRegion);
        setElement("");
        setChannel("");
        setSupport({ kind: "none" });
    }

    const image = rasters?.images.find((i) => i.name === element);
    const isLabels = rasters?.labels.includes(element) ?? false;
    const channels = image ? channelOptions(image.channels) : [];
    const picked = channels.find((c) => c.value === channel);
    const supportListed =
        support.kind === "none" ||
        (support.kind === "labels"
            ? (rasters?.labels.includes(support.element) ?? false)
            : (rasters?.images.some((i) => i.name === support.element && i.channels.length > 1) ?? false));
    const ready = !!rasterRegion && (isLabels || (!!image && !!picked)) && supportListed;
    const level = zonal?.channels[0]?.raster.level ?? 0;
    // the levels every raster the node reads has (at most five), and always the one it reads now
    const levelCount = zonal
        ? Math.min(
              5,
              ...[...zonal.channels, ...zonal.supportRasters].map((c) => rasters?.levels[c.raster.element] ?? 5),
          )
        : 1;
    const levelOptions = Array.from({ length: Math.max(levelCount, level + 1) }, (_, l) => l);

    const add = () => {
        // checked against the store as read now, not as it was when the choices were made
        if (!rasterRegion || !ready) return;
        // a new raster is read at the node's level: one that has no such level would fail the node
        const short = [element, support.kind === "none" ? undefined : support.element].find(
            (el) => el !== undefined && (rasters?.levels[el] ?? 1) <= level,
        );
        if (short) {
            const n = rasters?.levels[short] ?? 1;
            setError(
                `${short} has ${n === 1 ? "only full resolution" : `${n} pyramid levels`}: set Resolution to ${n === 1 ? "full resolution" : `1/${2 ** (n - 1)} or finer`} before adding it`,
            );
            return;
        }
        try {
            const port = addZonalChannel(runtime, patchNode, {
                region: rasterRegion,
                element,
                channel: isLabels ? 0 : (picked?.ref ?? 0),
                channelName: isLabels ? "" : (picked?.name ?? ""),
                support,
                supportChannels:
                    support.kind === "image"
                        ? channelOptions(rasters?.images.find((i) => i.name === support.element)?.channels ?? [])
                        : undefined,
            });
            // the first channel colours the layer; later ones leave the choice alone
            if (!zonal) onColorBy(`${port}_median`);
            setChannel("");
            setError(undefined);
        } catch (e) {
            setError(message(e));
        }
    };

    const describeSupport = (port: string) => {
        const ports = zonal?.support[port] ?? [];
        if (!ports.length) return "";
        const elements = [
            ...new Set(
                zonal?.supportRasters
                    .concat(zonal.channels)
                    .filter((s) => ports.includes(s.port))
                    .map((s) => s.raster.element),
            ),
        ];
        return ` where ${elements.join(", ")} ≠ 0`;
    };

    return (
        <div className="grid gap-2">
            <Typography variant="subtitle2">Statistics per patch</Typography>
            <Typography variant="caption" color="text.secondary">
                Median, IQR and supported fraction of image channels in each patch (zonal statistics on the GPU, exact
                quantiles). They become columns of the patch table, to colour the layer or screen against an anchor.
            </Typography>
            {rasterError && <Alert severity="warning">{rasterError}</Alert>}
            {zonal && (
                <div className="flex flex-wrap gap-1">
                    {zonal.channels.map((c) => (
                        <Chip
                            key={c.port}
                            size="small"
                            label={`${c.port}${describeSupport(c.port)}`}
                            title={`${c.raster.element} · ${c.raster.channel}`}
                            onDelete={async () => {
                                try {
                                    const last = removeZonalChannel(runtime, zonal.id, c.port);
                                    if (!last) return;
                                    // the last channel takes the screen with it, as with its own remove button;
                                    // and not if a channel was added while the saved views were read
                                    const screen = screenNodeFor(runtime, zonal.id);
                                    if (!screen) return void computed.removeNodes([zonal.id]);
                                    await removeScreenHere(computed, cm, screen, setError, {
                                        alsoRemove: [zonal.id],
                                        unchangedNodes: [zonal.id],
                                    });
                                } catch (e) {
                                    setError(message(e));
                                }
                            }}
                        />
                    ))}
                </div>
            )}
            {rasters && (
                <>
                    <div className="grid grid-cols-2 gap-2">
                        <Labeled id={`${patchNode}-element`} label="Image">
                            <Select
                                labelId={`${patchNode}-element`}
                                label="Image"
                                value={element}
                                onChange={(e) => {
                                    setElement(e.target.value);
                                    setChannel("");
                                }}
                            >
                                {rasters.images.map((i) => (
                                    <MenuItem key={i.name} value={i.name}>
                                        {i.name}
                                    </MenuItem>
                                ))}
                                {rasters.labels.map((l) => (
                                    <MenuItem key={l} value={l}>
                                        {l} (labels)
                                    </MenuItem>
                                ))}
                            </Select>
                        </Labeled>
                        <Labeled id={`${patchNode}-channel`} label="Channel">
                            <Select
                                labelId={`${patchNode}-channel`}
                                label="Channel"
                                value={picked ? channel : ""}
                                onChange={(e) => setChannel(e.target.value)}
                                disabled={!element || isLabels}
                            >
                                {channels.map((c) => (
                                    <MenuItem key={c.value} value={c.value}>
                                        {c.label}
                                    </MenuItem>
                                ))}
                            </Select>
                        </Labeled>
                    </div>
                    <Labeled id={`${patchNode}-support`} label="Count pixels">
                        <Select
                            labelId={`${patchNode}-support`}
                            label="Count pixels"
                            value={supportValue(support)}
                            onChange={(e) => setSupport(parseSupport(e.target.value))}
                        >
                            <MenuItem value="none">Everywhere in the patch</MenuItem>
                            {rasters.labels.map((l) => (
                                <MenuItem key={l} value={`labels:${l}`}>
                                    Where {l} ≠ 0
                                </MenuItem>
                            ))}
                            {rasters.images
                                .filter((i) => i.channels.length > 1)
                                .map((i) => (
                                    <MenuItem key={i.name} value={`image:${i.name}`}>
                                        Where any channel of {i.name} ≠ 0
                                    </MenuItem>
                                ))}
                        </Select>
                    </Labeled>
                    <Button size="small" variant="outlined" onClick={add} disabled={!ready}>
                        Add {ready ? portName(element, isLabels ? "" : (picked?.name ?? "")) : "channel"}
                    </Button>
                </>
            )}
            {zonal && (
                <TextField
                    label="Leave a patch empty when less of it is supported (%)"
                    type="number"
                    size="small"
                    // as saved, not rounded: the op compares against this exact fraction
                    value={Number((zonal.minSupportFraction * 100).toPrecision(12))}
                    slotProps={{ htmlInput: { min: 0, max: 100 } }}
                    helperText="For channels counted only where something is non-zero: SIMBA uses 50"
                    onChange={(e) => {
                        const v = Number.parseFloat(e.target.value);
                        if (!Number.isFinite(v) || v < 0 || v > 100) return;
                        try {
                            setMinSupportFraction(runtime, zonal.id, v / 100);
                        } catch (err) {
                            setError(message(err));
                        }
                    }}
                />
            )}
            {zonal && (
                <Labeled id={`${patchNode}-level`} label="Resolution">
                    <Select
                        labelId={`${patchNode}-level`}
                        label="Resolution"
                        value={level}
                        onChange={(e) => {
                            try {
                                setZonalLevel(runtime, zonal.id, Number(e.target.value));
                            } catch (err) {
                                setError(message(err));
                            }
                        }}
                    >
                        {levelOptions.map((l) => (
                            <MenuItem key={l} value={l}>
                                {l === 0 ? "Full resolution" : `1/${2 ** l} (pyramid level ${l})`}
                            </MenuItem>
                        ))}
                    </Select>
                </Labeled>
            )}
            {run?.status === "running" && (
                <div>
                    <Typography variant="caption" color="text.secondary">
                        Computing statistics
                        {run.progress &&
                            ` · ${run.progress.phase ?? ""} pass, tile ${run.progress.done} of ${run.progress.total}`}
                    </Typography>
                    <LinearProgress
                        variant={run.progress ? "determinate" : "indeterminate"}
                        value={run.progress ? (100 * run.progress.done) / Math.max(1, run.progress.total) : undefined}
                    />
                </div>
            )}
            {run?.status === "error" && <Alert severity="error">{run.error}</Alert>}
            {error && <Alert severity="error">{error}</Alert>}
            {zonal && (
                <ScreenControls
                    computed={computed}
                    zonalNode={zonal.id}
                    sample={zonal.partition ? sample : undefined}
                />
            )}
        </div>
    );
});

/** The most shuffles the anchor screen op takes. */
const MAX_PERMUTATIONS = 100_000;

/** The numeric statistics columns a zonal node adds, for the anchor and feature pickers. */
function statColumns(computed: ProjectComputed, zonalNode: string): string[] {
    const spec = computed.runtime.spec(zonalNode);
    return (spec && outputTable(spec)?.columns.map((c) => c.field)) ?? [];
}

const ScreenControls = observer(function ScreenControls({
    computed,
    zonalNode,
    sample,
}: {
    computed: ProjectComputed;
    zonalNode: string;
    /** For statistics partitioned by sample: the one they cover, which this panel keeps computed. */
    sample?: string;
}) {
    const cm = useChartManager();
    const runtime = computed.runtime;
    const columns = statColumns(computed, zonalNode);
    const medians = columns.filter((c) => c.endsWith("_median"));
    const existing = screenNodeFor(runtime, zonalNode);
    const saved = existing && screenChoice(existing);
    const [anchor, setAnchor] = useState(saved?.anchor ?? medians[0] ?? "");
    const [features, setFeatures] = useState<string[]>(saved?.features ?? []);
    const [filtered, setFiltered] = useState(saved?.filtered ?? false);
    const [permutations, setPermutations] = useState(saved?.permutations ?? 999);
    const [busy, setBusy] = useState(false);
    const [error, setError] = useState<string>();
    // choices of columns since removed fall away: until chosen, the anchor is the first median
    // and the features every other median
    const anchorNow = columns.includes(anchor) ? anchor : (medians[0] ?? "");
    const picked = features.filter((f) => f !== anchorNow && columns.includes(f));
    const chosen = picked.length ? picked : medians.filter((m) => m !== anchorNow);
    const table = existing && outputTable(existing)?.name;
    const run = existing ? runtime.run(existing.id, sample) : undefined;
    // the screen of a partitioned table is computed for its sample while this panel is open
    useEffect(
        () => (table && sample !== undefined ? computed.pull(table, sample) : undefined),
        [computed, table, sample],
    );

    const show = async () => {
        setBusy(true);
        setError(undefined);
        try {
            const { spec, isNew } = screenNodeSpec(
                runtime,
                zonalNode,
                { anchor: anchorNow, features: chosen, filtered, permutations },
                (n) => !!cm.dsIndex[n] || computed.isDerived(n),
            );
            const name = outputTable(spec)?.name;
            if (!name) return;
            const view = cm.viewManager.current_view;
            if (!isNew) {
                runtime.replaceNode(spec);
                if (!cm.viewData.dataSources[name]) await cm.viewManager.addDataSourceToView(name, screenCharts(name));
                return;
            }
            const held = await computed.create(spec, sample);
            // opened in the view it was asked for in; after a switch the node stays, unshown
            if (cm.viewManager.current_view !== view) {
                held.release();
                return;
            }
            // the view holds it once it is in the view
            await cm.viewManager.addDataSourceToView(name, screenCharts(name)).finally(held.release);
        } catch (e) {
            setError(message(e));
        } finally {
            setBusy(false);
        }
    };

    if (medians.length < 2) {
        return (
            <Typography variant="caption" color="text.secondary">
                Add two or more channels to screen one against the others.
            </Typography>
        );
    }
    return (
        <div className="grid gap-2">
            <Typography variant="subtitle2">Anchor screen</Typography>
            <Typography variant="caption" color="text.secondary">
                Spearman ρ of an anchor column against each feature over the patches, per sample, with p from shuffling
                the anchor ({permutations} times; SIMBA's continuous anchor).
            </Typography>
            <Labeled id={`${zonalNode}-anchor`} label="Anchor">
                <Select
                    labelId={`${zonalNode}-anchor`}
                    label="Anchor"
                    value={anchorNow}
                    onChange={(e) => setAnchor(e.target.value)}
                >
                    {columns.map((c) => (
                        <MenuItem key={c} value={c}>
                            {c}
                        </MenuItem>
                    ))}
                </Select>
            </Labeled>
            <Labeled id={`${zonalNode}-features`} label="Features">
                <Select
                    labelId={`${zonalNode}-features`}
                    label="Features"
                    multiple
                    value={chosen.filter((c) => columns.includes(c))}
                    onChange={(e) => {
                        const v = e.target.value;
                        setFeatures(typeof v === "string" ? v.split(",") : v);
                    }}
                    renderValue={(v) => `${v.length} columns`}
                >
                    {columns
                        .filter((c) => c !== anchorNow)
                        .map((c) => (
                            <MenuItem key={c} value={c}>
                                <Checkbox size="small" checked={chosen.includes(c)} />
                                <ListItemText primary={c} />
                            </MenuItem>
                        ))}
                </Select>
            </Labeled>
            <TextField
                label="Shuffles per sample"
                type="number"
                size="small"
                value={permutations}
                slotProps={{ htmlInput: { min: 0, max: MAX_PERMUTATIONS } }}
                onChange={(e) => {
                    const v = Number.parseInt(e.target.value, 10);
                    if (Number.isFinite(v) && v >= 0 && v <= MAX_PERMUTATIONS) setPermutations(v);
                }}
            />
            <FormControlLabel
                control={<Checkbox size="small" checked={filtered} onChange={(e) => setFiltered(e.target.checked)} />}
                label="Only the patches the table's filter passes (reruns as it changes)"
            />
            <div className="flex items-center gap-2">
                <Button
                    size="small"
                    variant="contained"
                    onClick={show}
                    disabled={busy || !anchorNow || chosen.length === 0}
                >
                    {existing ? "Update screen" : "Show screen"}
                </Button>
                {table && (
                    <Typography variant="caption" color="text.secondary">
                        {table}
                        {run?.status === "running" ? " · computing…" : ""}
                    </Typography>
                )}
                {existing && (
                    <IconButton
                        size="small"
                        aria-label="Remove the screen"
                        title="Remove the screen and its table"
                        onClick={() =>
                            removeScreenHere(computed, cm, existing, setError).catch((e) => setError(message(e)))
                        }
                    >
                        <DeleteIcon fontSize="small" />
                    </IconButton>
                )}
            </div>
            {run?.status === "error" && <Alert severity="error">{run.error}</Alert>}
            {error && <Alert severity="error">{error}</Alert>}
        </div>
    );
});

/** The screen's table, sorted by |ρ|, as it opens. */
function screenCharts(name: string) {
    return [
        {
            type: "table_chart_react",
            title: name,
            param: ["feature", "sample", "rho", "p", "n_finite", "skip", "abs_rho"],
            sort: { columnId: "abs_rho", ascending: false },
            position: [10, 10],
            size: [520, 420],
        },
    ];
}
