import AccountTreeOutlinedIcon from "@mui/icons-material/AccountTreeOutlined";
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
    MenuItem,
    Select,
    Typography,
} from "@mui/material";
import { rasterLevelsFromTree } from "@spatialdata/core";
import { observer } from "mobx-react-lite";
import { type ReactNode, useEffect, useState } from "react";
import { getChildGroup } from "zarrextra";
import { useChartManager } from "@/react/hooks";
import { spatialDataUrlForRegion } from "@/react/spatialdata/shared_spatial_data";
import { sharedSpatialDataReader } from "@/react/spatialdata/spatial_data_reader";
import { spatialRegionKeys } from "@/spatial_stats/regionSpatialData";
import { type ComputedNodeSpec, outputTable } from "../computedSpec";
import type { ProjectComputed } from "../derivedDataSources";
import { type ChannelRef, channelName } from "../ops/zonalStats";
import { appViewSource } from "../pruneNodes";
import { type RasterElementLike, rasterFrame } from "../raster/spatialDataRaster";
import { ChannelChecklist, ImagePicker, LevelPicker, MaskPicker } from "./ImageReadPickers";
import { type ElementGrid, levelLabel, type StoreImages } from "./imageReadOptions";
import {
    addZonalStatistics,
    earlierZonalNodes,
    removeScreen,
    screenChoice,
    screenNodeFor,
    screenNodeSpec,
    setZonalMask,
    type ZonalEdit,
    zonalEdit,
    zonalNodesFor,
} from "./patchStats";

/**
 * The images of the store behind `cells`' region. What it returns is for the current `cells` and
 * `region` only: while another store is read, it returns nothing, not the last one's.
 */
function useStoreImages(
    cells: string,
    region: string | undefined,
): { region?: string; store?: StoreImages; error?: string } {
    const source = `${cells}\0${region ?? ""}`;
    const [state, setState] = useState<{ source?: string; region?: string; store?: StoreImages; error?: string }>({});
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
                    const levels = (el: { scaleLevels: readonly unknown[] }) => Math.max(1, el.scaleLevels.length);
                    // where each element's pixels sit in the region's coordinate system, so the
                    // mask picker can say which masks are placed by their transformation
                    const cs = ds.regions?.all_regions?.[key]?.spatial?.coordinate_system ?? "global";
                    const grid = (
                        kind: "images" | "labels",
                        name: string,
                        el: RasterElementLike & { scaleLevels: readonly string[] },
                    ): ElementGrid | undefined => {
                        try {
                            const node = getChildGroup(sdata.rootStore.tree, kind, name);
                            const shape = node && rasterLevelsFromTree(node, el.scaleLevels)[0]?.shape;
                            const w = shape?.at(-1);
                            const h = shape?.at(-2);
                            return w && h ? { toAnalysis: rasterFrame(el, cs).toAnalysis, dims: [w, h] } : undefined;
                        } catch {
                            // no transformation to the region's system: the picker can't say, the node will
                            return undefined;
                        }
                    };
                    setState({
                        source,
                        region: key,
                        store: {
                            images: Object.entries(sdata.images ?? {}).map(([name, el]) => ({
                                name,
                                channels: el.channels.map((c) => c.label),
                                levels: levels(el),
                                grid: grid("images", name, el),
                            })),
                            labels: Object.entries(sdata.labels ?? {}).map(([name, el]) => ({
                                name,
                                levels: levels(el),
                                grid: grid("labels", name, el),
                            })),
                        },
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

function Labeled({ id, label, children }: { id: string; label: string; children: ReactNode }) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>{label}</InputLabel>
            {children}
        </FormControl>
    );
}

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));

/** `removeScreen` in the running app: its view's panes and saved views; a refusal shows. */
async function removeScreenHere(
    computed: ProjectComputed,
    cm: ReturnType<typeof useChartManager>,
    screen: ComputedNodeSpec,
    setError: (e: string | undefined) => void,
    opts?: { alsoRemove?: string[]; unchangedNodes?: string[] },
) {
    const refused = await removeScreen(computed, screen, {
        ...opts,
        paneShown: (table) => !!cm.viewData.dataSources[table],
        views: appViewSource(cm),
    });
    // a retry that succeeds clears the refusal it follows
    setError(refused);
}

/** A zonal node in a line: its image, channels and read options. */
function describeNode(e: ZonalEdit) {
    const where = [e.acquiredArea ? "acquired area" : "", e.mask ? `where ${e.mask.element} ≠ 0` : ""].filter(Boolean);
    return `${e.image.element}: ${e.channels.join(", ")}${where.length ? ` · ${where.join(", ")}` : ""}${
        e.level ? ` · ${levelLabel(e.level)}` : ""
    }`;
}

/** A new image's statistics as drafted, before they're added: nothing is made or computed until then. */
type Draft = { channels: ChannelRef[]; mask?: string; level?: number };

/**
 * The level a draft reads at until one is picked: a coarse preview two levels up the pyramid (or
 * the coarsest the image has), so the first pass is quick; full resolution is a pick away.
 */
const previewLevel = (levelCount: number) => Math.min(2, Math.max(0, levelCount - 1));

/** A button opening the computed graph on a node, where its params are edited. */
function EditInGraph({ computed, node, children }: { computed: ProjectComputed; node: string; children: ReactNode }) {
    return (
        <Button
            size="small"
            variant="outlined"
            startIcon={<AccountTreeOutlinedIcon />}
            onClick={() => computed.graphView.show({ node })}
        >
            {children}
        </Button>
    );
}

/**
 * What makes and connects a patch grid's statistics: a `zonalStats` node per image (each writing
 * to the patch table, so its columns can colour the layer), each image's mask, and the anchor
 * screen over them (an `anchorScreen` node whose table opens in the view). Their params (channels,
 * statistics, resolution, acquired area, features, shuffles) are edited in the computed graph's
 * inspector, which each action here opens on the node it made.
 */
export const PatchStatsStrip = observer(function PatchStatsStrip({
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
    /** Colour the layer by a column, as the first statistics are added. */
    onColorBy(field: string): void;
}) {
    const cm = useChartManager();
    const runtime = computed.runtime;
    const nodes = zonalNodesFor(runtime, patchNode)
        .map(zonalEdit)
        .filter((e) => e !== undefined);
    const earlier = earlierZonalNodes(runtime, patchNode);
    // statistics follow the chart's sample, unless they cover only one (an earlier build's, or a
    // grid over one sample)
    const sample = nodes.find((e) => e.partition?.only?.length === 1)?.partition?.only?.[0] ?? region;
    const partitioned = nodes.some((e) => e.partition);
    const { region: storeRegion, store, error: storeError } = useStoreImages(cells, sample);
    // with no sample from the chart, the one whose images are shown
    const runSample = sample ?? storeRegion;
    const [element, setElement] = useState("");
    const [draft, setDraft] = useState<Draft>({ channels: [] });
    const [error, setError] = useState<string>();
    const pick = (next: string) => {
        setElement(next);
        setDraft({ channels: [] });
    };
    // the choice belongs to one store: another cells datasource or region starts it again
    const [choiceFor, setChoiceFor] = useState(storeRegion);
    if (choiceFor !== storeRegion) {
        setChoiceFor(storeRegion);
        setElement("");
        setDraft({ channels: [] });
    }

    const image = store?.images.find((i) => i.name === element);
    const node = nodes.find((e) => (e.image.region ?? storeRegion) === storeRegion && e.image.element === element);

    const attempt = (f: () => void) => {
        try {
            f();
            setError(undefined);
        } catch (e) {
            setError(message(e));
        }
    };

    // the screen whose table edge is this node, if any: it goes with an earlier node, as the node cannot go first
    const screenOver = (id: string) => {
        const screen = screenNodeFor(runtime, patchNode);
        return screen?.inputs.table?.kind === "node" && screen.inputs.table.node === id ? screen : undefined;
    };
    const removeEarlier = (id: string) => {
        const screen = screenOver(id);
        if (screen) {
            // only once no view shows the screen, as its own remove button does
            removeScreenHere(computed, cm, screen, setError, { alsoRemove: [id], unchangedNodes: [id] }).catch((e) =>
                setError(message(e)),
            );
            return;
        }
        attempt(() => {
            if (computed.removeNodes([id]).length === 0) throw new Error(`${id} is still read by another node`);
        });
    };

    // the image's levels alone: a mask with fewer is read at its own level nearest the image's
    const levelCounts = image ? [image.levels] : [];
    const level = draft.level ?? previewLevel(Math.min(...levelCounts));

    const toggle = (ref: ChannelRef, on: boolean) =>
        setDraft((d) => ({ ...d, channels: on ? [...d.channels, ref] : d.channels.filter((c) => c !== ref) }));

    // the drafted statistics become a node; their params are edited in the computed graph from then on
    const add = () =>
        attempt(() => {
            if (!storeRegion || !image) return;
            const first = nodes.length === 0;
            const id = addZonalStatistics(runtime, patchNode, {
                region: storeRegion,
                element: image.name,
                ...draft,
                level,
            });
            // the first statistics colour the layer, which computes them; later ones leave the choice alone
            const spec = runtime.spec(id);
            const made = spec && zonalEdit(spec);
            const channel = draft.channels[0];
            if (first && made && channel !== undefined) onColorBy(`${made.port}_${channelName(channel)}_median`);
            // the image now has statistics: the strip shows its mask, the graph view its params
            pick(image.name);
            computed.graphView.show({ node: id });
        });

    return (
        <div className="grid gap-2">
            <Typography variant="subtitle2">Statistics per patch</Typography>
            <Typography variant="caption" color="text.secondary">
                Median, IQR and supported fraction of an image's channels in each patch (zonal statistics on the GPU),
                as columns of the patch table. Pick an image, its channels and a resolution, then add them; edit them
                later in the computed graph.
            </Typography>
            {storeError && <Alert severity="warning">{storeError}</Alert>}
            {earlier.map((n) => (
                <Alert
                    key={n.id}
                    severity="warning"
                    action={
                        <Button size="small" color="inherit" onClick={() => removeEarlier(n.id)}>
                            Remove
                        </Button>
                    }
                >
                    {n.label ?? n.id} was made by an earlier MDV and cannot run: remove it
                    {screenOver(n.id) ? " and the screen over it" : ""}, then add the statistics again.
                </Alert>
            ))}
            {nodes.length > 0 && (
                <div className="flex flex-wrap gap-1">
                    {nodes.map((e) => (
                        <Chip
                            key={e.id}
                            size="small"
                            label={describeNode(e)}
                            color={e.image.element === element ? "primary" : "default"}
                            onClick={() => pick(e.image.element)}
                            // from the saved node alone, so statistics stay removable when the store can't be read
                            onDelete={() =>
                                attempt(() => {
                                    if (computed.removeNodes([e.id]).length === 0) {
                                        throw new Error(
                                            `A screen reads ${e.image.element}'s statistics: remove it first`,
                                        );
                                    }
                                })
                            }
                        />
                    ))}
                </div>
            )}
            {store && earlier.length === 0 && (
                <ImagePicker id={`${patchNode}-image`} store={store} value={element} onChange={pick} />
            )}
            {store && earlier.length === 0 && node && (
                <div className="grid grid-cols-2 items-center gap-2">
                    <MaskPicker
                        id={`${patchNode}-mask`}
                        store={store}
                        image={node.image.element}
                        value={node.mask?.element}
                        onChange={(m) =>
                            attempt(() => {
                                setZonalMask(runtime, node.id, m);
                                computed.graphView.show({ node: node.id });
                            })
                        }
                    />
                    <div>
                        <EditInGraph computed={computed} node={node.id}>
                            Edit in the graph
                        </EditInGraph>
                    </div>
                </div>
            )}
            {store && earlier.length === 0 && image && !node && (
                <div className="grid grid-cols-2 items-center gap-2">
                    <ChannelChecklist
                        id={`${patchNode}-channels`}
                        labels={image.channels}
                        value={draft.channels}
                        onToggle={toggle}
                    />
                    <MaskPicker
                        id={`${patchNode}-mask`}
                        store={store}
                        image={image.name}
                        value={draft.mask}
                        onChange={(mask) => setDraft((d) => ({ ...d, mask }))}
                    />
                    <LevelPicker
                        id={`${patchNode}-level`}
                        levelCounts={levelCounts}
                        value={level}
                        onChange={(l) => setDraft((d) => ({ ...d, level: l }))}
                    />
                    <div>
                        <Button size="small" variant="contained" onClick={add} disabled={draft.channels.length === 0}>
                            Add statistics
                        </Button>
                    </div>
                </div>
            )}
            {error && <Alert severity="error">{error}</Alert>}
            {nodes.length > 0 && (
                <ScreenControls
                    computed={computed}
                    patchNode={patchNode}
                    nodes={nodes}
                    sample={partitioned ? runSample : undefined}
                />
            )}
        </div>
    );
});

/** The statistics columns a zonal node adds, for the anchor and feature pickers. */
function statColumns(computed: ProjectComputed, zonalNode: string): string[] {
    const spec = computed.runtime.spec(zonalNode);
    return (spec && outputTable(spec)?.columns.map((c) => c.field)) ?? [];
}

const ScreenControls = observer(function ScreenControls({
    computed,
    patchNode,
    nodes,
    sample,
}: {
    computed: ProjectComputed;
    patchNode: string;
    /** The patch grid's zonal nodes, one per image. */
    nodes: ZonalEdit[];
    /** For statistics partitioned by sample: the one they cover, which this panel keeps computed. */
    sample?: string;
}) {
    const cm = useChartManager();
    const runtime = computed.runtime;
    // the anchor may be any image's column; the features are one image's, through the screen's table edge
    const columns = nodes.flatMap((n) => statColumns(computed, n.id));
    const medians = columns.filter((c) => c.endsWith("_median"));
    const existing = screenNodeFor(runtime, patchNode);
    const saved = existing && screenChoice(existing);
    const savedTable = existing?.inputs.table?.kind === "node" ? existing.inputs.table.node : undefined;
    const [anchor, setAnchor] = useState(saved?.anchor ?? medians[0] ?? "");
    const [featuresFrom, setFeaturesFrom] = useState(savedTable);
    const [filtered, setFiltered] = useState(saved?.filtered ?? false);
    const [busy, setBusy] = useState(false);
    const [error, setError] = useState<string>();
    // choices of columns since removed fall away: until chosen, the anchor is the first median.
    // The features are the screen's own (edited in the computed graph, and kept even when none)
    // while they come from the image it reads; a new screen, or another image, takes every other median
    const anchorNow = columns.includes(anchor) ? anchor : (medians[0] ?? "");
    // until chosen, the features come from the first image with a median other than the anchor
    const hasFeature = (id: string) => statColumns(computed, id).some((m) => m.endsWith("_median") && m !== anchorNow);
    const fromNode = nodes.find((n) => n.id === featuresFrom) ?? nodes.find((n) => hasFeature(n.id)) ?? nodes[0];
    const featureColumns = fromNode ? statColumns(computed, fromNode.id) : [];
    const picked = (saved?.features ?? []).filter((f) => f !== anchorNow && featureColumns.includes(f));
    const chosen =
        existing && fromNode?.id === savedTable
            ? picked
            : featureColumns.filter((m) => m.endsWith("_median") && m !== anchorNow);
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
                patchNode,
                { anchor: anchorNow, features: chosen, filtered, permutations: saved?.permutations ?? 999 },
                (n) => !!cm.dsIndex[n] || computed.isDerived(n),
            );
            const name = outputTable(spec)?.name;
            if (!name) return;
            // its features, shuffles and the rest are edited there
            computed.graphView.show({ node: spec.id });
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

    // a screen that exists keeps its controls, whatever its columns now: it can be removed or updated
    if (!existing && medians.length < 2) {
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
                the anchor (SIMBA's continuous anchor). Its features and shuffles are edited in the computed graph.
            </Typography>
            <Labeled id={`${patchNode}-anchor`} label="Anchor">
                <Select
                    labelId={`${patchNode}-anchor`}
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
            {nodes.length > 1 && (
                <Labeled id={`${patchNode}-features-from`} label="Features from">
                    <Select
                        labelId={`${patchNode}-features-from`}
                        label="Features from"
                        value={fromNode?.id ?? ""}
                        onChange={(e) => setFeaturesFrom(e.target.value)}
                    >
                        {nodes.map((n) => (
                            <MenuItem key={n.id} value={n.id}>
                                {n.image.element}
                            </MenuItem>
                        ))}
                    </Select>
                </Labeled>
            )}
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
            {existing && (
                <div>
                    <EditInGraph computed={computed} node={existing.id}>
                        Edit the screen in the graph
                    </EditInGraph>
                </div>
            )}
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
