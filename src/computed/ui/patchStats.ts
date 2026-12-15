import type { ComputedNodeSpec, InputRef, Partition } from "../computedSpec";
import { outputTable } from "../computedSpec";
import type { ProjectComputed } from "../derivedDataSources";
import { stableJSON } from "../digest";
import type { ComputedGraphRuntime } from "../graphRuntime";
import { AnchorScreenParamsSchema, anchorScreenNodeSpec, anchorScreenOp } from "../ops/anchorScreen";
import {
    type ZonalChannelRef,
    type ZonalStat,
    type ZonalStatsParams,
    ZonalStatsParamsSchema,
    zonalStatsColumns,
    zonalStatsNodeSpec,
    zonalStatsOp,
} from "../ops/zonalStats";
import { usedByOtherViews, type ViewSource } from "../pruneNodes";
import { uniqueName } from "./patchGridControls";

type RasterRef = Extract<InputRef, { kind: "raster" }>;

/** What a raster channel counts over: everywhere, where a labels element is non-zero, or where any channel of an image is. */
export type SupportChoice = { kind: "none" } | { kind: "labels"; element: string } | { kind: "image"; element: string };

/** A zonal node over a patch grid, read back into the parts the layer panel edits. */
export type ZonalEdit = {
    id: string;
    table: string;
    key: string;
    regionsNode: string;
    frame?: Extract<InputRef, { kind: "frame" }>;
    channels: ZonalChannelRef[];
    supportRasters: ZonalChannelRef[];
    support: Record<string, string[]>;
    stats: ZonalStat[];
    exact: boolean;
    minSupportFraction: number;
    /** Not edited here, but kept: a node made elsewhere may set them. */
    valid: ZonalStatsParams["valid"];
    bins?: number;
    /**
     * The patch grid's partition, with `only` the one sample whose images the rasters name: a
     * raster ref names its region, so statistics cover that sample until image inputs resolve per
     * sample (#809). Other samples' rows have no statistics.
     */
    partition?: Partition;
};

/** A port name from parts: lower case, `_` for anything else, so it reads well as a column prefix. */
export function portName(...parts: (string | number)[]): string {
    return parts
        .map((p) =>
            String(p)
                .toLowerCase()
                .replace(/[^a-z0-9]+/g, "_")
                .replace(/^_+|_+$/g, ""),
        )
        .filter(Boolean)
        .join("_");
}

/** The zonal-stats nodes summarising `patchNode`'s regions. */
export function zonalNodesFor(runtime: ComputedGraphRuntime, patchNode: string): ComputedNodeSpec[] {
    return runtime.graph.nodes.filter(
        (n) => n.op === zonalStatsOp.id && n.inputs.regions?.kind === "node" && n.inputs.regions.node === patchNode,
    );
}

/** The parts of a zonal node, or undefined if it is not one this panel made. */
export function zonalEdit(spec: ComputedNodeSpec): ZonalEdit | undefined {
    const params = ZonalStatsParamsSchema.safeParse(spec.params);
    const table = outputTable(spec);
    const regions = spec.inputs.regions;
    if (!params.success || !table || regions?.kind !== "node") return undefined;
    const raster = (port: string): ZonalChannelRef | undefined => {
        const ref = spec.inputs[port];
        return ref?.kind === "raster" ? { port, raster: ref } : undefined;
    };
    const channels = params.data.channels.map(raster).filter((c) => c !== undefined);
    const channelPorts = new Set(params.data.channels);
    const supportRasters = Object.keys(spec.inputs)
        .filter((p) => !channelPorts.has(p))
        .map(raster)
        .filter((c) => c !== undefined);
    const frame = spec.inputs.frame;
    return {
        id: spec.id,
        table: table.name,
        key: table.key,
        regionsNode: regions.node,
        frame: frame?.kind === "frame" ? frame : undefined,
        channels,
        supportRasters,
        support: params.data.support,
        stats: params.data.stats,
        exact: params.data.exact,
        minSupportFraction: params.data.minSupportFraction,
        valid: params.data.valid,
        // only when the node says: the schema's default is not written back into specs that left it out
        ...(typeof spec.params.bins === "number" ? { bins: params.data.bins } : {}),
        ...(spec.partition ? { partition: spec.partition } : {}),
    };
}

function rebuild(e: ZonalEdit): ComputedNodeSpec {
    // support rasters no channel uses any more are dropped
    const used = new Set(e.channels.flatMap((c) => e.support[c.port] ?? []));
    const channelPorts = new Set(e.channels.map((c) => c.port));
    return zonalStatsNodeSpec({
        ...e,
        supportRasters: e.supportRasters.filter((s) => used.has(s.port) && !channelPorts.has(s.port)),
        support: Object.fromEntries(Object.entries(e.support).filter(([port]) => channelPorts.has(port))),
        valid: Object.fromEntries(Object.entries(e.valid).filter(([port]) => channelPorts.has(port))),
    });
}

const sameRaster = (a: RasterRef, b: RasterRef) =>
    a.region === b.region && a.element === b.element && a.channel === b.channel && (a.level ?? 0) === (b.level ?? 0);

/** The zonal node's own inputs: a raster port of the same name would replace them. */
const RESERVED_PORTS = new Set(["regions", "frame"]);

/**
 * Throws if `port` already names a different raster in `e` or among `adding`: two names can make
 * one port (`ROI-A`, `ROI_A`).
 */
function checkPort(e: ZonalEdit, port: string, raster: RasterRef, adding: readonly ZonalChannelRef[] = []) {
    if (!port || RESERVED_PORTS.has(port)) {
        throw new Error(
            `"${port}" is not a name a raster can take here; rename the element or channel to add this one`,
        );
    }
    const taken = [...e.channels, ...e.supportRasters, ...adding].find((c) => c.port === port);
    if (taken && !sameRaster(taken.raster, raster)) {
        throw new Error(
            `"${port}" already stands for ${taken.raster.element} · ${taken.raster.channel}; rename the element or channel to add this one`,
        );
    }
}

export type AddChannel = {
    region: string;
    element: string;
    channel: string | number;
    /** The channel's name, for its port. */
    channelName: string;
    support: SupportChoice;
    /**
     * For `support.kind === "image"`: that image's channels, each as its ref names it (a label,
     * or an index where labels repeat) and the name its port is made from.
     */
    supportChannels?: { ref: string | number; name: string }[];
    level?: number;
};

/** The raster refs and ports a support choice needs. */
function supportRefs(a: AddChannel): ZonalChannelRef[] {
    const level = a.level ? { level: a.level } : {};
    const s = a.support;
    if (s.kind === "none") return [];
    if (s.kind === "labels") {
        return [
            {
                port: portName(s.element),
                raster: { kind: "raster", region: a.region, element: s.element, channel: 0, ...level },
            },
        ];
    }
    return (a.supportChannels ?? []).map(({ ref, name }) => ({
        port: portName(s.element, name),
        raster: { kind: "raster", region: a.region, element: s.element, channel: ref, ...level },
    }));
}

/**
 * Add a raster channel to the statistics of a patch grid: to its zonal node, or to a new one
 * writing to the patch table. Returns the channel's port (its columns' prefix).
 */
export function addZonalChannel(
    runtime: ComputedGraphRuntime,
    patchNode: string,
    a: AddChannel,
    stats: ZonalStat[] = ["median", "iqr", "supportFraction"],
): string {
    const patches = runtime.spec(patchNode);
    const table = patches && outputTable(patches);
    if (!patches || !table) throw new Error(`No patch grid "${patchNode}"`);
    const existing = zonalNodesFor(runtime, patchNode)
        .map(zonalEdit)
        .find((e) => e !== undefined);
    const level = a.level ?? existing?.channels[0]?.raster.level ?? 0;
    const add = { ...a, level };
    const port = portName(a.element, a.channelName);
    const raster: RasterRef = {
        kind: "raster",
        region: a.region,
        element: a.element,
        channel: a.channel,
        ...(level ? { level } : {}),
    };
    const scope = patches.partition?.only;
    if (scope && !scope.includes(a.region)) {
        throw new Error(`The patches cover only ${scope.join(", ")}: statistics can't read ${a.region}'s images`);
    }
    const support = supportRefs(add);
    const frame = patches.inputs.frame;
    const e: ZonalEdit = existing ?? {
        id: uniqueName(`${patchNode}_stats`, (n) => runtime.spec(n) !== undefined),
        table: table.name,
        key: table.key,
        regionsNode: patchNode,
        frame: frame?.kind === "frame" ? frame : undefined,
        channels: [],
        supportRasters: [],
        support: {},
        stats,
        exact: true,
        valid: {},
        // SIMBA's rule: a patch under half supported (tissue, acquired area) has no statistics
        minSupportFraction: 0.5,
        ...(patches.partition ? { partition: { ...patches.partition, only: [a.region] } } : {}),
    };
    const only = e.partition?.only;
    if (only && !only.includes(a.region)) {
        throw new Error(`These statistics read ${only.join(", ")}'s images: remove them to read ${a.region}'s instead`);
    }
    if (e.channels.some((c) => c.port === port)) throw new Error(`"${port}" is already summarised`);
    // against the node and against each other: an image's channels can make one port between them
    const adding: ZonalChannelRef[] = [];
    for (const c of [{ port, raster }, ...support]) {
        checkPort(e, c.port, c.raster, adding);
        adding.push(c);
    }
    const known = new Set([...e.channels, ...e.supportRasters].map((c) => c.port));
    const next: ZonalEdit = {
        ...e,
        channels: [...e.channels, { port, raster }],
        supportRasters: [...e.supportRasters, ...support.filter((s) => !known.has(s.port) && s.port !== port)],
        support: { ...e.support, ...(support.length ? { [port]: support.map((s) => s.port) } : {}) },
    };
    if (existing) runtime.replaceNode(rebuild(next));
    else runtime.addNode(rebuild(next));
    return port;
}

/**
 * Remove a channel. A channel the screen over this node reads is refused: change the screen
 * first. The zonal node goes with its last one (and the screen over it), so for the last channel
 * nothing changes here and the spec is returned for the caller to remove.
 */
export function removeZonalChannel(
    runtime: ComputedGraphRuntime,
    zonalNode: string,
    port: string,
): ComputedNodeSpec | undefined {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (!e) return undefined;
    const removed = e.channels.find((c) => c.port === port);
    if (!removed) return undefined;
    const remaining = e.channels.filter((c) => c.port !== port);
    if (remaining.length === 0) return spec;
    const screen = screenNodeFor(runtime, zonalNode);
    const choice = screen && screenChoice(screen);
    if (choice) {
        const columns = new Set(zonalStatsColumns([port], e.stats).map((c) => c.field));
        const read = [choice.anchor, ...choice.features].filter((f) => columns.has(f));
        if (read.length) throw new Error(`The anchor screen reads ${read.join(", ")}: change the screen first`);
    }
    // a channel that is also another's support stays as a support-only input
    const stillSupport = remaining.some((c) => e.support[c.port]?.includes(port));
    runtime.replaceNode(
        rebuild({
            ...e,
            channels: remaining,
            supportRasters: stillSupport ? [...e.supportRasters, removed] : e.supportRasters,
        }),
    );
    return undefined;
}

/** Leave a patch's statistics empty when less than `fraction` of it is supported. */
export function setMinSupportFraction(runtime: ComputedGraphRuntime, zonalNode: string, fraction: number) {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (e) runtime.replaceNode(rebuild({ ...e, minSupportFraction: fraction }));
}

/** Read every raster of a zonal node at pyramid `level` (0 is full resolution). */
export function setZonalLevel(runtime: ComputedGraphRuntime, zonalNode: string, level: number) {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (!e) return;
    const at = (c: ZonalChannelRef): ZonalChannelRef => {
        const { level: _, ...rest } = c.raster;
        return { ...c, raster: { ...rest, ...(level ? { level } : {}) } };
    };
    runtime.replaceNode(rebuild({ ...e, channels: e.channels.map(at), supportRasters: e.supportRasters.map(at) }));
}

/** The anchor-screen node over a zonal node's table, if there is one. */
export function screenNodeFor(runtime: ComputedGraphRuntime, zonalNode: string): ComputedNodeSpec | undefined {
    return runtime.graph.nodes.find(
        (n) => n.op === anchorScreenOp.id && n.inputs.table?.kind === "node" && n.inputs.table.node === zonalNode,
    );
}

export type ScreenChoice = {
    anchor: string;
    features: string[];
    filtered: boolean;
    permutations: number;
};

/** What a screen node was made with, read back. */
export function screenChoice(spec: ComputedNodeSpec): ScreenChoice | undefined {
    const { anchor, rows } = spec.inputs;
    const { features, permutations } = spec.params;
    if (anchor?.kind !== "node" || !anchor.port || !Array.isArray(features)) return undefined;
    return {
        anchor: anchor.port,
        features: features.filter((f) => typeof f === "string"),
        filtered: rows?.kind === "rows" && rows.rows === "filtered",
        permutations: typeof permutations === "number" ? permutations : 999,
    };
}

/**
 * The screen over a zonal node's table: a new node (and table, `<patches>_screen`), or the
 * existing one with new choices. Returns its spec and whether it is new.
 */
export function screenNodeSpec(
    runtime: ComputedGraphRuntime,
    zonalNode: string,
    choice: ScreenChoice,
    taken: (name: string) => boolean,
): { spec: ComputedNodeSpec; isNew: boolean } {
    const zonal = runtime.spec(zonalNode);
    const table = zonal && outputTable(zonal);
    if (!zonal || !table) throw new Error(`No zonal statistics "${zonalNode}"`);
    const existing = screenNodeFor(runtime, zonalNode);
    const name = existing ? outputTable(existing)?.name : uniqueName(`${table.name}_screen`, taken);
    if (!name) throw new Error("The screen has no table");
    // the node that makes each column the screen reads, through an edge to it
    const derived = runtime.derived.get(table.name);
    const producer = (field: string) => derived?.columns.find((c) => c.field === field)?.node;
    const anchorNode = producer(choice.anchor);
    if (!anchorNode) throw new Error(`The patch table has no column "${choice.anchor}" to screen against`);
    const features = choice.features.filter((f) => f !== choice.anchor);
    const made = new Set(table.columns.map((c) => c.field));
    const unknown = features.filter((f) => !made.has(f));
    if (unknown.length) throw new Error(`The zonal statistics do not make ${unknown.join(", ")}`);
    // what the panel does not show is kept as the screen was made
    const kept = existing ? AnchorScreenParamsSchema.safeParse(existing.params) : undefined;
    // its grouping as it was, through its edge; the table's "sample" only for a new screen
    const keptSamples = existing?.inputs.samples;
    if (keptSamples && (keptSamples.kind !== "node" || !keptSamples.port)) {
        throw new Error(
            "This screen groups samples by a column it does not read through an edge (an earlier MDV made it): remove the screen and show it again",
        );
    }
    const sampleNode = existing ? undefined : producer("sample");
    const built = anchorScreenNodeSpec({
        id: existing?.id ?? uniqueName(`${name}_node`, (n) => runtime.spec(n) !== undefined),
        table: table.name,
        key: table.key,
        tableNode: zonalNode,
        name,
        anchor: { node: anchorNode, field: choice.anchor },
        features,
        samples: sampleNode ? { node: sampleNode, field: "sample" } : undefined,
        filtered: choice.filtered,
        permutations: choice.permutations,
        partition: zonal.partition,
        ...(kept?.success ? { seed: kept.data.seed, minFinite: kept.data.minFinite } : {}),
    });
    const spec = keptSamples ? { ...built, inputs: { ...built.inputs, samples: keptSamples } } : built;
    const params = AnchorScreenParamsSchema.safeParse(spec.params);
    if (!params.success) throw new Error(`The screen's settings are not valid: ${params.error.issues[0]?.message}`);
    return { spec, isNew: !existing };
}

/**
 * Remove the screen node `screen`, and `alsoRemove` with it, unless a view shows its table: this
 * one, by `paneShown` (asked again once the saved views are read, since a click meanwhile may
 * reopen it), or another as saved. Nothing goes if the screen or a node in `unchangedNodes`
 * changed while they were read. Returns why it refused, or undefined once everything is removed.
 */
export async function removeScreen(
    computed: ProjectComputed,
    screen: ComputedNodeSpec,
    o: { paneShown(table: string): boolean; views: ViewSource; alsoRemove?: string[]; unchangedNodes?: string[] },
): Promise<string | undefined> {
    const runtime = computed.runtime;
    const table = outputTable(screen)?.name;
    const shown = () =>
        table && o.paneShown(table) ? `Close the ${table} pane first: the view still shows it` : undefined;
    const watched = [screen.id, ...(o.unchangedNodes ?? [])];
    const snapshot = () => watched.map((id) => stableJSON(runtime.spec(id) ?? null)).join("\0");
    const before = snapshot();
    const now = shown();
    if (now) return now;
    const { used, unreadable } = await usedByOtherViews(computed, [screen.id], o.views);
    if (used.length) return "Another view, as saved, still shows the screen: remove it there first";
    if (unreadable) return "Could not read every saved view to check none shows the screen, so it stays";
    const after = shown();
    if (after) return after;
    if (snapshot() !== before) return "The statistics changed while the saved views were read; nothing was removed";
    const wanted = [screen.id, ...(o.alsoRemove ?? [])];
    const removed = new Set(computed.removeNodes(wanted));
    const kept = wanted.filter((id) => !removed.has(id));
    // another node reading one refuses its removal: say so rather than report it gone
    return kept.length ? `Not removed: ${kept.join(", ")} (another node reads it)` : undefined;
}
