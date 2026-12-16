import type { ComputedNodeSpec, InputRef, Partition } from "../computedSpec";
import { outputTable } from "../computedSpec";
import type { ProjectComputed } from "../derivedDataSources";
import { stableJSON } from "../digest";
import type { ComputedGraphRuntime } from "../graphRuntime";
import { AnchorScreenParamsSchema, anchorScreenNodeSpec, anchorScreenOp } from "../ops/anchorScreen";
import {
    type ChannelRef,
    channelKey,
    channelName,
    type ImageRead,
    imageRead,
    portName,
    RESERVED_PORTS,
    type ZonalStat,
    ZonalStatsParamsSchema,
    zonalStatsColumns,
    zonalStatsNodeSpec,
    zonalStatsOp,
} from "../ops/zonalStats";
import { usedByOtherViews, type ViewSource } from "../pruneNodes";
import { uniqueName } from "./patchGridControls";

/** A zonal node over a patch grid, read back into the parts the layer panel edits. */
export type ZonalEdit = {
    id: string;
    table: string;
    key: string;
    regionsNode: string;
    frame?: Extract<InputRef, { kind: "frame" }>;
    /** The image's port: its columns' prefix. */
    port: string;
    /** No region: each sample's own store (statistics over a grid partitioned by sample). */
    image: { region?: string; element: string };
    channels: ChannelRef[];
    acquiredArea: boolean;
    mask?: { region?: string; element: string; port: string };
    /** Not edited here, but kept: a node made elsewhere may set them. */
    support: Record<string, ChannelRef[]>;
    valid: ImageRead["valid"];
    level: number;
    stats: ZonalStat[];
    exact: boolean;
    minSupportFraction: number;
    bins?: number;
    /**
     * The patch grid's partition. Statistics an earlier build made read one sample's images, with
     * `only` that sample, so other samples' rows have none.
     */
    partition?: Partition;
};

/** The zonal-stats nodes summarising `patchNode`'s regions, made by this MDV or an earlier one. */
export function zonalNodesFor(runtime: ComputedGraphRuntime, patchNode: string): ComputedNodeSpec[] {
    return runtime.graph.nodes.filter(
        (n) => n.op === zonalStatsOp.name && n.inputs.regions?.kind === "node" && n.inputs.regions.node === patchNode,
    );
}

/**
 * The zonal nodes over `patchNode` that an earlier MDV made (a raster input per channel). They
 * cannot run, and their columns would clash with a new node's: the panel offers to remove them.
 */
export function earlierZonalNodes(runtime: ComputedGraphRuntime, patchNode: string): ComputedNodeSpec[] {
    return zonalNodesFor(runtime, patchNode).filter((n) => n.opVersion < zonalStatsOp.version);
}

/** The parts of a zonal node, or undefined if it is not one this MDV reads. */
export function zonalEdit(spec: ComputedNodeSpec): ZonalEdit | undefined {
    if (spec.op !== zonalStatsOp.name || spec.opVersion !== zonalStatsOp.version) return undefined;
    const params = ZonalStatsParamsSchema.safeParse(spec.params);
    const table = outputTable(spec);
    const regions = spec.inputs.regions;
    if (!params.success || !table || regions?.kind !== "node") return undefined;
    const { port, read } = imageRead(params.data);
    const image = spec.inputs[port];
    if (image?.kind !== "image") return undefined;
    const mask = read.mask ? spec.inputs[read.mask] : undefined;
    const frame = spec.inputs.frame;
    return {
        id: spec.id,
        table: table.name,
        key: table.key,
        regionsNode: regions.node,
        frame: frame?.kind === "frame" ? frame : undefined,
        port,
        image: { ...(image.region !== undefined ? { region: image.region } : {}), element: image.element },
        channels: read.channels,
        acquiredArea: read.acquiredArea,
        ...(read.mask && mask?.kind === "image"
            ? {
                  mask: {
                      ...(mask.region !== undefined ? { region: mask.region } : {}),
                      element: mask.element,
                      port: read.mask,
                  },
              }
            : {}),
        support: read.support,
        valid: read.valid,
        level: params.data.level,
        stats: params.data.stats,
        exact: params.data.exact,
        minSupportFraction: params.data.minSupportFraction,
        // only when the node says: the schema's default is not written back into specs that left it out
        ...(typeof spec.params.bins === "number" ? { bins: params.data.bins } : {}),
        ...(spec.partition ? { partition: spec.partition } : {}),
    };
}

function rebuild(e: ZonalEdit): ComputedNodeSpec {
    // what was set for a channel no longer reported goes with it
    const kept = new Set(e.channels.map(channelKey));
    return zonalStatsNodeSpec({
        ...e,
        image: { ...e.image, port: e.port },
        support: Object.fromEntries(Object.entries(e.support).filter(([c]) => kept.has(c))),
        valid: Object.fromEntries(Object.entries(e.valid).filter(([c]) => kept.has(c))),
    });
}

/** Edit zonal node `zonalNode` through its parts; nothing happens if it is not one the panel reads. */
function edit(runtime: ComputedGraphRuntime, zonalNode: string, change: (e: ZonalEdit) => ZonalEdit) {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (e) runtime.replaceNode(rebuild(change(e)));
}

/**
 * A channel of an image to summarise: the image by element, in the store of `region` (the sample
 * it was picked from), the channel by label or index.
 */
export type AddChannel = { region: string; element: string; channel: ChannelRef };

/**
 * Add an image channel to the statistics of a patch grid: to the node reading that image, or to a
 * new one writing to the patch table, with acquired area on. Returns the channel's column prefix.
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
    if (earlierZonalNodes(runtime, patchNode).length) {
        throw new Error("These statistics were made by an earlier MDV: remove them before adding more");
    }
    const scope = patches.partition?.only;
    if (scope && !scope.includes(a.region)) {
        throw new Error(`The patches cover only ${scope.join(", ")}: statistics can't read ${a.region}'s images`);
    }
    const edits = zonalNodesFor(runtime, patchNode)
        .map(zonalEdit)
        .filter((e) => e !== undefined);
    // over a grid partitioned by sample, statistics read each sample's own store; an earlier build
    // fixed them to one sample's images
    const fixed = patches.partition
        ? edits.find((e) => e.image.region !== undefined && e.image.region !== a.region)
        : undefined;
    if (fixed) {
        throw new Error(
            `These statistics read only ${fixed.image.region}'s images: remove them and add them again to read every sample's`,
        );
    }
    const existing = edits.find(
        (e) => (e.image.region === undefined || e.image.region === a.region) && e.image.element === a.element,
    );
    // a node keeps the port it was saved with; a new one is named after the element
    const port = existing?.port ?? portName(a.element);
    if (!port || RESERVED_PORTS.has(port)) {
        throw new Error(`"${port}" is not a name an image can take here; rename the element to read it`);
    }
    // its columns are named after the port: two images making one port would make one column
    const taken = edits.find((e) => e !== existing && e.port === port);
    if (taken) {
        throw new Error(`"${port}" already stands for ${taken.image.element}; rename the element to read it`);
    }
    const prefix = `${port}_${channelName(a.channel)}`;
    if (existing) {
        if (existing.channels.some((c) => `${port}_${channelName(c)}` === prefix)) {
            throw new Error(`"${prefix}" is already summarised`);
        }
        runtime.replaceNode(rebuild({ ...existing, channels: [...existing.channels, a.channel] }));
        return prefix;
    }
    const frame = patches.inputs.frame;
    runtime.addNode(
        rebuild({
            id: uniqueName(`${patchNode}_${port}_stats`, (n) => runtime.spec(n) !== undefined),
            table: table.name,
            key: table.key,
            regionsNode: patchNode,
            frame: frame?.kind === "frame" ? frame : undefined,
            port,
            // per sample over a partitioned grid: the element of each sample's store
            image: patches.partition ? { element: a.element } : { region: a.region, element: a.element },
            channels: [a.channel],
            acquiredArea: true,
            support: {},
            valid: {},
            level: 0,
            stats,
            exact: true,
            // SIMBA's rule: a patch under half supported (tissue, acquired area) has no statistics
            minSupportFraction: 0.5,
            ...(patches.partition ? { partition: patches.partition } : {}),
        }),
    );
    return prefix;
}

/** The columns of the patch grid's zonal statistics that its screen reads. */
/** The columns each screen over the patch grid reads, by screen: every screen, not only the panel's. */
function readByScreens(runtime: ComputedGraphRuntime, patchNode: string): Map<string, Set<string>> {
    const zonal = new Set(zonalNodesFor(runtime, patchNode).map((n) => n.id));
    const read = new Map<string, Set<string>>();
    for (const n of runtime.graph.nodes) {
        if (n.op !== anchorScreenOp.name) continue;
        const overGrid = Object.values(n.inputs).some((i) => i.kind === "node" && zonal.has(i.node));
        const choice = overGrid ? screenChoice(n) : undefined;
        if (choice) read.set(n.id, new Set([choice.anchor, ...choice.features]));
    }
    return read;
}

/**
 * Remove a channel. A channel the screen reads, as anchor or feature, is refused: change the
 * screen first. For the last channel nothing changes here, and the spec is returned for the
 * caller to remove the node.
 */
export function removeZonalChannel(
    runtime: ComputedGraphRuntime,
    zonalNode: string,
    channel: ChannelRef,
): ComputedNodeSpec | undefined {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (!e?.channels.includes(channel)) return undefined;
    const fields = zonalStatsColumns(e.port, [channel], e.stats).map((c) => c.field);
    for (const [screen, read] of readByScreens(runtime, e.regionsNode)) {
        const used = fields.filter((f) => read.has(f));
        if (used.length) throw new Error(`The anchor screen ${screen} reads ${used.join(", ")}: change it first`);
    }
    const remaining = e.channels.filter((c) => c !== channel);
    if (remaining.length === 0) return spec;
    runtime.replaceNode(rebuild({ ...e, channels: remaining }));
    return undefined;
}

/** Leave a patch's statistics empty when less than `fraction` of it is supported. */
export function setMinSupportFraction(runtime: ComputedGraphRuntime, zonalNode: string, fraction: number) {
    edit(runtime, zonalNode, (e) => ({ ...e, minSupportFraction: fraction }));
}

/** Read a zonal node's image at pyramid `level`: 0 is full resolution, above it a coarse preview. */
export function setZonalLevel(runtime: ComputedGraphRuntime, zonalNode: string, level: number) {
    edit(runtime, zonalNode, (e) => ({ ...e, level }));
}

/** Count a pixel only where any of the image's channels is non-zero, or everywhere. */
export function setAcquiredArea(runtime: ComputedGraphRuntime, zonalNode: string, on: boolean) {
    edit(runtime, zonalNode, (e) => ({ ...e, acquiredArea: on }));
}

/** Count a pixel only where `element` (of the image's store) is non-zero; undefined for no mask. */
export function setZonalMask(runtime: ComputedGraphRuntime, zonalNode: string, element: string | undefined) {
    edit(runtime, zonalNode, (e) => ({
        ...e,
        mask: element ? { region: e.image.region, element, port: portName(element) } : undefined,
    }));
}

/** The anchor-screen node over a patch grid's statistics (a `table` edge to one of its zonal nodes), if there is one. */
export function screenNodeFor(runtime: ComputedGraphRuntime, patchNode: string): ComputedNodeSpec | undefined {
    const zonal = new Set(zonalNodesFor(runtime, patchNode).map((n) => n.id));
    return runtime.graph.nodes.find(
        (n) => n.op === anchorScreenOp.name && n.inputs.table?.kind === "node" && zonal.has(n.inputs.table.node),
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
 * The screen over a patch grid's statistics: a new node (and table, `<patches>_screen`), or the
 * existing one with new choices. Its anchor may come from any image's node, but its features
 * come from one, through its `table` edge, until port groups. Returns its spec and whether it is new.
 */
export function screenNodeSpec(
    runtime: ComputedGraphRuntime,
    patchNode: string,
    choice: ScreenChoice,
    taken: (name: string) => boolean,
): { spec: ComputedNodeSpec; isNew: boolean } {
    const patches = runtime.spec(patchNode);
    const table = patches && outputTable(patches);
    if (!patches || !table) throw new Error(`No patch grid "${patchNode}"`);
    const existing = screenNodeFor(runtime, patchNode);
    const name = existing ? outputTable(existing)?.name : uniqueName(`${table.name}_screen`, taken);
    if (!name) throw new Error("The screen has no table");
    // the node that makes each column the screen reads, through an edge to it
    const derived = runtime.derived.get(table.name);
    const producer = (field: string) => derived?.columns.find((c) => c.field === field)?.node;
    const anchorNode = producer(choice.anchor);
    if (!anchorNode) throw new Error(`The patch table has no column "${choice.anchor}" to screen against`);
    const features = choice.features.filter((f) => f !== choice.anchor);
    const zonal = new Set(zonalNodesFor(runtime, patchNode).map((n) => n.id));
    const unknown = features.filter((f) => !zonal.has(producer(f) ?? ""));
    if (unknown.length) throw new Error(`The zonal statistics do not make ${unknown.join(", ")}`);
    const featureNodes = [...new Set(features.map((f) => producer(f) ?? ""))];
    if (featureNodes.length > 1) {
        throw new Error("A screen's features come from one image's statistics, until port groups land");
    }
    const tableNode =
        featureNodes[0] ??
        (zonal.has(anchorNode) ? anchorNode : undefined) ??
        (existing?.inputs.table?.kind === "node" ? existing.inputs.table.node : undefined);
    if (!tableNode) throw new Error("The screen needs statistics of an image to screen against");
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
        tableNode,
        name,
        anchor: { node: anchorNode, field: choice.anchor },
        features,
        samples: sampleNode ? { node: sampleNode, field: "sample" } : undefined,
        filtered: choice.filtered,
        permutations: choice.permutations,
        // its edges' partition: a run screens one sample
        partition: runtime.spec(tableNode)?.partition,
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
