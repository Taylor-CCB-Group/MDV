import type { ComputedNodeSpec, InputRef } from "../computedSpec";
import { outputTable } from "../computedSpec";
import type { ComputedGraphRuntime } from "../graphRuntime";
import { anchorScreenNodeSpec, anchorScreenOp } from "../ops/anchorScreen";
import {
    type ZonalChannelRef,
    type ZonalStat,
    ZonalStatsParamsSchema,
    zonalStatsNodeSpec,
    zonalStatsOp,
} from "../ops/zonalStats";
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
    });
}

export type AddChannel = {
    region: string;
    element: string;
    channel: string | number;
    /** The channel's name, for its port. */
    channelName: string;
    support: SupportChoice;
    /** For `support.kind === "image"`: that image's channel names. */
    supportChannels?: string[];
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
    return (a.supportChannels ?? []).map((name) => ({
        port: portName(s.element, name),
        raster: { kind: "raster", region: a.region, element: s.element, channel: name, ...level },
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
        // SIMBA's rule: a patch under half supported (tissue, acquired area) has no statistics
        minSupportFraction: 0.5,
    };
    if (e.channels.some((c) => c.port === port)) throw new Error(`"${port}" is already summarised`);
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

/** Remove a channel; the zonal node goes with its last one (and the screen over it, see `pruneComputedNodes`). */
export function removeZonalChannel(
    runtime: ComputedGraphRuntime,
    zonalNode: string,
    port: string,
): ComputedNodeSpec | undefined {
    const spec = runtime.spec(zonalNode);
    const e = spec && zonalEdit(spec);
    if (!e) return undefined;
    const next = { ...e, channels: e.channels.filter((c) => c.port !== port) };
    if (next.channels.length === 0) return spec;
    runtime.replaceNode(rebuild(next));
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
    const { anchor, features, rows } = spec.inputs;
    if (anchor?.kind !== "column" || typeof anchor.field !== "string" || features?.kind !== "columns") return undefined;
    const permutations = spec.params.permutations;
    return {
        anchor: anchor.field,
        features: features.fields.filter((f) => typeof f === "string"),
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
    const spec = anchorScreenNodeSpec({
        id: existing?.id ?? uniqueName(`${name}_node`, (n) => runtime.spec(n) !== undefined),
        table: table.name,
        tableNode: zonalNode,
        name,
        anchor: choice.anchor,
        features: choice.features.filter((f) => f !== choice.anchor),
        samples: "sample",
        filtered: choice.filtered,
        permutations: choice.permutations,
    });
    return { spec, isNew: !existing };
}
