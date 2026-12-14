import type { LayerChannelConfig, LayerChannelSelection } from "@spatialdata/avivatorish";
import { MAX_CHANNELS } from "@vivjs/constants";

/** One display row in a named channel preset (identity is the omero marker name). */
export type ChannelDisplayPresetRow = {
    marker: string;
    color: [number, number, number];
    contrastLimits: [number, number];
    visible: boolean;
    brightness?: number;
    contrast?: number;
};

/** Named snapshot of image channel display settings, keyed by marker names. */
export type ChannelDisplayPreset = {
    name: string;
    /** Sorted unique marker names present in `rows` — used for compatibility checks. */
    panelSignature: string[];
    rows: ChannelDisplayPresetRow[];
};

export type ChannelPresetCaptureInput = {
    channelNames: readonly string[];
    selections: ReadonlyArray<{ c: number; z?: number; t?: number }>;
    colors: ReadonlyArray<readonly [number, number, number]>;
    contrastLimits: ReadonlyArray<readonly [number, number]>;
    channelsVisible: readonly boolean[];
    brightness?: readonly number[];
    contrast?: readonly number[];
};

export type AppliedChannelPreset = {
    channels: LayerChannelConfig;
    brightness: number[];
    contrast: number[];
    appliedMarkers: string[];
    missingMarkers: string[];
};

const DEFAULT_TONE = 0.5;

function createChannelId(layerId: string, index: number): string {
    const suffix =
        typeof crypto !== "undefined" && typeof crypto.randomUUID === "function"
            ? crypto.randomUUID().slice(0, 8)
            : Math.random().toString(36).slice(2, 10);
    return `${layerId}-ch-${suffix}-${index}`;
}

function sortedUniqueMarkers(markers: readonly string[]): string[] {
    return [...new Set(markers)].sort((a, b) => a.localeCompare(b));
}

/** Build a preset from the panel's current channel rows. */
export function captureChannelDisplayPreset(
    name: string,
    input: ChannelPresetCaptureInput,
): ChannelDisplayPreset | null {
    const trimmed = name.trim();
    if (!trimmed) return null;

    const rows: ChannelDisplayPresetRow[] = [];
    const count = Math.min(
        MAX_CHANNELS,
        input.selections.length,
        input.colors.length,
        input.contrastLimits.length,
        input.channelsVisible.length,
    );

    for (let i = 0; i < count; i++) {
        const c = input.selections[i]?.c ?? 0;
        const marker = input.channelNames[c];
        if (!marker) continue;
        const color = input.colors[i];
        const limits = input.contrastLimits[i];
        if (!color || !limits) continue;
        rows.push({
            marker,
            color: [color[0], color[1], color[2]],
            contrastLimits: [limits[0], limits[1]],
            visible: input.channelsVisible[i] ?? true,
            brightness: input.brightness?.[i] ?? DEFAULT_TONE,
            contrast: input.contrast?.[i] ?? DEFAULT_TONE,
        });
    }

    if (rows.length === 0) return null;

    return {
        name: trimmed,
        panelSignature: sortedUniqueMarkers(rows.map((row) => row.marker)),
        rows,
    };
}

/** How many preset rows resolve to markers on this image. */
export function countResolvablePresetRows(
    preset: ChannelDisplayPreset,
    channelNames: readonly string[],
): number {
    let n = 0;
    for (const row of preset.rows) {
        if (channelNames.includes(row.marker)) n += 1;
    }
    return n;
}

export function presetIsCompatible(preset: ChannelDisplayPreset, channelNames: readonly string[]): boolean {
    return countResolvablePresetRows(preset, channelNames) > 0;
}

/** True when two presets' display rows match (ignores name / signature). */
export function presetRowsEqual(
    a: readonly ChannelDisplayPresetRow[],
    b: readonly ChannelDisplayPresetRow[],
): boolean {
    if (a.length !== b.length) return false;
    return a.every((row, i) => {
        const other = b[i];
        if (!other) return false;
        return (
            row.marker === other.marker &&
            row.visible === other.visible &&
            row.color[0] === other.color[0] &&
            row.color[1] === other.color[1] &&
            row.color[2] === other.color[2] &&
            row.contrastLimits[0] === other.contrastLimits[0] &&
            row.contrastLimits[1] === other.contrastLimits[1] &&
            (row.brightness ?? DEFAULT_TONE) === (other.brightness ?? DEFAULT_TONE) &&
            (row.contrast ?? DEFAULT_TONE) === (other.contrast ?? DEFAULT_TONE)
        );
    });
}

/**
 * Resolve a preset onto this image's `channelNames`.
 * Skips missing markers; returns null when none resolve.
 */
export function applyChannelDisplayPreset(
    preset: ChannelDisplayPreset,
    channelNames: readonly string[],
    layerId: string,
    baseSelection: LayerChannelSelection = { z: 0, c: 0, t: 0 },
): AppliedChannelPreset | null {
    const appliedMarkers: string[] = [];
    const missingMarkers: string[] = [];
    const channelIds: string[] = [];
    const colors: [number, number, number][] = [];
    const contrastLimits: [number, number][] = [];
    const channelsVisible: boolean[] = [];
    const selections: LayerChannelSelection[] = [];
    const brightness: number[] = [];
    const contrast: number[] = [];

    for (const row of preset.rows) {
        if (channelIds.length >= MAX_CHANNELS) break;
        const c = channelNames.indexOf(row.marker);
        if (c < 0) {
            missingMarkers.push(row.marker);
            continue;
        }
        channelIds.push(createChannelId(layerId, channelIds.length));
        colors.push([row.color[0], row.color[1], row.color[2]]);
        contrastLimits.push([row.contrastLimits[0], row.contrastLimits[1]]);
        channelsVisible.push(row.visible);
        selections.push({ ...baseSelection, c });
        brightness.push(row.brightness ?? DEFAULT_TONE);
        contrast.push(row.contrast ?? DEFAULT_TONE);
        appliedMarkers.push(row.marker);
    }

    if (channelIds.length === 0) return null;

    return {
        channels: { channelIds, colors, contrastLimits, channelsVisible, selections },
        brightness,
        contrast,
        appliedMarkers,
        missingMarkers,
    };
}

/** Insert or replace a preset by name (case-sensitive). */
export function upsertChannelDisplayPreset(
    presets: readonly ChannelDisplayPreset[],
    preset: ChannelDisplayPreset,
): ChannelDisplayPreset[] {
    const index = presets.findIndex((p) => p.name === preset.name);
    if (index < 0) return [...presets, preset];
    const next = [...presets];
    next[index] = preset;
    return next;
}

export function removeChannelDisplayPreset(
    presets: readonly ChannelDisplayPreset[],
    name: string,
): ChannelDisplayPreset[] {
    return presets.filter((p) => p.name !== name);
}
