import { describe, expect, test } from "vitest";
import {
    applyChannelDisplayPreset,
    captureChannelDisplayPreset,
    presetIsCompatible,
    presetRowsEqual,
    removeChannelDisplayPreset,
    upsertChannelDisplayPreset,
} from "@/react/spatialdata/image_channel_presets";

const channelNames = ["DAPI", "CD8", "CD107", "ATP1A1"];

const captureInput = {
    channelNames,
    selections: [
        { z: 0, c: 0, t: 0 },
        { z: 0, c: 2, t: 0 },
    ],
    colors: [
        [0, 0, 255],
        [255, 0, 0],
    ] satisfies ReadonlyArray<readonly [number, number, number]>,
    contrastLimits: [
        [10, 200],
        [5, 100],
    ] satisfies ReadonlyArray<readonly [number, number]>,
    channelsVisible: [true, false],
    brightness: [0.4, 0.6],
    contrast: [0.5, 0.7],
};

describe("image channel display presets", () => {
    test("capture stores marker names not indices", () => {
        const preset = captureChannelDisplayPreset("nuclear", captureInput);
        expect(preset).not.toBeNull();
        expect(preset?.rows.map((r) => r.marker)).toEqual(["DAPI", "CD107"]);
        expect(preset?.panelSignature).toEqual(["CD107", "DAPI"]);
        expect(preset?.rows[1]?.visible).toBe(false);
        expect(preset?.rows[1]?.color).toEqual([255, 0, 0]);
    });

    test("apply remaps markers to this image's channel indices", () => {
        const preset = captureChannelDisplayPreset("immune", captureInput);
        expect(preset).not.toBeNull();
        if (!preset) return;
        const otherNames = ["CD107", "Something", "DAPI"];
        const applied = applyChannelDisplayPreset(preset, otherNames, "layer-1", { z: 1, c: 0, t: 0 });
        expect(applied).not.toBeNull();
        expect(applied?.appliedMarkers).toEqual(["DAPI", "CD107"]);
        expect(applied?.channels.selections?.map((s) => s.c)).toEqual([2, 0]);
        expect(applied?.channels.selections?.[0]?.z).toBe(1);
        expect(applied?.channels.channelsVisible).toEqual([true, false]);
        expect(applied?.brightness).toEqual([0.4, 0.6]);
    });

    test("apply skips missing markers and fails when none resolve", () => {
        const preset = captureChannelDisplayPreset("nuclear", captureInput);
        expect(preset).not.toBeNull();
        if (!preset) return;
        const partial = applyChannelDisplayPreset(preset, ["CD107"], "layer-1");
        expect(partial?.appliedMarkers).toEqual(["CD107"]);
        expect(partial?.missingMarkers).toEqual(["DAPI"]);

        const none = applyChannelDisplayPreset(preset, ["FoxP3"], "layer-1");
        expect(none).toBeNull();
        expect(presetIsCompatible(preset, ["FoxP3"])).toBe(false);
        expect(presetIsCompatible(preset, ["DAPI"])).toBe(true);
    });

    test("upsert replaces by name; remove filters", () => {
        const a = captureChannelDisplayPreset("a", captureInput);
        const b = captureChannelDisplayPreset("b", captureInput);
        expect(a).not.toBeNull();
        expect(b).not.toBeNull();
        if (!a || !b) return;
        let list = upsertChannelDisplayPreset([], a);
        list = upsertChannelDisplayPreset(list, b);
        expect(list.map((p) => p.name)).toEqual(["a", "b"]);

        const a2 = captureChannelDisplayPreset("a", {
            ...captureInput,
            channelsVisible: [false, true],
        });
        expect(a2).not.toBeNull();
        if (!a2) return;
        list = upsertChannelDisplayPreset(list, a2);
        expect(list).toHaveLength(2);
        expect(list[0]?.rows[0]?.visible).toBe(false);
        const firstRows = list[0]?.rows;
        expect(firstRows).toBeDefined();
        if (!firstRows) return;
        expect(presetRowsEqual(firstRows, a.rows)).toBe(false);

        list = removeChannelDisplayPreset(list, "a");
        expect(list.map((p) => p.name)).toEqual(["b"]);
    });

    test("capture rejects empty name", () => {
        expect(captureChannelDisplayPreset("  ", captureInput)).toBeNull();
    });
});
