import { Button, MenuItem, TextField, Typography } from "@mui/material";
import { runInAction, toJS } from "mobx";
import { observer } from "mobx-react-lite";
import { useMemo, useState } from "react";
import type { SpatialDataMdvReactConfig } from "@/react/components/SpatialDataMDVReact";
import { useConfig, useViewManager } from "@/react/hooks";
import {
    applyChannelDisplayPreset,
    captureChannelDisplayPreset,
    type ChannelDisplayPreset,
    presetIsCompatible,
    presetRowsEqual,
    removeChannelDisplayPreset,
    upsertChannelDisplayPreset,
} from "@/react/spatialdata/image_channel_presets";
import { useSpatialImagePanelContext } from "./ImageLayerPanel";

/**
 * QuPath-style Settings bar: save / load named channel display presets on the chart config.
 * Select picks an existing preset; the name field + Save writes a new/updated one and persists the view.
 */
const ChannelPresetsBar = observer(function ChannelPresetsBar() {
    const spatial = useSpatialImagePanelContext();
    const config = useConfig<SpatialDataMdvReactConfig>();
    const viewManager = useViewManager();
    const [selectedName, setSelectedName] = useState<string | null>(null);
    const [draftName, setDraftName] = useState("");
    const [status, setStatus] = useState<string | null>(null);

    const persistView = (okMessage: string) => {
        void viewManager
            .saveView()
            .then(() => setStatus(okMessage))
            .catch(() =>
                setStatus(`${okMessage} — use Save view if it does not survive reload`),
            );
    };

    // Plain snapshot: MUI selects mishandle MobX observable arrays as option lists.
    // Read during render so `observer` tracks Save/Delete replacements.
    const presets = toJS(config.imageChannelPresets ?? []) as ChannelDisplayPreset[];

    const captureInput = useMemo(() => {
        if (!spatial) return null;
        return {
            channelNames: spatial.channelNames,
            selections: spatial.selections,
            colors: spatial.colors,
            contrastLimits: spatial.contrastLimits,
            channelsVisible: spatial.channelsVisible,
            brightness: spatial.brightness,
            contrast: spatial.contrast,
        };
    }, [spatial]);

    const selectedPreset = useMemo(
        () => (selectedName ? (presets.find((p) => p.name === selectedName) ?? null) : null),
        [presets, selectedName],
    );

    const isDirty = useMemo(() => {
        if (!selectedPreset || !captureInput) return false;
        const current = captureChannelDisplayPreset(selectedPreset.name, captureInput);
        if (!current) return true;
        return !presetRowsEqual(selectedPreset.rows, current.rows);
    }, [captureInput, selectedPreset]);

    if (!spatial || !captureInput) return null;

    const applyPreset = (preset: ChannelDisplayPreset) => {
        const base = spatial.selections[0] ?? { z: 0, c: 0, t: 0 };
        const applied = applyChannelDisplayPreset(preset, spatial.channelNames, spatial.layerId, base);
        if (!applied) {
            setStatus(`Preset “${preset.name}” has no markers on this image`);
            return;
        }
        spatial.setChannels(applied.channels);
        spatial.patchVivLayerProps({ brightness: applied.brightness, contrast: applied.contrast });
        setSelectedName(preset.name);
        setDraftName(preset.name);
        setStatus(
            applied.missingMarkers.length > 0
                ? `Applied ${applied.appliedMarkers.length}; missing ${applied.missingMarkers.join(", ")}`
                : `Loaded “${preset.name}”`,
        );
    };

    const savePreset = () => {
        const name = (draftName.trim() || selectedName || "").trim();
        if (!name) {
            setStatus("Type a name, then Save");
            return;
        }
        const preset = captureChannelDisplayPreset(name, captureInput);
        if (!preset) {
            setStatus("Nothing to save — add a channel first");
            return;
        }
        runInAction(() => {
            config.imageChannelPresets = upsertChannelDisplayPreset(
                toJS(config.imageChannelPresets ?? []) as ChannelDisplayPreset[],
                preset,
            );
        });
        setSelectedName(preset.name);
        setDraftName(preset.name);
        persistView(
            `Saved “${preset.name}” (${preset.rows.length} channel${preset.rows.length === 1 ? "" : "s"})`,
        );
    };

    const deletePreset = () => {
        if (!selectedName) return;
        const removed = selectedName;
        runInAction(() => {
            config.imageChannelPresets = removeChannelDisplayPreset(
                toJS(config.imageChannelPresets ?? []) as ChannelDisplayPreset[],
                removed,
            );
        });
        setSelectedName(null);
        setDraftName("");
        persistView(`Deleted “${removed}”`);
    };

    const selectValue = !isDirty && selectedPreset ? selectedPreset.name : "";

    return (
        <div className="flex flex-col gap-1">
            <div className="flex flex-wrap items-center gap-1">
                <Typography variant="caption" color="text.secondary" className="shrink-0 pr-1">
                    Settings
                </Typography>
                <TextField
                    select
                    size="small"
                    sx={{ minWidth: 120, flex: 1 }}
                    value={selectValue}
                    slotProps={{
                        htmlInput: { "aria-label": "Channel display preset" },
                        select: { displayEmpty: true },
                    }}
                    onChange={(event) => {
                        const name = event.target.value;
                        if (!name) {
                            setSelectedName(null);
                            return;
                        }
                        const preset = presets.find((p) => p.name === name);
                        if (!preset) return;
                        if (!presetIsCompatible(preset, spatial.channelNames)) {
                            setStatus(`“${preset.name}” has no matching markers here`);
                            return;
                        }
                        applyPreset(preset);
                    }}
                >
                    <MenuItem value="">
                        <em>
                            {presets.length === 0 ? "No presets yet" : isDirty ? "Custom" : "Preset…"}
                        </em>
                    </MenuItem>
                    {presets.map((preset) => (
                        <MenuItem
                            key={preset.name}
                            value={preset.name}
                            disabled={!presetIsCompatible(preset, spatial.channelNames)}
                        >
                            {preset.name}
                        </MenuItem>
                    ))}
                </TextField>
                <TextField
                    size="small"
                    sx={{ minWidth: 100, flex: 1 }}
                    value={draftName}
                    placeholder="Name"
                    onChange={(event) => setDraftName(event.target.value)}
                    slotProps={{
                        htmlInput: { "aria-label": "Preset name to save", autoComplete: "off" },
                    }}
                />
                <Button size="small" variant="outlined" onClick={savePreset}>
                    Save
                </Button>
                <Button size="small" variant="text" disabled={!selectedName} onClick={deletePreset}>
                    Delete
                </Button>
            </div>
            {status ? (
                <Typography variant="caption" color="text.secondary">
                    {status}
                </Typography>
            ) : (
                <Typography variant="caption" color="text.secondary">
                    Type a name and Save — stores the preset and saves the view so it survives reload.
                </Typography>
            )}
        </div>
    );
});

export default ChannelPresetsBar;
