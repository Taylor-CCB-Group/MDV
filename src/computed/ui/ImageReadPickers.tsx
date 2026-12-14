import { Checkbox, FormControl, FormControlLabel, InputLabel, ListItemText, MenuItem, Select } from "@mui/material";
import type { ReactNode } from "react";
import type { ChannelRef } from "../ops/zonalStats";
import { channelOptions, levelLabel, levelOptions, type StoreImages } from "./imageReadOptions";

/**
 * Pickers for what a node reads of an image source: the image, its channels, the read options
 * (acquired area, mask) and the resolution. Controlled, and given a description of the store, so
 * they never read the graph: the patch-statistics panel uses them, and the inspector (V4) will.
 */

function Labeled({ id, label, children }: { id: string; label: string; children: ReactNode }) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>{label}</InputLabel>
            {children}
        </FormControl>
    );
}

/** One of the store's images, by element name. */
export function ImagePicker({
    id,
    store,
    value,
    onChange,
}: {
    id: string;
    store: StoreImages;
    value: string;
    onChange(element: string): void;
}) {
    return (
        <Labeled id={id} label="Image">
            <Select
                labelId={id}
                label="Image"
                value={store.images.some((i) => i.name === value) ? value : ""}
                onChange={(e) => onChange(e.target.value)}
            >
                {store.images.map((i) => (
                    <MenuItem key={i.name} value={i.name}>
                        {i.name}
                    </MenuItem>
                ))}
            </Select>
        </Labeled>
    );
}

/** An image's channels, ticked by OME label (by index where a label repeats or is missing). */
export function ChannelChecklist({
    id,
    labels,
    value,
    onToggle,
    disabled,
}: {
    id: string;
    /** The image's channel labels, undefined where one has none. */
    labels: readonly (string | undefined)[];
    value: readonly ChannelRef[];
    /** A channel ticked (`on`) or unticked. */
    onToggle(ref: ChannelRef, on: boolean): void;
    disabled?: boolean;
}) {
    const options = channelOptions(labels);
    const picked = options.filter((o) => value.includes(o.ref));
    return (
        <Labeled id={id} label="Channels">
            <Select
                labelId={id}
                label="Channels"
                multiple
                disabled={disabled}
                value={picked.map((o) => String(o.index))}
                onChange={(e) => {
                    const v = e.target.value;
                    const now = new Set(typeof v === "string" ? v.split(",") : v);
                    for (const o of options) {
                        const on = now.has(String(o.index));
                        if (on !== value.includes(o.ref)) onToggle(o.ref, on);
                    }
                }}
                renderValue={() => picked.map((o) => o.label).join(", ")}
            >
                {options.map((o) => (
                    <MenuItem key={o.index} value={String(o.index)}>
                        <Checkbox size="small" checked={value.includes(o.ref)} />
                        <ListItemText primary={o.label} />
                    </MenuItem>
                ))}
            </Select>
        </Labeled>
    );
}

/** The acquired-area read option: count a pixel only where any channel of the image is non-zero. */
export function AcquiredAreaToggle({ value, onChange }: { value: boolean; onChange(on: boolean): void }) {
    return (
        <FormControlLabel
            control={<Checkbox size="small" checked={value} onChange={(e) => onChange(e.target.checked)} />}
            label="Only where the image was acquired (any channel ≠ 0)"
        />
    );
}

/** The mask read option: none, or a labels element of the store. */
export function MaskPicker({
    id,
    store,
    value,
    onChange,
}: {
    id: string;
    store: StoreImages;
    value: string | undefined;
    onChange(element: string | undefined): void;
}) {
    const listed = value === undefined || store.labels.some((l) => l.name === value);
    return (
        <Labeled id={id} label="Mask">
            <Select
                labelId={id}
                label="Mask"
                value={value ?? ""}
                displayEmpty
                onChange={(e) => onChange(e.target.value || undefined)}
            >
                <MenuItem value="">No mask</MenuItem>
                {store.labels.map((l) => (
                    <MenuItem key={l.name} value={l.name}>
                        Where {l.name} ≠ 0
                    </MenuItem>
                ))}
                {!listed && <MenuItem value={value}>Where {value} ≠ 0</MenuItem>}
            </Select>
        </Labeled>
    );
}

/** The pyramid level a node reads at: the levels its image and mask both have. */
export function LevelPicker({
    id,
    levelCounts,
    value,
    onChange,
}: {
    id: string;
    levelCounts: readonly number[];
    value: number;
    onChange(level: number): void;
}) {
    return (
        <Labeled id={id} label="Resolution">
            <Select labelId={id} label="Resolution" value={value} onChange={(e) => onChange(Number(e.target.value))}>
                {levelOptions(levelCounts, value).map((l) => (
                    <MenuItem key={l} value={l}>
                        {levelLabel(l)}
                    </MenuItem>
                ))}
            </Select>
        </Labeled>
    );
}
