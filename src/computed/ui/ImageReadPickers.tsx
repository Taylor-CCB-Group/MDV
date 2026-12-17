import {
    Checkbox,
    FormControl,
    FormControlLabel,
    InputLabel,
    ListItemText,
    ListSubheader,
    MenuItem,
    Select,
} from "@mui/material";
import type { ReactNode } from "react";
import type { ChannelRef } from "../ops/zonalStats";
import {
    channelOptions,
    levelLabel,
    levelOptions,
    type MaskOption,
    maskOptions,
    type StoreImages,
} from "./imageReadOptions";

/**
 * Pickers for what a node reads of an image source: the image, its channels, the read options
 * (acquired area, mask) and the resolution. Controlled, and given a description of the store, so
 * they never read the graph: the patch-statistics panel uses them, and the inspector (V4) will.
 */

function Labeled({
    id,
    label,
    shrink,
    children,
}: {
    id: string;
    label: string;
    /** Keep the label above the field: for a select that shows a value ("No mask") while empty. */
    shrink?: boolean;
    children: ReactNode;
}) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id} shrink={shrink}>
                {label}
            </InputLabel>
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

/**
 * The mask read option: none, a labels element ("label ≠ 0") or another image of the store (any
 * channel ≠ 0: its acquired area). A mask not on the image's pixels says it is placed by its
 * transformation.
 */
export function MaskPicker({
    id,
    store,
    image,
    value,
    onChange,
}: {
    id: string;
    store: StoreImages;
    /** The image the node reads, which is not offered as its own mask. */
    image: string;
    value: string | undefined;
    onChange(element: string | undefined): void;
}) {
    const options = maskOptions(store, image);
    const listed = value === undefined || options.some((o) => o.name === value);
    const title = (o: MaskOption) =>
        o.kind === "labels" ? `Where ${o.name} ≠ 0` : `Where any channel of ${o.name} ≠ 0`;
    const item = (o: MaskOption) => (
        <MenuItem key={o.name} value={o.name}>
            <ListItemText
                primary={title(o)}
                secondary={
                    [o.kind === "images" ? "its acquired area" : "", o.placed ? "placed by its transformation" : ""]
                        .filter(Boolean)
                        .join(" · ") || undefined
                }
            />
        </MenuItem>
    );
    const labels = options.filter((o) => o.kind === "labels");
    const images = options.filter((o) => o.kind === "images");
    return (
        <Labeled id={id} label="Mask" shrink>
            <Select
                labelId={id}
                label="Mask"
                notched
                value={value ?? ""}
                displayEmpty
                onChange={(e) => onChange(e.target.value || undefined)}
                renderValue={(v) => {
                    const o = options.find((x) => x.name === v);
                    return !v ? "No mask" : o ? title(o) : `Where ${v} ≠ 0`;
                }}
            >
                <MenuItem value="">No mask</MenuItem>
                {labels.length > 0 && <ListSubheader>Labels elements</ListSubheader>}
                {labels.map(item)}
                {images.length > 0 && <ListSubheader>Other images</ListSubheader>}
                {images.map(item)}
                {!listed && <MenuItem value={value}>Where {value} ≠ 0</MenuItem>}
            </Select>
        </Labeled>
    );
}

/** The pyramid level a node reads at: the levels its image has. */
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
