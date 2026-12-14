import {
    FormControl,
    InputLabel,
    ListItemText,
    ListSubheader,
    MenuItem,
    Select,
    type SelectChangeEvent,
} from "@mui/material";
import { useEffect, useState } from "react";
import { createPortal } from "react-dom";
import type { ComputedNodeSpec } from "../computedSpec";
import type { MaskSampling } from "../raster/resampledSupport.PROTOTYPE";
import { type ElementGrid, type GridRelation, gridRelation, type StoreImages } from "./imageReadOptions";

/**
 * PROTOTYPE, throwaway (branch prototype/zonal-mask-acquired-area). Not for main.
 *
 * Question: what would bringing back V2's dropped "where any channel of another image ≠ 0" mask
 * mean, with elements of one coordinate system lining up by their transformations? Two variants
 * of the patch-statistics mask picker, switchable via `?variant=`:
 *  A. V2 as merged: labels elements only, refused unless on the image's pixels.
 *  B. Images too (their acquired area); any mask is placed by its transformation, and how it is
 *     sampled onto the image's pixels is a choice (nearest, or by the area it covers).
 */
export type MaskVariant = "A" | "B";
export const MASK_VARIANTS: Record<MaskVariant, string> = {
    A: "V2 as merged: labels only, same pixels",
    B: "Images too, placed by transformation",
};

export function useMaskVariant(): MaskVariant {
    const read = () => {
        const v = new URLSearchParams(window.location.search).get("variant");
        return v === "B" ? v : "A";
    };
    const [v, setV] = useState<MaskVariant>(read);
    useEffect(() => {
        const on = () => setV(read());
        window.addEventListener("popstate", on);
        window.addEventListener("maskvariant", on);
        return () => {
            window.removeEventListener("popstate", on);
            window.removeEventListener("maskvariant", on);
        };
    }, []);
    return v;
}

function setVariant(v: MaskVariant) {
    const url = new URL(window.location.href);
    url.searchParams.set("variant", v);
    window.history.replaceState(null, "", url);
    window.dispatchEvent(new Event("maskvariant"));
}

/** A mask choice: the element. */
export type MaskChoice = { element: string };

type Option = { kind: "labels" | "images"; name: string; levels: number; relation?: GridRelation };

/** The masks a variant offers for `image`, each with how its grid relates to the image's. */
export function maskOptions(store: StoreImages, image: string, variant: MaskVariant): Option[] {
    const own = store.images.find((i) => i.name === image)?.grid;
    const rel = (g?: ElementGrid) => (own && g ? gridRelation(own, g) : undefined);
    const labels = store.labels.map((l): Option => ({ kind: "labels", ...l, relation: rel(l.grid) }));
    if (variant === "A") return labels;
    const images = store.images
        .filter((i) => i.name !== image)
        .map((i): Option => ({ kind: "images", name: i.name, levels: i.levels, relation: rel(i.grid) }));
    return [...labels, ...images];
}

function caption(o: Option, variant: MaskVariant) {
    const what = o.kind === "labels" ? "label ≠ 0" : "any channel ≠ 0: its acquired area";
    if (!o.relation || o.relation.same) return `${what} · same pixels as the image`;
    if (variant === "B") return `${what} · placed by its transformation (${o.relation.why})`;
    return `${what} · other pixels (${o.relation.why}): the node refuses it`;
}

export function MaskPickerPrototype({
    id,
    store,
    image,
    variant,
    value,
    onChange,
}: {
    id: string;
    store: StoreImages;
    image: string;
    variant: MaskVariant;
    value: string | undefined;
    onChange(choice: MaskChoice | undefined): void;
}) {
    const options = maskOptions(store, image, variant);
    const pick = (e: SelectChangeEvent) => {
        const name = e.target.value;
        const o = options.find((x) => x.name === name);
        if (!o) return onChange(undefined);
        onChange({ element: name });
    };
    const item = (o: Option) => (
        <MenuItem key={o.name} value={o.name}>
            <ListItemText
                primary={o.kind === "labels" ? `Where ${o.name} ≠ 0` : `Where any channel of ${o.name} ≠ 0`}
                secondary={caption(o, variant)}
                secondaryTypographyProps={{
                    color: o.relation && !o.relation.same ? (variant === "B" ? "info" : "error") : undefined,
                }}
            />
        </MenuItem>
    );
    const labels = options.filter((o) => o.kind === "labels");
    const images = options.filter((o) => o.kind === "images");
    const listed = value === undefined || options.some((o) => o.name === value);
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>Mask</InputLabel>
            <Select
                labelId={id}
                label="Mask"
                value={value ?? ""}
                displayEmpty
                onChange={pick}
                renderValue={(v) => {
                    if (!v) return "No mask";
                    const o = options.find((x) => x.name === v);
                    return o?.kind === "images" ? `Where any channel of ${v} ≠ 0` : `Where ${v} ≠ 0`;
                }}
            >
                <MenuItem value="">No mask</MenuItem>
                {images.length > 0 && <ListSubheader>Labels elements</ListSubheader>}
                {labels.map(item)}
                {images.length > 0 && <ListSubheader>Other images (their acquired area)</ListSubheader>}
                {images.map(item)}
                {!listed && <MenuItem value={value}>Where {value} ≠ 0 (not offered in this variant)</MenuItem>}
            </Select>
        </FormControl>
    );
}

const SAMPLING_LABELS: Record<MaskSampling | "", string> = {
    "": "Default: as stored on the same pixels, else nearest",
    nearest: "Nearest: the pixel centre (store's pyramid when coarser)",
    "area-half": "Area: counts where at least half the pixel is masked",
    "area-any": "Area: counts where any part of the pixel is masked",
};

/** How the mask is sampled onto the image's pixels; empty for the default. */
export function SamplingPickerPrototype({
    id,
    value,
    onChange,
}: {
    id: string;
    value: MaskSampling | undefined;
    onChange(s: MaskSampling | undefined): void;
}) {
    return (
        <FormControl fullWidth size="small">
            <InputLabel id={id}>Mask sampling (PROTOTYPE)</InputLabel>
            <Select
                labelId={id}
                label="Mask sampling (PROTOTYPE)"
                value={value ?? ""}
                displayEmpty
                onChange={(e) => onChange((e.target.value || undefined) as MaskSampling | undefined)}
            >
                {(Object.keys(SAMPLING_LABELS) as (MaskSampling | "")[]).map((k) => (
                    <MenuItem key={k} value={k}>
                        {SAMPLING_LABELS[k]}
                    </MenuItem>
                ))}
            </Select>
        </FormControl>
    );
}

/** The floating variant switcher: ← and → cycle, outside inputs. Dev builds only. */
export function PrototypeSwitcher({ current }: { current: MaskVariant }) {
    const keys = Object.keys(MASK_VARIANTS) as MaskVariant[];
    const step = (d: number) => setVariant(keys[(keys.indexOf(current) + d + keys.length) % keys.length]);
    useEffect(() => {
        const on = (e: KeyboardEvent) => {
            const t = e.target as HTMLElement | null;
            if (t?.closest("input, textarea, [contenteditable], [role=listbox], [role=combobox]")) return;
            if (e.key === "ArrowLeft") step(-1);
            if (e.key === "ArrowRight") step(1);
        };
        window.addEventListener("keydown", on);
        return () => window.removeEventListener("keydown", on);
    });
    if (!import.meta.env.DEV) return null;
    return createPortal(
        <div
            style={{
                position: "fixed",
                bottom: 16,
                left: "50%",
                transform: "translateX(-50%)",
                zIndex: 99999,
                background: "#111",
                color: "#fff",
                borderRadius: 999,
                padding: "6px 10px",
                boxShadow: "0 4px 16px rgba(0,0,0,0.4)",
                display: "flex",
                gap: 12,
                alignItems: "center",
                font: "13px system-ui",
            }}
        >
            <button type="button" onClick={() => step(-1)} style={{ color: "#fff" }}>
                ←
            </button>
            <span>
                PROTOTYPE mask · {current} ({MASK_VARIANTS[current]})
            </span>
            <button type="button" onClick={() => step(1)} style={{ color: "#fff" }}>
                →
            </button>
        </div>,
        document.body,
    );
}

/**
 * The node's mask as stored (its image and mask inputs, and the read options of `params.images`),
 * and what resampling cost on the last run, so each variant's shape and price are on screen.
 */
export function MaskShapePrototype({ spec, status }: { spec?: ComputedNodeSpec; status?: string }) {
    const [, tick] = useState(0);
    // the cost is counted outside React: look again as the run's status moves
    useEffect(() => {
        tick((n) => n + 1);
    }, [status]);
    if (!spec) return null;
    const { regions: _r, frame: _f, ...images } = spec.inputs;
    const shown = { inputs: images, "params.images": spec.params.images, level: spec.params.level };
    const mask = Object.values((spec.params.images ?? {}) as Record<string, { mask?: unknown }>)[0]?.mask;
    const input = typeof mask === "string" ? mask : (mask as { input?: string } | undefined)?.input;
    const element = input ? (spec.inputs[input] as { element?: string } | undefined)?.element : undefined;
    const level = spec.params.level;
    const sampling = typeof mask === "object" ? (mask as { sampling?: MaskSampling }).sampling : undefined;
    // the last resample of this mask at this level (a cached result runs nothing new)
    const cost = element
        ? window.__maskResample
              ?.filter((c) => c.mask === element && c.level === level && c.sampling === (sampling ?? "nearest"))
              .at(-1)
        : undefined;
    return (
        <div style={{ border: "1px dashed #c60", borderRadius: 4, padding: 6, fontSize: 11 }}>
            <div style={{ color: "#c60", fontWeight: 600 }}>PROTOTYPE · the node as stored</div>
            <pre style={{ margin: 0, whiteSpace: "pre-wrap" }}>{JSON.stringify(shown, null, 1)}</pre>
            {cost && (
                <div style={{ marginTop: 4 }}>
                    Placed {cost.mask} onto {cost.image} (level {cost.level}) by {cost.sampling}, from its level{" "}
                    {cost.maskLevel} at {cost.samples} point(s) a pixel: {cost.tiles} tiles made, {cost.maskTileReads}{" "}
                    mask tile reads ({(cost.maskTileReads / Math.max(1, cost.tiles)).toFixed(1)} per tile)
                </div>
            )}
        </div>
    );
}
