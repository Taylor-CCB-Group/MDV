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
import { type ElementGrid, type GridRelation, gridRelation, type StoreImages } from "./imageReadOptions";

/**
 * PROTOTYPE, throwaway (branch prototype/zonal-mask-acquired-area). Not for main.
 *
 * Question: what would bringing back V2's dropped "where any channel of another image ≠ 0" mask
 * mean? Three variants of the patch-statistics mask picker, switchable via `?variant=`:
 *  A. V2 as merged: labels elements only.
 *  B. Images too (their acquired area); a mask on another grid is refused, as V2 refuses labels.
 *  C. Images too; a mask on another grid is resampled onto the image's grid (nearest).
 */
export type MaskVariant = "A" | "B" | "C";
export const MASK_VARIANTS: Record<MaskVariant, string> = {
    A: "V2 as merged: labels only",
    B: "Images too, other grids refused",
    C: "Images too, other grids resampled",
};

export function useMaskVariant(): MaskVariant {
    const read = () => {
        const v = new URLSearchParams(window.location.search).get("variant");
        return v === "B" || v === "C" ? v : "A";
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

/** A mask choice: the element, and whether a mask on another grid is resampled. */
export type MaskChoice = { element: string; resample?: "nearest" };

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
    if (!o.relation || o.relation.same) return `${what} · same grid`;
    if (variant === "C") return `${what} · another grid (${o.relation.why}): resampled, nearest`;
    return `${what} · another grid (${o.relation.why}): the node refuses it`;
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
        const resample = variant === "C" && o.relation && !o.relation.same ? ("nearest" as const) : undefined;
        onChange({ element: name, ...(resample ? { resample } : {}) });
    };
    const item = (o: Option) => (
        <MenuItem key={o.name} value={o.name}>
            <ListItemText
                primary={o.kind === "labels" ? `Where ${o.name} ≠ 0` : `Where any channel of ${o.name} ≠ 0`}
                secondary={caption(o, variant)}
                secondaryTypographyProps={{
                    color: o.relation && !o.relation.same ? (variant === "C" ? "info" : "error") : undefined,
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
    // the last resample of this mask at this level (a cached result runs nothing new)
    const cost = element
        ? window.__maskResample?.filter((c) => c.mask === element && c.level === level).at(-1)
        : undefined;
    return (
        <div style={{ border: "1px dashed #c60", borderRadius: 4, padding: 6, fontSize: 11 }}>
            <div style={{ color: "#c60", fontWeight: 600 }}>PROTOTYPE · the node as stored</div>
            <pre style={{ margin: 0, whiteSpace: "pre-wrap" }}>{JSON.stringify(shown, null, 1)}</pre>
            {cost && (
                <div style={{ marginTop: 4 }}>
                    Resampled {cost.mask} (its level {cost.maskLevel}) onto {cost.image} (level {cost.level}):{" "}
                    {cost.tiles} tiles made, {cost.maskTileReads} mask tile reads (
                    {(cost.maskTileReads / Math.max(1, cost.tiles)).toFixed(1)} per tile), {cost.ms.toFixed(0)} ms in
                    tile making ({(cost.ms / Math.max(1, cost.tiles)).toFixed(1)} ms per tile, mostly waiting on reads)
                </div>
            )}
        </div>
    );
}
