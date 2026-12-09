/**
 * Where the inspector is: docked beside the canvas at a width, or floating over it. Kept in this
 * browser only, as a convenience: it is not part of a view, and a project opened elsewhere starts
 * from the default.
 */

export type FloatRect = { x: number; y: number; width: number; height: number };
export type Size = { width: number; height: number };
export type InspectorPlacement = { floating: boolean; width: number; rect?: FloatRect };

export const DOCK_WIDTH = { min: 280, initial: 340, max: 720 } as const;
/** the canvas keeps at least this much room beside the docked inspector */
const CANVAS_MIN = 320;
const FLOAT_MIN = { width: 280, height: 220 } as const;
const MARGIN = 12;
const STORAGE_KEY = "mdv.workspace.inspector";

export const DEFAULT_PLACEMENT: InspectorPlacement = { floating: false, width: DOCK_WIDTH.initial };

const clamp = (value: number, min: number, max: number) => Math.min(Math.max(value, min), Math.max(min, max));

/** A docked width that leaves the canvas room, within `available`, the width of the canvas and inspector together. */
export function clampDockWidth(width: number, available: number): number {
    return Math.round(clamp(width, DOCK_WIDTH.min, Math.min(DOCK_WIDTH.max, available - CANVAS_MIN)));
}

/** Keeps a floating inspector inside `bounds`, at no less than its smallest size. */
export function clampFloat(rect: FloatRect, bounds: Size): FloatRect {
    const width = clamp(rect.width, FLOAT_MIN.width, bounds.width);
    const height = clamp(rect.height, FLOAT_MIN.height, bounds.height);
    return {
        x: Math.round(clamp(rect.x, 0, bounds.width - width)),
        y: Math.round(clamp(rect.y, 0, bounds.height - height)),
        width: Math.round(width),
        height: Math.round(height),
    };
}

/** Where the inspector first floats: at the top right, as wide as it was docked. */
export function initialFloat(bounds: Size, width: number): FloatRect {
    const height = Math.min(bounds.height - 2 * MARGIN, 640);
    return clampFloat({ x: bounds.width - width - MARGIN, y: MARGIN, width, height }, bounds);
}

const isNumber = (value: unknown): value is number => typeof value === "number" && Number.isFinite(value);

function readRect(value: unknown): FloatRect | undefined {
    if (!value || typeof value !== "object") return undefined;
    const { x, y, width, height } = { x: undefined, y: undefined, width: undefined, height: undefined, ...value };
    return isNumber(x) && isNumber(y) && isNumber(width) && isNumber(height) ? { x, y, width, height } : undefined;
}

/** What was stored, or the default for anything missing or not understood. */
export function parsePlacement(stored: string | null): InspectorPlacement {
    if (!stored) return DEFAULT_PLACEMENT;
    let value: unknown;
    try {
        value = JSON.parse(stored);
    } catch {
        return DEFAULT_PLACEMENT;
    }
    if (!value || typeof value !== "object") return DEFAULT_PLACEMENT;
    const { floating, width, rect } = { floating: undefined, width: undefined, rect: undefined, ...value };
    return {
        floating: floating === true,
        width: isNumber(width) ? width : DEFAULT_PLACEMENT.width,
        rect: readRect(rect),
    };
}

export function loadPlacement(): InspectorPlacement {
    try {
        return parsePlacement(window.localStorage?.getItem(STORAGE_KEY) ?? null);
    } catch {
        return DEFAULT_PLACEMENT;
    }
}

export function savePlacement(placement: InspectorPlacement) {
    try {
        window.localStorage?.setItem(STORAGE_KEY, JSON.stringify(placement));
    } catch {
        // a private window, or storage that is full or blocked: the placement lasts until the page closes
    }
}
