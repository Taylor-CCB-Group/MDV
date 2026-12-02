/**
 * Gestures on any layout engine, and their measurement. While a chart is being dragged or resized,
 * hosts hold back chart redraws and do them once when the gesture ends. Every engine reports its
 * gestures here.
 */

let gestureActive = false;
const gestureEnd = new Set<() => void>();
export const isGestureActive = () => gestureActive;
export function gestureStart() {
    gestureActive = true;
}
export function gestureStop() {
    gestureActive = false;
    for (const fn of [...gestureEnd]) fn();
}
export function onGestureEnd(fn: () => void) {
    gestureEnd.add(fn);
    return () => gestureEnd.delete(fn);
}

/* ---------------- interaction meter ---------------- */

export type Measurement = {
    label: string;
    frames: number;
    avgFps: number;
    worstFrameMs: number;
    longFrames: number;
    setSizeCalls: number;
};

let setSizeCalls = 0;
export function countSetSize() {
    setSizeCalls++;
}

let raf = 0;
let last = 0;
let deltas: number[] = [];
let startCalls = 0;

export function meterStart() {
    cancelAnimationFrame(raf);
    deltas = [];
    startCalls = setSizeCalls;
    last = performance.now();
    const tick = (t: number) => {
        deltas.push(t - last);
        last = t;
        raf = requestAnimationFrame(tick);
    };
    raf = requestAnimationFrame(tick);
}

/** Stops the meter; `settleMs` keeps counting resizes the debounced hosts fire after release. */
export function meterStop(label: string, settleMs = 250): Promise<Measurement> {
    cancelAnimationFrame(raf);
    const frameDeltas = deltas.slice(1);
    return new Promise((resolve) => {
        setTimeout(() => {
            const total = frameDeltas.reduce((a, b) => a + b, 0);
            const m: Measurement = {
                label,
                frames: frameDeltas.length,
                avgFps: frameDeltas.length ? Math.round((1000 * frameDeltas.length) / total) : 0,
                worstFrameMs: Math.round(Math.max(0, ...frameDeltas)),
                longFrames: frameDeltas.filter((d) => d > 50).length,
                setSizeCalls: setSizeCalls - startCalls,
            };
            const w = window as unknown as { __layoutLab?: Measurement[] };
            w.__layoutLab = [...(w.__layoutLab ?? []), m];
            console.info("[layout]", m);
            resolve(m);
        }, settleMs);
    });
}
