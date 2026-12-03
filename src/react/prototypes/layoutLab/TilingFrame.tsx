/** PROTOTYPE (layout lab) — throwaway. What both tiling modes share: the first tiling, the scrolling canvas, saving. */
import { type ReactNode, useEffect, useLayoutEffect, useRef, useState } from "react";
import { gestureStart, gestureStop, type Measurement, meterStart, meterStop } from "@/react/layout/gestures";
import { type Pane, type Tiling, tilePanes } from "@/react/layout/tiling";

const storageName = (engine: string, key: string) => `mdv.layoutLab.${engine}2.${key}`;

/** What an engine last saved for a view; `height` is the canvas's. */
export type SavedTiling<T> = { ids: string[]; height: number; state: T };

export function loadTiling<T>(engine: string, key: string, ids: readonly string[]): SavedTiling<T> | null {
    try {
        const saved: SavedTiling<T> | null = JSON.parse(localStorage.getItem(storageName(engine, key)) ?? "null");
        // used only if it holds exactly this view's charts
        return saved && saved.ids.length === ids.length && ids.every((id) => saved.ids.includes(id)) ? saved : null;
    } catch {
        return null;
    }
}

export function saveTiling<T>(engine: string, key: string, saved: SavedTiling<T>) {
    try {
        localStorage.setItem(storageName(engine, key), JSON.stringify(saved));
    } catch {
        // best effort: the lab works without it
    }
}

export function clearTilings(key: string) {
    try {
        for (const engine of ["tiling", "mosaic"]) localStorage.removeItem(storageName(engine, key));
    } catch {
        // nothing to clear
    }
}

/** Starts a gesture, whose charts redraw when the function it returns is called. */
export function startGesture(label: string, onMeasured: (m: Measurement) => void) {
    gestureStart();
    meterStart();
    let ended = false;
    return () => {
        if (ended) return;
        ended = true;
        gestureStop();
        void meterStop(label).then(onMeasured);
    };
}

export default function TilingFrame({
    panes,
    savedHeight,
    children,
}: {
    panes: readonly Pane[];
    savedHeight?: number;
    children: (tiling: Tiling) => ReactNode;
}) {
    const scrollRef = useRef<HTMLDivElement>(null);
    const [tiling, setTiling] = useState<Tiling>();
    const first = useRef(panes);
    useLayoutEffect(() => {
        const el = scrollRef.current;
        if (el) setTiling(tilePanes(first.current, { width: el.clientWidth, height: el.clientHeight }));
    }, []);
    // a gesture still running when the engine unmounts must not leave redraws held back
    useEffect(() => gestureStop, []);
    return (
        <div ref={scrollRef} className="lab-scroll lab-canvas lab-tiling">
            {tiling && (
                <div style={{ height: savedHeight ?? tiling.height, minHeight: "100%", position: "relative" }}>
                    {children(tiling)}
                </div>
            )}
        </div>
    );
}
