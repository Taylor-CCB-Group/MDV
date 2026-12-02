/** PROTOTYPE — shows a chart in its card, and redraws it once the card's size settles. */
import { useLayoutEffect, useRef } from "react";
import { isGestureActive, onGestureEnd } from "@/react/layout/gestures";
import type { CardRuntime } from "./types";

export default function ChartHost({ runtime, chartId }: { runtime: CardRuntime; chartId: string }) {
    const slotRef = useRef<HTMLDivElement>(null);

    useLayoutEffect(() => {
        const slot = slotRef.current;
        if (!slot) return;
        const hosted = runtime.hostChart(chartId, slot);
        const unwatch = runtime.watchChart(chartId);
        let timer = 0;
        let pending = false;
        const redraw = () => {
            pending = false;
            hosted.notifySizeSettled();
        };
        const observer = new ResizeObserver(() => {
            window.clearTimeout(timer);
            if (isGestureActive()) {
                pending = true;
                return;
            }
            timer = window.setTimeout(redraw, 30);
        });
        observer.observe(slot);
        const offGestureEnd = onGestureEnd(() => {
            if (!pending) return;
            window.clearTimeout(timer);
            timer = window.setTimeout(redraw, 220);
        });
        return () => {
            observer.disconnect();
            unwatch();
            offGestureEnd();
            window.clearTimeout(timer);
            hosted.release();
        };
    }, [runtime, chartId]);

    return <div ref={slotRef} className="lab-slot" />;
}
