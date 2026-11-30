/** PROTOTYPE — hosts one opaque legacy chart through LegacyChartAdapter. */
import { useLayoutEffect, useRef } from "react";
import { isGestureActive, onGestureEnd } from "@/react/prototypes/layoutLab/labShared";
import type { LegacyChartAdapter } from "./LegacyChartAdapter";

export default function WorkspaceChartHost({ adapter, chartId }: { adapter: LegacyChartAdapter; chartId: string }) {
    const slotRef = useRef<HTMLDivElement>(null);

    useLayoutEffect(() => {
        const slot = slotRef.current;
        if (!slot) return;
        const hosted = adapter.hostChart(chartId, slot);
        const unwatch = adapter.watchChart(chartId);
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
    }, [adapter, chartId]);

    return <div ref={slotRef} className="lab-slot" />;
}
