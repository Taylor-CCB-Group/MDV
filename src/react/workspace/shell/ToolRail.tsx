/** PROTOTYPE — the selected chart's own selection tools, which it renders here instead of over its plot. */
import { useEffect, useRef } from "react";
import type { ChartSummary } from "@/react/chartCard/types";
import type { WorkspaceRuntime } from "../types";
import "./shell.css";

export default function ToolRail({
    chart,
    runtime,
}: {
    chart?: ChartSummary;
    runtime: Pick<WorkspaceRuntime, "toolHost">;
}) {
    const railRef = useRef<HTMLElement>(null);
    const chartId = chart?.id;
    useEffect(() => {
        if (!chartId) return;
        const host = runtime.toolHost(chartId);
        railRef.current?.prepend(host);
        return () => host.remove();
    }, [runtime, chartId]);

    return (
        <nav
            ref={railRef}
            className="workspace-toolrail"
            aria-label={chart ? `Tools for ${chart.title}` : "Chart tools"}
        >
            <span className="workspace-toolrail-empty">{chart ? "No tools" : "No chart selected"}</span>
        </nav>
    );
}
