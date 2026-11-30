/** PROTOTYPE — the selected chart's own selection tools, which it renders here instead of over its plot. */
import { useEffect, useRef } from "react";
import type { LegacyChartAdapter, LegacyChartSummary } from "./LegacyChartAdapter";

export default function WorkspaceToolRail({
    chart,
    adapter,
}: {
    chart?: LegacyChartSummary;
    adapter: LegacyChartAdapter;
}) {
    const railRef = useRef<HTMLElement>(null);
    const chartId = chart?.id;
    useEffect(() => {
        if (!chartId) return;
        const host = adapter.toolHost(chartId);
        railRef.current?.prepend(host);
        return () => host.remove();
    }, [adapter, chartId]);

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
