/**
 * PROTOTYPE — workspace frame around the first real-chart vertical slice.
 * Persistence and the inspector are deliberately deferred.
 */
import { useEffect, useRef, useState, useSyncExternalStore } from "react";
import { workspacePreviewSetting } from "@/lib/browserSettings";
import InHouseMode from "@/react/prototypes/layoutLab/InHouseMode";
import type { Measurement } from "@/react/prototypes/layoutLab/labShared";
import type { LegacyChartAdapter, LegacyDataSourceSummary, LegacySelectionTool } from "./LegacyChartAdapter";
import WorkspaceCardHeader from "./WorkspaceCardHeader";
import WorkspaceChartHost from "./WorkspaceChartHost";
import { WorkspaceSession, type WorkspaceSnapshot } from "./WorkspaceSession";
import "@/react/prototypes/layoutLab/layoutLab.css";
import "./workspacePrototype.css";

// todo: Update this later for a more singular selection tools buttons, and not having two same buttons on the chart and the dock.
const TOOL_ICONS: Record<LegacySelectionTool, string> = {
    Pan: "✋",
    Rectangle: "▢",
    Polygon: "⬡",
    Freehand: "〰",
    Modify: "⌁",
};

function ViewControls({ adapter, snapshot }: { adapter: LegacyChartAdapter; snapshot: WorkspaceSnapshot }) {
    return (
        <nav className="workspace-viewtabs" aria-label="Project views">
            <button type="button" className="workspace-status-icon" title="Add view" onClick={() => adapter.addView()}>
                <span aria-hidden="true">＋</span>
                <span className="sr-only">Add view</span>
            </button>
            <details className="workspace-status-menu">
                <summary className="workspace-status-icon" title="All views" aria-label="All views">
                    ☰
                </summary>
                <div className="workspace-popover workspace-view-list" role="menu">
                    {snapshot.availableViews.map((viewId) => (
                        <button
                            type="button"
                            role="menuitemradio"
                            aria-checked={viewId === snapshot.viewId}
                            key={viewId}
                            disabled={snapshot.status === "loading"}
                            onClick={() => adapter.openView(viewId)}
                        >
                            {viewId}
                        </button>
                    ))}
                </div>
            </details>
            <div className="workspace-viewtab-strip" role="tablist">
                {snapshot.availableViews.map((viewId) => (
                    <button
                        type="button"
                        role="tab"
                        key={viewId}
                        aria-selected={viewId === snapshot.viewId}
                        disabled={snapshot.status === "loading"}
                        title={viewId}
                        onClick={() => adapter.openView(viewId)}
                    >
                        {viewId}
                    </button>
                ))}
            </div>
        </nav>
    );
}

function DataSourceSummary({ dataSources }: { dataSources: readonly LegacyDataSourceSummary[] }) {
    return (
        <details className="workspace-status-menu workspace-data-menu">
            <summary title="Data-source row counts">
                {dataSources.length} data source{dataSources.length === 1 ? "" : "s"}
            </summary>
            <div className="workspace-popover workspace-data-list">
                {dataSources.map((dataSource) => {
                    const percent = dataSource.total ? (100 * dataSource.filtered) / dataSource.total : 0;
                    return (
                        <div className="workspace-data-row" key={dataSource.name}>
                            <div>
                                <strong>{dataSource.name}</strong>
                                <span>
                                    {dataSource.filtered.toLocaleString()} / {dataSource.total.toLocaleString()}
                                </span>
                            </div>
                            <span className="workspace-data-bar">
                                <i style={{ width: `${percent}%` }} />
                            </span>
                        </div>
                    );
                })}
            </div>
        </details>
    );
}

export default function WorkspacePrototype({ adapter }: { adapter: LegacyChartAdapter }) {
    const [session] = useState(() => new WorkspaceSession(adapter.snapshot()));
    const snapshot = useSyncExternalStore(session.subscribe, session.getSnapshot);
    const [measurement, setMeasurement] = useState<Measurement>();
    const [copied, setCopied] = useState(false);
    const [theme, setTheme] = useState(adapter.getTheme());
    const [activeToolByChart, setActiveToolByChart] = useState<Record<string, LegacySelectionTool>>({});
    const [columns, setColumns] = useState(12);
    const canvasRef = useRef<HTMLElement>(null);

    useEffect(
        () =>
            adapter.subscribe((event) => {
                switch (event.type) {
                    case "view-loading":
                        return session.beginViewChange();
                    case "view-ready":
                        return session.replaceView(adapter.snapshot());
                    case "data-changed":
                        return session.updateDataSources(adapter.dataSourceSummaries());
                    case "chart-changed":
                        return session.updateChart(event.chart);
                    case "chart-removed":
                        return session.removeChart(event.chartId);
                    case "chart-added":
                        session.addChart(event.chart, event.copyOf);
                        // once the card has rendered
                        requestAnimationFrame(() =>
                            canvasRef.current
                                ?.querySelector(`[data-chart-id="${CSS.escape(event.chart.id)}"]`)
                                ?.scrollIntoView({ block: "nearest" }),
                        );
                }
            }),
        [adapter, session],
    );

    const { maximisedChartId } = snapshot;
    useEffect(() => {
        if (!maximisedChartId) return;
        const onKey = (e: KeyboardEvent) => {
            if (e.key !== "Escape" || e.defaultPrevented || !(e.target instanceof Element)) return;
            // Escape in a menu, dialog or text field belongs to that
            const inWorkspace = e.target === document.body || canvasRef.current?.contains(e.target);
            if (!inWorkspace || e.target.closest("input, textarea, select, [contenteditable]")) return;
            session.toggleMaximised();
        };
        window.addEventListener("keydown", onKey);
        return () => window.removeEventListener("keydown", onKey);
    }, [maximisedChartId, session]);

    const renderChart = (chartId: string) => {
        const chart = snapshot.charts.find(({ id }) => id === chartId);
        return (
            <>
                {chart && (
                    <WorkspaceCardHeader
                        chart={chart}
                        adapter={adapter}
                        locked={snapshot.lockedChartIds.has(chartId)}
                        maximised={maximisedChartId === chartId}
                        onToggleLock={() => session.toggleLock(chartId)}
                        onToggleMaximised={() => session.toggleMaximised(chartId)}
                    />
                )}
                <WorkspaceChartHost adapter={adapter} chartId={chartId} />
            </>
        );
    };
    const projectTitle = document.title.replace(/^MDV\s*-\s*/, "") || "MDV project";
    const selectedChart = snapshot.charts.find((chart) => chart.id === snapshot.selectedChartIds[0]);
    const chooseChartTool = (tool: LegacySelectionTool) => {
        if (!selectedChart || !adapter.activateSelectionTool(selectedChart.id, tool)) return;
        setActiveToolByChart((active) => ({ ...active, [selectedChart.id]: tool }));
    };

    return (
        <div className="lab-root workspace-prototype" data-workspace-generation={snapshot.generation}>
            <header className="workspace-appbar">
                <div className="workspace-brand">
                    <span className="workspace-prototype-mark">Workspace preview</span>
                    <strong>{projectTitle}</strong>
                </div>
                <span className={`workspace-save-state${snapshot.dirty ? " is-dirty" : ""}`}>
                    {snapshot.dirty ? "Unsaved layout" : "Converted view"}
                </span>
                <span className="workspace-spacer" />
                {measurement && (
                    <span className="lab-results workspace-measurement">
                        {measurement.avgFps} fps · worst {measurement.worstFrameMs} ms
                    </span>
                )}
                <button
                    type="button"
                    className="workspace-button"
                    onClick={() => {
                        void navigator.clipboard?.writeText(
                            JSON.stringify(session.copyableState(adapter.exportView()), null, 2),
                        );
                        setCopied(true);
                        window.setTimeout(() => setCopied(false), 1200);
                    }}
                >
                    {copied ? "Copied" : "Copy JSON"}
                </button>
                <button
                    type="button"
                    className="workspace-icon-button"
                    aria-label={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    title={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    onClick={() => setTheme(adapter.toggleTheme())}
                >
                    {theme === "dark" ? "☀" : "☾"}
                </button>
                <button
                    type="button"
                    className="workspace-button"
                    onClick={() => {
                        workspacePreviewSetting.set("off");
                        window.location.reload();
                    }}
                >
                    Leave preview
                </button>
            </header>

            <div className="workspace-main">
                <nav
                    className="workspace-toolrail"
                    aria-label={selectedChart ? `Tools for ${selectedChart.title}` : "Chart tools"}
                >
                    <span
                        className="workspace-toolrail-chart"
                        title={selectedChart?.title ?? "Select a chart to show its tools"}
                    >
                        {selectedChart ? selectedChart.title.slice(0, 1).toUpperCase() : "–"}
                    </span>
                    {selectedChart?.selectionTools.map((tool) => (
                        <button
                            type="button"
                            key={tool}
                            aria-label={`${tool} in ${selectedChart.title}`}
                            title={`${tool} · ${selectedChart.title}`}
                            aria-pressed={activeToolByChart[selectedChart.id] === tool}
                            onClick={() => chooseChartTool(tool)}
                        >
                            {TOOL_ICONS[tool]}
                        </button>
                    ))}
                    {selectedChart && selectedChart.selectionTools.length === 0 && (
                        <span
                            className="workspace-toolrail-empty"
                            title={`${selectedChart.title} has no selection tools`}
                        >
                            No tools
                        </span>
                    )}
                </nav>
                <main ref={canvasRef} className="workspace-canvas" aria-label="Workspace canvas">
                    {snapshot.status === "loading" ? (
                        <div className="workspace-loading" role="status">
                            Loading view…
                        </div>
                    ) : (
                        <InHouseMode
                            key={`${snapshot.viewId}-${snapshot.generation}`}
                            charts={snapshot.charts.map((chart) => ({
                                id: chart.id,
                                title: chart.title,
                                dsName: chart.dataSource,
                            }))}
                            layout={snapshot.layout}
                            lockedIds={snapshot.lockedChartIds}
                            maximisedId={maximisedChartId}
                            selectedChartId={snapshot.selectedChartIds[0]}
                            onSelectChart={(chartId) => session.selectChart(chartId)}
                            onColumnsChange={setColumns}
                            onLayoutChange={(layout) => session.setLayout(layout)}
                            onMeasured={setMeasurement}
                            renderChart={renderChart}
                        />
                    )}
                </main>
            </div>

            <footer className="workspace-statusbar">
                <ViewControls adapter={adapter} snapshot={snapshot} />
                <span className="workspace-layout-status">{columns}-column grid</span>
                <DataSourceSummary dataSources={snapshot.dataSources} />
                <span className="workspace-count">{snapshot.charts.length} charts</span>
            </footer>
        </div>
    );
}
