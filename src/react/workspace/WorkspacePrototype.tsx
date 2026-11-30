/**
 * PROTOTYPE — workspace frame around the first real-chart vertical slice.
 * Persistence and the inspector are deliberately deferred.
 */
import { useEffect, useRef, useState, useSyncExternalStore } from "react";
import { workspacePreviewSetting } from "@/lib/browserSettings";
import InHouseMode from "@/react/prototypes/layoutLab/InHouseMode";
import type { Measurement } from "@/react/prototypes/layoutLab/labShared";
import type { LegacyChartAdapter, LegacyDataSourceSummary } from "./LegacyChartAdapter";
import WorkspaceCardHeader from "./WorkspaceCardHeader";
import WorkspaceChartHost from "./WorkspaceChartHost";
import WorkspaceMenus, { type WorkspaceMenu } from "./WorkspaceMenus";
import { WorkspaceSession, type WorkspaceSnapshot } from "./WorkspaceSession";
import WorkspaceToolbar from "./WorkspaceToolbar";
import WorkspaceToolRail from "./WorkspaceToolRail";
import "@/react/prototypes/layoutLab/layoutLab.css";
import "./workspacePrototype.css";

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
    const copyJson = () => {
        void navigator.clipboard?.writeText(JSON.stringify(session.copyableState(adapter.exportView()), null, 2));
        setCopied(true);
        window.setTimeout(() => setCopied(false), 1200);
    };
    const leavePreview = () => {
        workspacePreviewSetting.set("off");
        window.location.reload();
    };
    const toggleTheme = () => setTheme(adapter.toggleTheme());
    const loading = snapshot.status === "loading";
    const selectedId = selectedChart?.id ?? "";
    const noChart = loading || !selectedChart;
    const menus: WorkspaceMenu[] = [
        {
            name: "File",
            items: [
                ...(adapter.editable
                    ? [{ label: "Upload data…", disabled: loading, run: () => void adapter.openUpload() }]
                    : []),
                { label: "Copy view as JSON", disabled: loading, run: copyJson },
                { label: "Leave preview", run: leavePreview },
            ],
        },
        {
            name: "Edit",
            items: [
                { label: "Chart settings", disabled: noChart, run: (at) => adapter.openSettings(selectedId, at) },
                {
                    label: "Duplicate chart",
                    disabled: noChart,
                    run: () => void adapter.duplicateChart(selectedId),
                },
                {
                    label: "Delete chart",
                    disabled: noChart,
                    danger: true,
                    run: () => adapter.deleteChart(selectedId),
                },
            ],
        },
        {
            name: "View",
            items: [
                {
                    label: "Maximise chart",
                    checked: !!maximisedChartId && maximisedChartId === selectedChart?.id,
                    disabled: noChart,
                    run: () => session.toggleMaximised(selectedId),
                },
                {
                    label: "Lock chart position",
                    checked: snapshot.lockedChartIds.has(selectedId),
                    disabled: noChart,
                    run: () => session.toggleLock(selectedId),
                },
                { label: "Dark theme", checked: theme === "dark", run: toggleTheme },
            ],
        },
        {
            name: "Insert",
            items: [
                ...adapter.chartSources().map(({ name, label }, _, sources) => ({
                    label: sources.length > 1 ? `Chart from ${label}…` : "Chart…",
                    disabled: loading,
                    run: () => adapter.openAddChart(name),
                })),
                ...(adapter.editable ? [{ label: "New view…", disabled: loading, run: () => adapter.addView() }] : []),
            ],
        },
        {
            name: "Data",
            items: [{ label: "Reset all filters", disabled: loading, run: () => adapter.resetFilters() }],
        },
    ];

    return (
        <div className="lab-root workspace-prototype" data-workspace-generation={snapshot.generation}>
            <header className="workspace-appbar">
                <div className="workspace-brand">
                    <span className="workspace-prototype-mark">Workspace preview</span>
                    <strong>{projectTitle}</strong>
                </div>
                <WorkspaceMenus menus={menus} />
                <span className={`workspace-save-state${snapshot.dirty ? " is-dirty" : ""}`}>
                    {snapshot.dirty ? "Unsaved layout" : "Converted view"}
                </span>
                <span className="workspace-spacer" />
                {measurement && (
                    <span className="lab-results workspace-measurement">
                        {measurement.avgFps} fps · worst {measurement.worstFrameMs} ms
                    </span>
                )}
                <button type="button" className="workspace-button" onClick={copyJson}>
                    {copied ? "Copied" : "Copy JSON"}
                </button>
                <button
                    type="button"
                    className="workspace-icon-button"
                    aria-label={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    title={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    onClick={toggleTheme}
                >
                    {theme === "dark" ? "☀" : "☾"}
                </button>
                <button type="button" className="workspace-button" onClick={leavePreview}>
                    Leave preview
                </button>
            </header>

            <WorkspaceToolbar chart={selectedChart} adapter={adapter} />
            <div className="workspace-main">
                <WorkspaceToolRail chart={selectedChart} adapter={adapter} />
                <main ref={canvasRef} className="workspace-canvas" aria-label="Workspace canvas">
                    {loading ? (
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
