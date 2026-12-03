/**
 * PROTOTYPE — the workspace: its frame around the canvas, the canvas, and the inspector. Saving
 * waits for the persistence checkpoint.
 */
// styles in cascade order: tokens, the canvas and its cards, then each part (each imports its own), the frame last
import "./theme.css";
import "@/react/layout/layout.css";
import { useCallback, useEffect, useRef, useState, useSyncExternalStore } from "react";
import { workspacePreviewSetting } from "@/lib/browserSettings";
import CardHeader from "@/react/chartCard/CardHeader";
import ChartHost from "@/react/chartCard/ChartHost";
import Inspector, { type InspectorTab } from "@/react/inspector/Inspector";
import Grid from "@/react/layout/Grid";
import type { Measurement } from "@/react/layout/gestures";
import AppMenus, { type AppMenu } from "./shell/AppMenus";
import SelectionToolbar from "./shell/SelectionToolbar";
import StatusBar from "./shell/StatusBar";
import ToolRail from "./shell/ToolRail";
import ViewBar from "./shell/ViewBar";
import type { WorkspaceRuntime } from "./types";
import { useFullscreen } from "./useFullscreen";
import { WorkspaceSession } from "./WorkspaceSession";
import "./workspace.css";

/** At least this wide, the grid keeps its 12 columns beside the inspector; below, the inspector lies over it. */
const INSPECTOR_DOCKS = "(min-width: 1360px)";

export default function Workspace({ runtime }: { runtime: WorkspaceRuntime }) {
    const [session] = useState(() => new WorkspaceSession(runtime.snapshot()));
    const snapshot = useSyncExternalStore(session.subscribe, session.getSnapshot);
    const [measurement, setMeasurement] = useState<Measurement>();
    const [copied, setCopied] = useState(false);
    const [theme, setTheme] = useState(runtime.getTheme());
    const [columns, setColumns] = useState(12);
    const canvasRef = useRef<HTMLElement>(null);
    const [inspectorOpen, setInspectorOpen] = useState(() => window.matchMedia(INSPECTOR_DOCKS).matches);
    const [inspectorTab, setInspectorTab] = useState<InspectorTab>("chart");
    const openInspector = (tab: InspectorTab) => {
        setInspectorTab(tab);
        setInspectorOpen(true);
    };

    useEffect(() => {
        const docks = window.matchMedia(INSPECTOR_DOCKS);
        const onChange = () => setInspectorOpen(docks.matches);
        docks.addEventListener("change", onChange);
        return () => docks.removeEventListener("change", onChange);
    }, []);

    const reveal = useCallback((chartId: string) => {
        canvasRef.current
            ?.querySelector(`[data-chart-id="${CSS.escape(chartId)}"]`)
            ?.scrollIntoView({ block: "nearest" });
    }, []);

    useEffect(
        () =>
            runtime.subscribe((event) => {
                switch (event.type) {
                    case "view-loading":
                        return session.beginViewChange();
                    case "view-ready":
                        return session.replaceView(runtime.snapshot());
                    case "view-failed":
                        return session.failViewChange(event.viewId);
                    case "data-changed":
                        return session.updateDataSources(runtime.dataSourceSummaries());
                    case "chart-changed":
                        return session.updateChart(event.chart);
                    case "chart-removed":
                        return session.removeChart(event.chartId);
                    case "chart-added":
                        session.addChart(event.chart, event.copyOf);
                        // once the card has rendered
                        requestAnimationFrame(() => reveal(event.chart.id));
                }
            }),
        [runtime, session, reveal],
    );

    const selectedId = snapshot.selectedChartIds[0] ?? "";
    const fullscreen = useFullscreen();
    // full screen shows the selected chart, so picking another in the inspector shows that one
    const fullId = fullscreen.active && selectedId ? selectedId : undefined;
    const toggleFullscreen = (chartId: string) => {
        if (fullscreen.active) return fullscreen.exit();
        if (!runtime.canFullscreen(chartId)) return;
        session.selectChart(chartId);
        fullscreen.enter();
    };
    useEffect(() => {
        if (fullscreen.active && !selectedId) fullscreen.exit();
    }, [fullscreen, selectedId]);
    useEffect(() => {
        if (!fullscreen.active) reveal(session.getSnapshot().selectedChartIds[0] ?? "");
    }, [fullscreen.active, session, reveal]);

    const toggleHidden = (chartId: string) => {
        if (snapshot.hiddenCharts.has(chartId) || runtime.canHide(chartId)) session.toggleHidden(chartId);
    };
    const renderChart = (chartId: string) => {
        const chart = snapshot.charts.find(({ id }) => id === chartId);
        return (
            <>
                {chart && (
                    <CardHeader
                        chart={chart}
                        runtime={runtime}
                        locked={snapshot.lockedChartIds.has(chartId)}
                        fullscreen={fullId === chartId}
                        onToggleLock={() => session.toggleLock(chartId)}
                        onToggleFullscreen={() => toggleFullscreen(chartId)}
                        onOpenSettings={() => {
                            session.selectChart(chartId);
                            openInspector("chart");
                        }}
                        onHide={() => toggleHidden(chartId)}
                    />
                )}
                <ChartHost runtime={runtime} chartId={chartId} />
            </>
        );
    };
    const pickChart = (chartId: string) => {
        if (snapshot.hiddenCharts.has(chartId)) session.toggleHidden(chartId);
        else session.selectChart(chartId);
        // once a chart that was hidden has its card
        requestAnimationFrame(() => reveal(chartId));
    };
    const projectTitle = document.title.replace(/^MDV\s*-\s*/, "") || "MDV project";
    const selectedChart = snapshot.charts.find((chart) => chart.id === snapshot.selectedChartIds[0]);
    const copyJson = () => {
        void navigator.clipboard?.writeText(JSON.stringify(session.copyableState(runtime.exportView()), null, 2));
        setCopied(true);
        window.setTimeout(() => setCopied(false), 1200);
    };
    const leavePreview = () => {
        workspacePreviewSetting.set("off");
        window.location.reload();
    };
    const toggleTheme = () => setTheme(runtime.toggleTheme());
    // no view is shown while one loads, or after one failed to
    const loading = snapshot.status !== "ready";
    const noChart = loading || !selectedChart;
    const menus: AppMenu[] = [
        {
            name: "File",
            items: [
                ...(runtime.editable
                    ? [{ label: "Upload data…", disabled: loading, run: () => void runtime.openUpload() }]
                    : []),
                { label: "Copy view as JSON", disabled: loading, run: copyJson },
                { label: "Leave preview", run: leavePreview },
            ],
        },
        {
            name: "Edit",
            items: [
                { label: "Chart settings", disabled: noChart, run: () => openInspector("chart") },
                {
                    label: "Duplicate chart",
                    disabled: noChart,
                    run: () => void runtime.duplicateChart(selectedId),
                },
                {
                    label: "Delete chart",
                    disabled: noChart,
                    danger: true,
                    run: () => runtime.deleteChart(selectedId),
                },
            ],
        },
        {
            name: "View",
            items: [
                {
                    label: "Full screen chart",
                    disabled: noChart,
                    run: () => toggleFullscreen(selectedId),
                },
                {
                    label: "Lock chart position",
                    checked: snapshot.lockedChartIds.has(selectedId),
                    disabled: noChart,
                    run: () => session.toggleLock(selectedId),
                },
                {
                    label: "Hide chart",
                    disabled: noChart,
                    run: () => toggleHidden(selectedId),
                },
                { label: "Inspector", checked: inspectorOpen, run: () => setInspectorOpen(!inspectorOpen) },
                { label: "Charts", run: () => openInspector("charts") },
                { label: "Dark theme", checked: theme === "dark", run: toggleTheme },
            ],
        },
        {
            name: "Insert",
            items: [
                ...runtime.chartSources().map(({ name, label }, _, sources) => ({
                    label: sources.length > 1 ? `Chart from ${label}…` : "Chart…",
                    disabled: loading,
                    run: () => runtime.openAddChart(name),
                })),
                ...(runtime.editable ? [{ label: "New view…", disabled: loading, run: () => runtime.addView() }] : []),
            ],
        },
        {
            name: "Data",
            items: [
                { label: "Reset all filters", disabled: loading, run: () => runtime.resetFilters() },
                { label: "Data sources", run: () => openInspector("data") },
            ],
        },
    ];

    return (
        <div
            className={`lab-root workspace-prototype${fullscreen.active ? " is-fullscreen" : ""}`}
            data-workspace-generation={snapshot.generation}
        >
            <header className="workspace-appbar">
                <div className="workspace-brand">
                    <span className="workspace-prototype-mark">Workspace preview</span>
                    <strong>{projectTitle}</strong>
                </div>
                <AppMenus menus={menus} />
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

            <SelectionToolbar
                chart={selectedChart}
                runtime={runtime}
                inspectorOpen={inspectorOpen}
                onOpenSettings={() => openInspector("chart")}
                onToggleInspector={() => setInspectorOpen(!inspectorOpen)}
            />
            {!loading && <ViewBar runtime={runtime} />}
            <div className="workspace-main">
                <ToolRail chart={selectedChart} runtime={runtime} />
                <main ref={canvasRef} className="workspace-canvas" aria-label="Workspace canvas">
                    {snapshot.status === "failed" ? (
                        <div className="workspace-loading" role="alert">
                            <div className="workspace-load-failed">
                                <p>
                                    The view <strong>{snapshot.viewId}</strong> could not be loaded. Try again, or
                                    choose another view.
                                </p>
                                <button
                                    type="button"
                                    className="workspace-button"
                                    onClick={() => runtime.openView(snapshot.viewId)}
                                >
                                    Try again
                                </button>
                            </div>
                        </div>
                    ) : loading ? (
                        <div className="workspace-loading" role="status">
                            Loading view…
                        </div>
                    ) : (
                        <Grid
                            key={`${snapshot.viewId}-${snapshot.generation}`}
                            charts={snapshot.charts.map((chart) => ({
                                id: chart.id,
                                title: chart.title,
                                dsName: chart.dataSource,
                            }))}
                            layout={snapshot.layout}
                            lockedIds={snapshot.lockedChartIds}
                            fullId={fullId}
                            selectedChartId={snapshot.selectedChartIds[0]}
                            onSelectChart={(chartId) => session.selectChart(chartId)}
                            onColumnsChange={setColumns}
                            onLayoutChange={(layout) => session.setLayout(layout)}
                            onMeasured={setMeasurement}
                            renderChart={renderChart}
                        />
                    )}
                </main>
                {inspectorOpen && (
                    <Inspector
                        runtime={runtime}
                        state={snapshot}
                        tab={inspectorTab}
                        onTab={setInspectorTab}
                        onClose={() => setInspectorOpen(false)}
                        onPick={pickChart}
                        onToggleHidden={toggleHidden}
                        onToggleLock={(chartId) => session.toggleLock(chartId)}
                    />
                )}
            </div>

            <StatusBar runtime={runtime} snapshot={snapshot} columns={columns} />
        </div>
    );
}
