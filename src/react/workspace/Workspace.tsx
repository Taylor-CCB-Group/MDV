/**
 * PROTOTYPE — the workspace: its frame around the canvas, the canvas, and the inspector. Saving
 * waits for the persistence checkpoint.
 */
// styles in cascade order: tokens, the canvas and its cards, then each part (each imports its own), the frame last
import "./theme.css";
import "@/react/layout/layout.css";
import {
    lazy,
    type ReactNode,
    Suspense,
    useCallback,
    useEffect,
    useLayoutEffect,
    useMemo,
    useRef,
    useState,
    useSyncExternalStore,
} from "react";
import { workspacePreviewSetting } from "@/lib/browserSettings";
import CardHeader from "@/react/chartCard/CardHeader";
import ChartHost from "@/react/chartCard/ChartHost";
import RebuildPlaceholder from "@/react/chartCard/RebuildPlaceholder";
import Inspector, { type InspectorTab } from "@/react/inspector/Inspector";
import { loadPlacement, savePlacement } from "@/react/inspector/placement";
import Grid from "@/react/layout/Grid";
import type { Measurement } from "@/react/layout/gestures";
import { firstTiling, stackedLayout, type Tiling, tileIds } from "@/react/layout/tiling";
import AppMenus, { type AppMenu } from "./shell/AppMenus";
import SelectionToolbar from "./shell/SelectionToolbar";
import StatusBar from "./shell/StatusBar";
import ToolRail from "./shell/ToolRail";
import type { WorkspaceRuntime } from "./types";
import { useFullscreen } from "./useFullscreen";
import { type LayoutMode, WorkspaceSession } from "./WorkspaceSession";
import "./workspace.css";

/** At least this wide, the grid keeps its 12 columns beside the inspector; below, the inspector lies over it. */
const INSPECTOR_DOCKS = "(min-width: 1360px)";
/** Below this canvas width the grid is not editable, and a tiling is shown as a stack (`colsFor`). */
const TILES_MIN_WIDTH = 960;
// dockview comes only with a view that is tiled
const Tiles = lazy(() => import("@/react/layout/Tiles"));

type Props = {
    runtime: WorkspaceRuntime;
    /** the host app's own actions, before the menus and at the end of the app bar */
    appStart?: ReactNode;
    appEnd?: ReactNode;
};

export default function Workspace({ runtime, appStart, appEnd }: Props) {
    const [session] = useState(() => new WorkspaceSession(runtime.snapshot()));
    const snapshot = useSyncExternalStore(session.subscribe, session.getSnapshot);
    const [measurement, setMeasurement] = useState<Measurement>();
    const [copied, setCopied] = useState(false);
    const [theme, setTheme] = useState(runtime.getTheme());
    const [columns, setColumns] = useState(12);
    const canvasRef = useRef<HTMLElement>(null);
    const [canvasWidth, setCanvasWidth] = useState(0);
    const [inspectorOpen, setInspectorOpen] = useState(() => window.matchMedia(INSPECTOR_DOCKS).matches);
    const [inspectorTab, setInspectorTab] = useState<InspectorTab>("chart");
    const [inspectorPlacement, setInspectorPlacement] = useState(loadPlacement);
    useEffect(() => savePlacement(inspectorPlacement), [inspectorPlacement]);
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

    useEffect(() => {
        const canvas = canvasRef.current;
        if (!canvas) return;
        const observer = new ResizeObserver(() => setCanvasWidth(canvas.clientWidth));
        observer.observe(canvas);
        setCanvasWidth(canvas.clientWidth);
        return () => observer.disconnect();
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
                    case "views-changed":
                        return session.updateViews(event.viewId, event.availableViews);
                    case "data-changed":
                        return session.updateDataSources(runtime.dataSourceSummaries());
                    case "chart-changed":
                        return session.updateChart(event.chart);
                    case "chart-removed":
                        return session.removeChart(event.chartId);
                    case "data-source-rebuilding":
                        return session.beginRebuild(event.dataSource);
                    case "data-source-rebuilt":
                        return session.endRebuild(event.dataSource, event.chartIds);
                    case "panel-requested":
                        session.selectChart(event.chartId);
                        // the chart's panels are shown below its settings
                        setInspectorTab("chart");
                        return setInspectorOpen(true);
                    case "chart-added":
                        session.addChart(event.chart, event.copyOf);
                        // once the card has rendered
                        requestAnimationFrame(() => reveal(event.chart.id));
                }
            }),
        [runtime, session, reveal],
    );

    const setTiling = useCallback((tiling: Tiling | undefined) => session.setTiling(tiling), [session]);
    const selectChart = useCallback((chartId: string) => session.selectChart(chartId), [session]);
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
    const tiled = snapshot.mode === "tiling";
    // a tiling on a narrow canvas is shown by the grid, one chart above another, and is not edited there
    const stacked = tiled && canvasWidth > 0 && canvasWidth < TILES_MIN_WIDTH;
    const renderHeader = (chartId: string) => {
        const chart = snapshot.charts.find(({ id }) => id === chartId);
        return (
            chart && (
                <CardHeader
                    chart={chart}
                    runtime={runtime}
                    locked={!tiled && snapshot.lockedChartIds.has(chartId)}
                    fullscreen={fullId === chartId}
                    onToggleLock={tiled ? undefined : () => session.toggleLock(chartId)}
                    onToggleFullscreen={() => toggleFullscreen(chartId)}
                    onOpenSettings={() => {
                        session.selectChart(chartId);
                        openInspector("chart");
                    }}
                    onHide={() => toggleHidden(chartId)}
                />
            )
        );
    };
    const renderBody = (chartId: string) => {
        const rebuild = snapshot.rebuilding.get(chartId);
        if (!rebuild) return <ChartHost runtime={runtime} chartId={chartId} />;
        return (
            <RebuildPlaceholder
                failed={rebuild === "failed"}
                onRetry={() => runtime.retryChart(chartId)}
                onRemove={() => runtime.deleteChart(chartId)}
            />
        );
    };
    const renderChart = (chartId: string) => (
        <>
            {renderHeader(chartId)}
            {renderBody(chartId)}
        </>
    );
    // the grid reports its columns whenever it is shown, so switching mode leaves them to it
    const setMode = (mode: LayoutMode) => session.setMode(mode);
    const shownCharts = snapshot.charts.filter(({ id }) => !snapshot.hiddenCharts.has(id));
    const panelsKey = JSON.stringify(shownCharts.map(({ id, title }) => [id, title]));
    // a new list only when the charts shown or their titles change, which dockview is then given
    // biome-ignore lint/correctness/useExhaustiveDependencies: keyed by value, not by the list's identity
    const tilePanels = useMemo(() => shownCharts.map(({ id, title }) => ({ id, title })), [panelsKey]);
    // a view is first tiled when it is first shown tiled, as tiles or, on a narrow canvas, as a stack
    const needsTiling = tiled && snapshot.status === "ready" && !snapshot.tiling && tilePanels.length > 0;
    useLayoutEffect(() => {
        const canvas = canvasRef.current;
        if (!needsTiling || !canvas) return;
        const { width, height } = { width: canvas.clientWidth, height: canvas.clientHeight };
        session.setTiling(
            firstTiling(
                snapshot.panes,
                tilePanels.map(({ id }) => id),
                { width, height },
            ),
        );
    }, [needsTiling, snapshot.panes, tilePanels, session]);
    const stackLayout = useMemo(
        () => (stacked && snapshot.tiling ? stackedLayout(tileIds(snapshot.tiling.root), snapshot.layout) : undefined),
        [stacked, snapshot.tiling, snapshot.layout],
    );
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
                    ? [
                          // saving keeps the charts and their settings, in the old layout: the workspace's arrangement has no saved form yet
                          { label: "Save view (old layout)", disabled: loading, run: () => void runtime.saveView() },
                          { label: "Save view as… (old layout)", disabled: loading, run: () => runtime.saveViewAs() },
                          ...(runtime.hasViews
                              ? [
                                    {
                                        label: "Delete view…",
                                        disabled: loading,
                                        danger: true,
                                        run: () => runtime.deleteView(),
                                    },
                                ]
                              : []),
                          { label: "Upload data…", disabled: loading, run: () => void runtime.openUpload() },
                      ]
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
                { label: "Grid layout", checked: !tiled, disabled: loading, run: () => setMode("grid") },
                { label: "Tiling layout", checked: tiled, disabled: loading, run: () => setMode("tiling") },
                ...(tiled
                    ? [
                          {
                              label: "Re-tile from the original view",
                              disabled: loading || stacked,
                              run: () => session.setTiling(undefined),
                          },
                      ]
                    : [
                          {
                              label: "Lock chart position",
                              checked: snapshot.lockedChartIds.has(selectedId),
                              disabled: noChart,
                              run: () => session.toggleLock(selectedId),
                          },
                      ]),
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
                {appStart}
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
                {appEnd}
            </header>

            <SelectionToolbar
                chart={selectedChart}
                runtime={runtime}
                loading={loading}
                inspectorOpen={inspectorOpen}
                onOpenSettings={() => openInspector("chart")}
                onToggleInspector={() => setInspectorOpen(!inspectorOpen)}
            />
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
                    ) : tiled && !stacked ? (
                        <Suspense
                            fallback={
                                <div className="workspace-loading" role="status">
                                    Loading tiling…
                                </div>
                            }
                        >
                            <Tiles
                                key={`${snapshot.viewId}-${snapshot.generation}`}
                                charts={tilePanels}
                                tiling={snapshot.tiling}
                                onTilingChange={setTiling}
                                renderHeader={renderHeader}
                                renderBody={renderBody}
                                selectedChartId={snapshot.selectedChartIds[0]}
                                onSelectChart={selectChart}
                                fullId={fullId}
                                onMeasured={setMeasurement}
                            />
                        </Suspense>
                    ) : (
                        <Grid
                            key={`${snapshot.viewId}-${snapshot.generation}`}
                            charts={snapshot.charts.map((chart) => ({
                                id: chart.id,
                                title: chart.title,
                                dsName: chart.dataSource,
                            }))}
                            layout={stackLayout ?? snapshot.layout}
                            lockedIds={stackLayout ? undefined : snapshot.lockedChartIds}
                            fullId={fullId}
                            selectedChartId={snapshot.selectedChartIds[0]}
                            onSelectChart={(chartId) => session.selectChart(chartId)}
                            onColumnsChange={setColumns}
                            onLayoutChange={(layout) => !stackLayout && session.setLayout(layout)}
                            onMeasured={setMeasurement}
                            renderChart={renderChart}
                        />
                    )}
                </main>
                {inspectorOpen && (
                    <Inspector
                        runtime={runtime}
                        state={
                            tiled && snapshot.tiling ? { ...snapshot, order: tileIds(snapshot.tiling.root) } : snapshot
                        }
                        tab={inspectorTab}
                        onTab={setInspectorTab}
                        onClose={() => setInspectorOpen(false)}
                        placement={inspectorPlacement}
                        onPlacement={setInspectorPlacement}
                        onPick={pickChart}
                        onToggleHidden={toggleHidden}
                        onToggleLock={tiled ? undefined : (chartId) => session.toggleLock(chartId)}
                    />
                )}
            </div>

            <StatusBar
                runtime={runtime}
                snapshot={snapshot}
                columns={columns}
                stacked={stacked}
                onModeChange={setMode}
            />
        </div>
    );
}
