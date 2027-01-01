/**
 * PROTOTYPE — the workspace: its frame around the canvas, the canvas, and the inspector. Saving
 * waits for the persistence checkpoint.
 */
// styles in cascade order: tokens, the canvas and its cards, then each part (each imports its own), the frame last
import "./theme.css";
import "@/react/layout/layout.css";
import {
    BracesIcon,
    ChartColumnIcon,
    CopyIcon,
    DatabaseIcon,
    EyeOffIcon,
    FilePlusIcon,
    FilterXIcon,
    ListIcon,
    LockIcon,
    LockOpenIcon,
    LogOutIcon,
    MaximizeIcon,
    MoonIcon,
    RefreshCwIcon,
    SaveAllIcon,
    SaveIcon,
    SlidersHorizontalIcon,
    SunIcon,
    Trash2Icon,
    UploadIcon,
    WorkflowIcon,
} from "lucide-react";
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
import { GraphViewPanel, useHasGraph } from "@/computed/ui/GraphViewPanel";
import { workspacePreviewSetting } from "@/lib/browserSettings";
import CardHeader from "@/react/chartCard/CardHeader";
import ChartHost from "@/react/chartCard/ChartHost";
import RebuildPlaceholder from "@/react/chartCard/RebuildPlaceholder";
import Inspector, { type InspectorTab } from "@/react/inspector/Inspector";
import { loadPlacement, savePlacement } from "@/react/inspector/placement";
import Grid from "@/react/layout/Grid";
import type { Measurement } from "@/react/layout/gestures";
import { firstTiling, stackedLayout, type Tiling, tileIds } from "@/react/layout/tiling";
import screenshot from "@/utilities/Screenshot";
import ColumnLoading from "./ColumnLoading";
import type { WorkspaceNotices } from "./notices";
import AppMenus, { type AppMenu } from "./shell/AppMenus";
import LayoutModeSwitch from "./shell/LayoutModeSwitch";
import Notices from "./shell/Notices";
import QuickSearch from "./shell/QuickSearch";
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
    /** what the runtime has to tell the user, such as whether a view was saved */
    notices: WorkspaceNotices;
    /** the host app's own actions, before the menus and at the end of the app bar */
    appStart?: ReactNode;
    appEnd?: ReactNode;
};

// TODO: Extract the logic into custom hooks so this is not too bloated
export default function Workspace({ runtime, notices, appStart, appEnd }: Props) {
    const [session] = useState(() => new WorkspaceSession(runtime.snapshot()));
    const computed = runtime.computed;
    const hasGraph = useHasGraph(computed);
    const snapshot = useSyncExternalStore(session.subscribe, session.getSnapshot);
    const [measurement, setMeasurement] = useState<Measurement>();
    const [copied, setCopied] = useState(false);
    const [theme, setTheme] = useState(runtime.getTheme());
    const canvasRef = useRef<HTMLElement>(null);
    const [canvasWidth, setCanvasWidth] = useState(0);
    const [inspectorOpen, setInspectorOpen] = useState(() => window.matchMedia(INSPECTOR_DOCKS).matches);
    // on a smaller window the inspector lies over the canvas and does not pop out; a popped-out one shows docked there
    const [wide, setWide] = useState(() => window.matchMedia(INSPECTOR_DOCKS).matches);
    const [inspectorTab, setInspectorTab] = useState<InspectorTab>("chart");
    const [inspectorPlacement, setInspectorPlacement] = useState(loadPlacement);
    useEffect(() => savePlacement(inspectorPlacement), [inspectorPlacement]);
    const openInspector = (tab: InspectorTab) => {
        setInspectorTab(tab);
        setInspectorOpen(true);
    };

    useEffect(() => {
        const docks = window.matchMedia(INSPECTOR_DOCKS);
        const onChange = () => {
            setInspectorOpen(docks.matches);
            setWide(docks.matches);
        };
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

    useEffect(() => {
        const unsubscribe = runtime.subscribe((event) => {
            switch (event.type) {
                case "view-loading":
                    return session.beginViewChange();
                case "view-ready":
                    return session.replaceView(runtime.snapshot());
                case "view-failed":
                    return session.failViewChange(event.viewId);
                case "view-saved":
                    return session.markSaved(event.layout);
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
                case "chart-built":
                    return session.chartBuilt(event.chartId, event.chart);
                case "chart-added":
                    session.addChart(event.chart, event.copyOf);
                    // once the card has rendered
                    requestAnimationFrame(() => reveal(event.chart.id));
            }
        });
        // the first view may have finished opening before this subscribed, and its charts been built
        const now = runtime.snapshot();
        if (session.getSnapshot().status === "loading" && !now.loading) {
            if (now.viewFailed) session.failViewChange(now.viewId);
            else session.replaceView(now);
        } else if (!now.loading) session.reconcileBuilds(now);
        return unsubscribe;
    }, [runtime, session, reveal]);

    // the runtime saves the view with the layout the workspace has
    useEffect(() => runtime.setLayoutSource(() => session.savedLayout()), [runtime, session]);
    // and with a thumbnail of the canvas
    useEffect(
        () =>
            runtime.setImageSource?.(async () => {
                const canvas = canvasRef.current;
                // the layout from the top, wherever the canvas is scrolled to
                return canvas ? screenshot(canvas, { fromTop: true }) : undefined;
            }),
        [runtime],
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
                state={rebuild}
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
    // some data source has rows filtered out
    const filtered = snapshot.dataSources.some((dataSource) => dataSource.filtered < dataSource.total);
    const save = () => void runtime.saveView();
    const canSave = runtime.editable && !loading;
    // ⌘S or Ctrl+S saves the view, as the File menu's Save view does. The workspace owns the shortcut: it hears it
    // first and marks it handled, so the old view selector behind it, which listens too, does not save a second time
    const saveRef = useRef<(() => void) | undefined>(save);
    saveRef.current = canSave ? save : undefined;
    useEffect(() => {
        const onKey = (e: KeyboardEvent) => {
            if (!(e.metaKey || e.ctrlKey) || e.altKey || e.shiftKey || e.key.toLowerCase() !== "s") return;
            e.preventDefault();
            saveRef.current?.();
        };
        window.addEventListener("keydown", onKey, { capture: true });
        return () => window.removeEventListener("keydown", onKey, { capture: true });
    }, []);
    const isMac = /Mac|iPhone|iPad/.test(navigator.platform);
    // what saving writes, if not the workspace's own view
    const saveNote = runtime.saveNote;
    const menus: AppMenu[] = [
        {
            name: "File",
            groups: [
                runtime.editable
                    ? [
                          {
                              label: "Save view",
                              icon: SaveIcon,
                              shortcut: isMac ? "⌘S" : "Ctrl+S",
                              note: saveNote,
                              disabled: loading,
                              run: save,
                          },
                          {
                              label: "Save view as…",
                              icon: SaveAllIcon,
                              note: saveNote,
                              disabled: loading,
                              run: () => runtime.saveViewAs(),
                          },
                          ...(runtime.hasViews
                              ? [
                                    {
                                        label: "Delete view…",
                                        icon: Trash2Icon,
                                        disabled: loading,
                                        danger: true,
                                        run: () => runtime.deleteView(),
                                    },
                                ]
                              : []),
                      ]
                    : [],
                runtime.editable
                    ? [
                          {
                              label: "Upload data…",
                              icon: UploadIcon,
                              disabled: loading,
                              run: () => void runtime.openUpload(),
                          },
                      ]
                    : [],
                [
                    { label: "Copy view as JSON", icon: BracesIcon, disabled: loading, run: copyJson },
                    { label: "Leave preview", icon: LogOutIcon, run: leavePreview },
                ],
            ],
        },
        {
            name: "Edit",
            groups: [
                [
                    {
                        label: "Show Chart settings",
                        icon: SlidersHorizontalIcon,
                        disabled: noChart,
                        run: () => openInspector("chart"),
                    },
                    {
                        label: "Duplicate chart",
                        icon: CopyIcon,
                        disabled: noChart,
                        run: () => void runtime.duplicateChart(selectedId),
                    },
                ],
                [
                    {
                        label: "Delete chart",
                        icon: Trash2Icon,
                        disabled: noChart,
                        danger: true,
                        run: () => runtime.deleteChart(selectedId),
                    },
                ],
            ],
        },
        {
            name: "View",
            groups: [
                [
                    { label: "Grid layout", checked: !tiled, disabled: loading, run: () => setMode("grid") },
                    { label: "Tiling layout", checked: tiled, disabled: loading, run: () => setMode("tiling") },
                    ...(tiled
                        ? [
                              {
                                  label: "Re-tile from the original view",
                                  icon: RefreshCwIcon,
                                  disabled: loading || stacked,
                                  run: () => session.setTiling(undefined),
                              },
                          ]
                        : []),
                ],
                [
                    {
                        label: "Full screen chart",
                        icon: MaximizeIcon,
                        disabled: noChart,
                        run: () => toggleFullscreen(selectedId),
                    },
                    ...(tiled
                        ? []
                        : [
                              {
                                  label: "Lock chart position",
                                  checked: snapshot.lockedChartIds.has(selectedId),
                                  disabled: noChart,
                                  run: () => session.toggleLock(selectedId),
                              },
                          ]),
                    { label: "Hide chart", icon: EyeOffIcon, disabled: noChart, run: () => toggleHidden(selectedId) },
                ],
                [
                    { label: "Toggle Inspector", checked: inspectorOpen, run: () => setInspectorOpen(!inspectorOpen) },
                    { label: "Show Charts Tab", icon: ListIcon, run: () => openInspector("charts") },
                    { label: "Toggle theme", checked: theme === "dark", run: toggleTheme },
                ],
            ],
        },
        {
            name: "Insert",
            groups: [
                runtime.chartSources().map(({ name, label }, _, sources) => ({
                    label: sources.length > 1 ? `Chart from ${label}…` : "Chart…",
                    searchLabel: "Add chart",
                    icon: ChartColumnIcon,
                    disabled: loading,
                    run: () => runtime.openAddChart(name),
                })),
                runtime.editable
                    ? [{ label: "Add new view…", icon: FilePlusIcon, disabled: loading, run: () => runtime.addView() }]
                    : [],
            ],
        },
        {
            name: "Data",
            groups: [
                [
                    {
                        label: "Reset all filters",
                        icon: FilterXIcon,
                        disabled: loading || !filtered,
                        run: () => runtime.resetFilters(),
                    },
                    { label: "Show Data Tab", icon: DatabaseIcon, run: () => openInspector("data") },
                    ...(computed && hasGraph
                        ? [{ label: "Computed graph", icon: WorkflowIcon, run: () => computed.graphView.setOpen(true) }]
                        : []),
                ],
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
                    <div className="workspace-brand-row">
                        <strong title={projectTitle}>{projectTitle}</strong>
                        <span
                            className="workspace-permission"
                            role="img"
                            aria-label={runtime.editable ? "Can edit" : "View only"}
                            title={
                                runtime.editable
                                    ? "Can edit: you can edit views and add data"
                                    : "View only: editing is turned off"
                            }
                        >
                            {runtime.editable ? <LockOpenIcon aria-hidden="true" /> : <LockIcon aria-hidden="true" />}
                        </span>
                        {/* no "Unsaved changes" here: the flag turns on as a saved view settles, and misses
                            chart settings, so it would mislead. Autosave comes later instead */}
                        {copied && (
                            <span className="workspace-save-state is-note" role="status">
                                Copied view as JSON
                            </span>
                        )}
                    </div>
                    <AppMenus menus={menus} />
                </div>
                <span className="workspace-spacer" />
                <LayoutModeSwitch mode={snapshot.mode} disabled={loading} onChange={setMode} />
                <span className="workspace-appbar-sep workspace-mode-sep" />
                <QuickSearch menus={menus} />
                {measurement && (
                    <span className="lab-results workspace-measurement">
                        {measurement.avgFps} fps · worst {measurement.worstFrameMs} ms
                    </span>
                )}
                <button
                    type="button"
                    className="workspace-icon-button workspace-theme-button"
                    aria-label={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    title={`Use ${theme === "dark" ? "light" : "dark"} theme`}
                    onClick={toggleTheme}
                >
                    {theme === "dark" ? <SunIcon aria-hidden="true" /> : <MoonIcon aria-hidden="true" />}
                </button>
                <button
                    type="button"
                    className="workspace-button workspace-leave-preview"
                    aria-label="Leave preview"
                    title="Leave the workspace preview"
                    onClick={leavePreview}
                >
                    <LogOutIcon aria-hidden="true" />
                    <span>Leave preview</span>
                </button>
                {appEnd}
            </header>

            <SelectionToolbar
                chart={selectedChart}
                runtime={runtime}
                loading={loading}
                filtered={filtered}
                inspectorOpen={inspectorOpen}
                onOpenSettings={() => openInspector("chart")}
                onToggleInspector={() => setInspectorOpen(!inspectorOpen)}
            />
            <div className="workspace-main">
                <ToolRail chart={selectedChart} runtime={runtime} />
                {/* the canvas, and the graph view laid over its bottom */}
                <div className="workspace-canvas-stack">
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
                                onLayoutChange={(layout) => !stackLayout && session.setLayout(layout)}
                                onMeasured={setMeasurement}
                                renderChart={renderChart}
                            />
                        )}
                    </main>
                    <ColumnLoading runtime={runtime} />
                    {computed && <GraphViewPanel project={computed} />}
                </div>
                {inspectorOpen && (
                    <Inspector
                        runtime={runtime}
                        state={
                            tiled && snapshot.tiling ? { ...snapshot, order: tileIds(snapshot.tiling.root) } : snapshot
                        }
                        tab={inspectorTab}
                        onTab={setInspectorTab}
                        onClose={() => setInspectorOpen(false)}
                        placement={wide ? inspectorPlacement : { ...inspectorPlacement, floating: false }}
                        onPlacement={setInspectorPlacement}
                        canFloat={wide}
                        onPick={pickChart}
                        onToggleHidden={toggleHidden}
                        onToggleLock={tiled ? undefined : (chartId) => session.toggleLock(chartId)}
                    />
                )}
            </div>

            <StatusBar runtime={runtime} snapshot={snapshot} stacked={stacked} onOpenInspector={openInspector} />
            <Notices notices={notices} />
        </div>
    );
}
