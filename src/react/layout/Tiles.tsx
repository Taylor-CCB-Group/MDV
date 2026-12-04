/**
 * A view's charts tiled to fill the canvas, shown and edited with dockview. Drag a card's header
 * onto an edge of another card to split it, or onto its middle to stack them as tabs; drag a
 * divider to resize the cards on both sides. The tiling is kept in our own format (`tiling.ts`):
 * the workspace gives it here and gets each change back, and dockview's own format stays inside
 * this module. Loaded only when a view is tiled, so the grid does not pay for dockview.
 */
import {
    type DockviewApi,
    DockviewReact,
    type DockviewReadyEvent,
    type IDockviewPanelHeaderProps,
    type IDockviewPanelProps,
    themeDark,
    themeLight,
} from "dockview-react";
import "dockview-react/dist/styles/dockview.css";
import {
    createContext,
    type ReactNode,
    useContext,
    useEffect,
    useLayoutEffect,
    useRef,
    useState,
    useSyncExternalStore,
} from "react";
import { fromDockview, type TilePanel, toDockview } from "./dockviewTiling";
import { gestureStart, gestureStop, type Measurement, meterStart, meterStop } from "./gestures";
import { type Pane, type Tiling, tileIds, tilePanes, withTile } from "./tiling";
import "./tiles.css";

type Props = {
    /** the charts shown: the view's charts that are not hidden */
    charts: readonly TilePanel[];
    /** undefined until the view is first tiled, which is done here from `panes` */
    tiling: Tiling | undefined;
    panes: readonly Pane[];
    onTilingChange: (tiling: Tiling | undefined) => void;
    /** a card's header, which is also what is dragged to move it */
    renderHeader: (chartId: string) => ReactNode;
    renderBody: (chartId: string) => ReactNode;
    selectedChartId?: string;
    onSelectChart: (chartId: string) => void;
    /** the card that fills the canvas, if any */
    fullId?: string;
    onMeasured: (m: Measurement) => void;
};

type PanelParams = { chartId: string };
type TileContextValue = Pick<
    Props,
    "renderHeader" | "renderBody" | "selectedChartId" | "onSelectChart" | "charts" | "fullId"
>;
const TileContext = createContext<TileContextValue | null>(null);

function useTileContext() {
    const value = useContext(TileContext);
    if (!value) throw new Error("A tile is rendered outside its tiling.");
    return value;
}

/** Whether a panel is alone in its group: then its tab is the card's whole header. */
function useAlone({ api, containerApi }: Pick<IDockviewPanelProps, "api" | "containerApi">) {
    return useSyncExternalStore(
        (onChange) => {
            const layout = containerApi.onDidLayoutChange(onChange);
            const group = api.onDidGroupChange(onChange);
            return () => {
                layout.dispose();
                group.dispose();
            };
        },
        () => api.group.panels.length <= 1,
    );
}

function ChartTab({ api, containerApi, params }: IDockviewPanelHeaderProps<PanelParams>) {
    const { renderHeader, selectedChartId, onSelectChart, charts } = useTileContext();
    const alone = useAlone({ api, containerApi });
    const { chartId } = params;
    const title = charts.find(({ id }) => id === chartId)?.title ?? chartId;
    return (
        <div
            className={`workspace-tile-tab${selectedChartId === chartId ? " is-selected" : ""}`}
            data-tab-chart-id={chartId}
            onPointerDown={() => onSelectChart(chartId)}
        >
            {alone ? renderHeader(chartId) : <span className="workspace-tile-tab-title">{title}</span>}
        </div>
    );
}

function ChartTile({ api, containerApi, params }: IDockviewPanelProps<PanelParams>) {
    const { renderHeader, renderBody, selectedChartId, onSelectChart, fullId } = useTileContext();
    const alone = useAlone({ api, containerApi });
    const { chartId } = params;
    const full = fullId === chartId;
    return (
        <div
            className={`workspace-tile${selectedChartId === chartId ? " is-selected" : ""}${full ? " is-full" : ""}`}
            data-chart-id={chartId}
            onPointerDownCapture={() => onSelectChart(chartId)}
        >
            {/* in a stack of tabs, the tab only names the chart; full screen hides the tabs */}
            {(!alone || full) && renderHeader(chartId)}
            {renderBody(chartId)}
        </div>
    );
}

const components = { chart: ChartTile };
const tabComponents = { chart: ChartTab };

function useDarkTheme() {
    return useSyncExternalStore(
        (onChange) => {
            const observer = new MutationObserver(onChange);
            observer.observe(document.documentElement, { attributes: true, attributeFilter: ["class"] });
            return () => observer.disconnect();
        },
        () => document.documentElement.classList.contains("dark"),
    );
}

/** Starts a gesture, whose charts redraw once when the function it returns is called. */
function startGesture(label: string, onMeasured: (m: Measurement) => void) {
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

/** The view's first tiling, of the charts shown; any its panes do not have go along the right edge. */
function firstTiling(panes: readonly Pane[], charts: readonly TilePanel[], canvas: { width: number; height: number }) {
    const shown = new Set(charts.map(({ id }) => id));
    const kept = panes.map((pane) => ({ ...pane, charts: pane.charts.filter(({ id }) => shown.has(id)) }));
    let tiling = tilePanes(kept, canvas);
    const placed = new Set(tiling ? tileIds(tiling.root) : []);
    for (const { id } of charts) {
        if (placed.has(id)) continue;
        tiling = tiling ? withTile(tiling, id) : { root: id, height: canvas.height };
    }
    return tiling;
}

/** How near the top or bottom of the canvas a dragged tile starts it scrolling, and how fast at the very edge, per frame. */
const AUTOSCROLL_EDGE = 72;
const AUTOSCROLL_SPEED = 18;
/** Dockview's bands for docking across a whole side, wider than its own 10px so they are easy to hit. */
const DOCK_EDGES = { activationSize: { type: "pixels", value: 32 }, size: { type: "pixels", value: 48 } } as const;

export default function Tiles(props: Props) {
    const { charts, tiling, panes, onTilingChange, fullId, selectedChartId, onMeasured } = props;
    const dark = useDarkTheme();
    const scrollRef = useRef<HTMLDivElement>(null);
    const [api, setApi] = useState<DockviewApi>();
    // what dockview shows: a tiling given that is not this is applied to it
    const shown = useRef<Tiling | undefined>(undefined);
    const applying = useRef(false);
    const latest = useRef({ onTilingChange, onMeasured, charts, height: tiling?.height ?? 0 });
    latest.current = { onTilingChange, onMeasured, charts, height: tiling?.height ?? 0 };

    // the first tiling needs the canvas's size
    useLayoutEffect(() => {
        const el = scrollRef.current;
        if (tiling || !el || !charts.length) return;
        onTilingChange(firstTiling(panes, charts, { width: el.clientWidth, height: el.clientHeight }));
    }, [tiling, panes, charts, onTilingChange]);

    useEffect(() => {
        if (!api || !tiling || tiling === shown.current) return;
        shown.current = tiling;
        applying.current = true;
        try {
            api.fromJSON(toDockview(tiling, api.width || scrollRef.current?.clientWidth || 1200, charts, "chart"));
        } finally {
            applying.current = false;
        }
        // charts only change with the tiling, which is when they are given to dockview
    }, [api, tiling, charts]);

    useEffect(() => {
        if (!api) return;
        const record = () => {
            if (applying.current) return;
            const next = fromDockview(api.toJSON(), latest.current.height);
            shown.current = next;
            latest.current.onTilingChange(next);
        };
        const layout = api.onDidLayoutChange(record);
        // a drag is a move gesture: one redraw after it lands, and a measurement
        const startDrag = () => {
            const stop = startGesture("tiling move", (m) => latest.current.onMeasured(m));
            const end = () => {
                window.removeEventListener("dragend", end, true);
                window.removeEventListener("drop", end, true);
                stop();
            };
            window.addEventListener("dragend", end, true);
            window.addEventListener("drop", end, true);
        };
        const panelDrag = api.onWillDragPanel(startDrag);
        const groupDrag = api.onWillDragGroup(startDrag);
        return () => {
            layout.dispose();
            panelDrag.dispose();
            groupDrag.dispose();
        };
    }, [api]);

    // a chart picked elsewhere, such as in the inspector, is brought to the front of its tabs
    useEffect(() => {
        const panel = selectedChartId ? api?.getPanel(selectedChartId) : undefined;
        if (panel && !panel.api.isActive) panel.api.setActive();
    }, [api, selectedChartId]);

    // full screen: the card covers the part of the canvas in view, and the others keep their size
    // behind it, so that none of them is laid out or redrawn again
    const [fullBox, setFullBox] = useState<{ top: number; height: number }>();
    // the tiling's height before full screen, which may give the canvas more room than the tiling had
    const bodyRef = useRef<HTMLDivElement>(null);
    const heightBeforeFull = useRef(0);
    useLayoutEffect(() => {
        if (!fullId && bodyRef.current) heightBeforeFull.current = bodyRef.current.offsetHeight;
    });
    useLayoutEffect(() => {
        const el = scrollRef.current;
        if (!fullId || !el) return setFullBox(undefined);
        const measure = () => setFullBox({ top: el.scrollTop, height: el.clientHeight });
        const observer = new ResizeObserver(measure);
        observer.observe(el);
        measure();
        return () => observer.disconnect();
    }, [fullId]);

    // a gesture still running when this unmounts must not leave redraws held back
    useEffect(() => gestureStop, []);

    const onPointerDown = (e: React.PointerEvent) => {
        // dragging a divider is a resize gesture
        if (!(e.target instanceof Element) || !e.target.closest(".dv-sash")) return;
        const stop = startGesture("tiling resize", (m) => latest.current.onMeasured(m));
        window.addEventListener("pointerup", stop, { capture: true, once: true });
    };

    // While a tile is dragged near the top or bottom of the canvas, the canvas scrolls, so that the
    // ends of a tiling taller than the screen, where dockview docks across the whole width, can be
    // reached. It scrolls only while dragover events keep coming, so nothing is left running when a
    // drag ends however it ends.
    const autoScroll = useRef({ speed: 0, last: 0, frame: 0 });
    useEffect(() => () => cancelAnimationFrame(autoScroll.current.frame), []);
    const onDragOver = (e: React.DragEvent) => {
        const el = scrollRef.current;
        if (!el) return;
        const { top, bottom } = el.getBoundingClientRect();
        const near = Math.min(AUTOSCROLL_EDGE, el.clientHeight / 4);
        const depth =
            e.clientY < top + near
                ? e.clientY - (top + near)
                : e.clientY > bottom - near
                  ? e.clientY - (bottom - near)
                  : 0;
        const state = autoScroll.current;
        state.speed = (depth / near) * AUTOSCROLL_SPEED;
        state.last = performance.now();
        if (!state.speed || state.frame) return;
        const step = () => {
            if (!state.speed || performance.now() - state.last > 200) {
                state.frame = 0;
                return;
            }
            el.scrollTop += state.speed;
            state.frame = requestAnimationFrame(step);
        };
        state.frame = requestAnimationFrame(step);
    };

    return (
        // dragover only scrolls while dockview's own drag is under way; the drag itself is dockview's
        // biome-ignore lint/a11y/noStaticElementInteractions: see above
        <div
            ref={scrollRef}
            className={`lab-scroll lab-canvas workspace-tiles${fullId ? " has-full" : ""}`}
            onDragOver={onDragOver}
        >
            {!charts.length ? (
                <p className="workspace-tiles-empty">No charts in this view yet.</p>
            ) : (
                tiling && (
                    <div
                        ref={bodyRef}
                        className="workspace-tiles-body"
                        style={{
                            height: tiling.height,
                            ...(fullId &&
                                heightBeforeFull.current && { height: heightBeforeFull.current, minHeight: 0 }),
                            ...(fullBox && {
                                "--full-top": `${fullBox.top}px`,
                                "--full-height": `${fullBox.height}px`,
                            }),
                        }}
                        onPointerDownCapture={onPointerDown}
                    >
                        <TileContext.Provider value={props}>
                            <DockviewReact
                                components={components}
                                tabComponents={tabComponents}
                                singleTabMode="fullwidth"
                                onReady={({ api }: DockviewReadyEvent) => setApi(api)}
                                theme={dark ? themeDark : themeLight}
                                defaultRenderer="always"
                                disableFloatingGroups
                                dndEdges={DOCK_EDGES}
                            />
                        </TileContext.Provider>
                    </div>
                )
            )}
        </div>
    );
}
