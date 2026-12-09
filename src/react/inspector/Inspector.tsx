/**
 * PROTOTYPE — the inspector: the selected chart's settings, the view's charts, and its data sources.
 * Docked beside the canvas, its left edge sets its width; popped out, it floats over the canvas, moved
 * by its grip and sized from its corner.
 */
import { GripVerticalIcon, SquareArrowOutUpRightIcon, SquareArrowRightEnterIcon, XIcon } from "lucide-react";
import {
    type Dispatch,
    type KeyboardEvent,
    type PointerEvent,
    type SetStateAction,
    useEffect,
    useId,
    useRef,
} from "react";
import ChartsTab, { type ChartsTabProps } from "./ChartsTab";
import ChartTab from "./ChartTab";
import DataTab from "./DataTab";
import {
    clampDockWidth,
    clampFloat,
    DOCK_WIDTH,
    type FloatRect,
    type InspectorPlacement,
    initialFloat,
    type Size,
} from "./placement";
import type { InspectorRuntime } from "./types";
import "./inspector.css";

export type InspectorTab = "chart" | "charts" | "data";
const TABS: readonly { id: InspectorTab; label: string }[] = [
    { id: "chart", label: "Chart" },
    { id: "charts", label: "Charts" },
    { id: "data", label: "Data" },
];

/** The tab an arrow, Home or End key moves to from `tab`, if it is one of those keys. */
function tabFromKey(key: string, tab: InspectorTab): InspectorTab | undefined {
    const index = TABS.findIndex(({ id }) => id === tab);
    const next = {
        ArrowLeft: (index + TABS.length - 1) % TABS.length,
        ArrowRight: (index + 1) % TABS.length,
        Home: 0,
        End: TABS.length - 1,
    }[key];
    return next === undefined ? undefined : TABS[next].id;
}

type Props = ChartsTabProps & {
    runtime: InspectorRuntime;
    tab: InspectorTab;
    onTab: (tab: InspectorTab) => void;
    onClose: () => void;
    placement: InspectorPlacement;
    onPlacement: Dispatch<SetStateAction<InspectorPlacement>>;
    /** whether the inspector can be popped out: not on a smaller window */
    canFloat: boolean;
};

/** How far an arrow key moves the inspector, or its edge. */
const KEY_STEP = 16;
const sameRect = (a: FloatRect, b: FloatRect) =>
    a.x === b.x && a.y === b.y && a.width === b.width && a.height === b.height;

/** Follows the pointer from `event` until it is let go, calling `onMove` with how far it has gone. */
function drag(event: PointerEvent<HTMLElement>, onMove: (dx: number, dy: number) => void) {
    if (event.button !== 0) return;
    event.preventDefault();
    const handle = event.currentTarget;
    const { clientX, clientY, pointerId } = event;
    handle.setPointerCapture(pointerId);
    const move = (e: globalThis.PointerEvent) => {
        if (e.pointerId === pointerId) onMove(e.clientX - clientX, e.clientY - clientY);
    };
    const end = (e: globalThis.PointerEvent) => {
        if (e.pointerId !== pointerId) return;
        handle.removeEventListener("pointermove", move);
        handle.removeEventListener("pointerup", end);
        handle.removeEventListener("pointercancel", end);
    };
    handle.addEventListener("pointermove", move);
    handle.addEventListener("pointerup", end);
    handle.addEventListener("pointercancel", end);
}

export default function Inspector({
    runtime,
    tab,
    onTab,
    onClose,
    placement,
    onPlacement,
    canFloat,
    ...chartsTab
}: Props) {
    const id = useId();
    const asideRef = useRef<HTMLElement>(null);
    const { state } = chartsTab;
    const loading = state.status === "loading";
    const selected = state.charts.find((chart) => chart.id === state.selectedChartIds[0]);
    const { floating, width, rect } = placement;

    /** the room the inspector has: the canvas and the inspector together */
    const bounds = (): Size | undefined => {
        const parent = asideRef.current?.parentElement;
        return parent ? { width: parent.clientWidth, height: parent.clientHeight } : undefined;
    };
    const setWidth = (next: number) => {
        const room = bounds();
        if (room) onPlacement((current) => ({ ...current, width: clampDockWidth(next, room.width) }));
    };
    const moveTo = (next: FloatRect) => {
        const room = bounds();
        if (room) onPlacement((current) => ({ ...current, rect: clampFloat(next, room) }));
    };
    const popOut = () => {
        const room = bounds();
        if (!room) return;
        onPlacement((current) => ({
            ...current,
            floating: true,
            rect: current.rect
                ? clampFloat(current.rect, room)
                : initialFloat(room, clampDockWidth(current.width, room.width)),
        }));
    };
    const dock = () => onPlacement((current) => ({ ...current, floating: false }));

    // floating, it stays inside the canvas as the window changes size, and keeps the size it is given at its corner
    useEffect(() => {
        const aside = asideRef.current;
        const parent = aside?.parentElement;
        if (!floating || !aside || !parent) return;
        const fit = () => {
            const room = { width: parent.clientWidth, height: parent.clientHeight };
            const size = { width: aside.offsetWidth, height: aside.offsetHeight };
            // a corner resize past the limits would leave the element at the size it was dragged to
            const fitted = clampFloat({ x: 0, y: 0, ...size }, room);
            if (fitted.width !== size.width) aside.style.width = `${fitted.width}px`;
            if (fitted.height !== size.height) aside.style.height = `${fitted.height}px`;
            onPlacement((current) => {
                if (!current.rect) return current;
                const next = clampFloat({ ...current.rect, ...size }, room);
                return sameRect(next, current.rect) ? current : { ...current, rect: next };
            });
        };
        const observer = new ResizeObserver(fit);
        observer.observe(parent);
        observer.observe(aside);
        return () => observer.disconnect();
    }, [floating, onPlacement]);

    const onEdgeKey = (event: KeyboardEvent) => {
        const step = { ArrowLeft: KEY_STEP, ArrowRight: -KEY_STEP }[event.key];
        if (step) setWidth(width + step);
        else if (event.key === "Home") setWidth(DOCK_WIDTH.min);
        else if (event.key === "End") setWidth(DOCK_WIDTH.max);
        else return;
        event.preventDefault();
    };
    const onGripKey = (event: KeyboardEvent) => {
        if (!rect) return;
        const [dx, dy] = {
            ArrowLeft: [-KEY_STEP, 0],
            ArrowRight: [KEY_STEP, 0],
            ArrowUp: [0, -KEY_STEP],
            ArrowDown: [0, KEY_STEP],
        }[event.key] ?? [0, 0];
        if (!dx && !dy) return;
        event.preventDefault();
        moveTo({ ...rect, x: rect.x + dx, y: rect.y + dy });
    };

    const style = floating && rect ? { left: rect.x, top: rect.y, width: rect.width, height: rect.height } : { width };
    return (
        <aside
            ref={asideRef}
            className={floating ? "workspace-inspector is-floating" : "workspace-inspector"}
            aria-label="Inspector"
            style={style}
        >
            {!floating && (
                // biome-ignore lint/a11y/useSemanticElements: an <hr> cannot be dragged or take focus
                <div
                    className="workspace-inspector-edge"
                    role="separator"
                    aria-orientation="vertical"
                    aria-label="Resize inspector"
                    aria-valuemin={DOCK_WIDTH.min}
                    aria-valuemax={DOCK_WIDTH.max}
                    aria-valuenow={width}
                    tabIndex={0}
                    onPointerDown={(event) => drag(event, (dx) => setWidth(width - dx))}
                    onDoubleClick={() => setWidth(DOCK_WIDTH.initial)}
                    onKeyDown={onEdgeKey}
                />
            )}
            <div className="workspace-inspector-head">
                {floating && rect && (
                    <button
                        type="button"
                        className="workspace-inspector-grip"
                        aria-label="Move inspector"
                        title="Drag to move, or use the arrow keys"
                        onPointerDown={(event) =>
                            drag(event, (dx, dy) => moveTo({ ...rect, x: rect.x + dx, y: rect.y + dy }))
                        }
                        onKeyDown={onGripKey}
                    >
                        <GripVerticalIcon aria-hidden="true" />
                    </button>
                )}
                <div className="workspace-inspector-tabs" role="tablist" aria-label="Inspector">
                    {TABS.map(({ id: value, label }) => (
                        <button
                            key={value}
                            type="button"
                            role="tab"
                            id={`${id}-${value}`}
                            aria-selected={tab === value}
                            aria-controls={tab === value ? `${id}-panel` : undefined}
                            tabIndex={tab === value ? 0 : -1}
                            onClick={() => onTab(value)}
                            onKeyDown={(event) => {
                                const next = tabFromKey(event.key, tab);
                                if (!next) return;
                                event.preventDefault();
                                onTab(next);
                                document.getElementById(`${id}-${next}`)?.focus();
                            }}
                        >
                            <span className="workspace-inspector-tab-label">{label}</span>
                            {value === "charts" && !loading && (
                                // read as "Charts 12"
                                <>
                                    {" "}
                                    <span className="workspace-inspector-badge">{state.charts.length}</span>
                                </>
                            )}
                        </button>
                    ))}
                </div>
                {floating ? (
                    <button type="button" aria-label="Dock inspector" title="Dock inspector" onClick={dock}>
                        <SquareArrowRightEnterIcon aria-hidden="true" />
                    </button>
                ) : (
                    canFloat && (
                        <button type="button" aria-label="Pop out inspector" title="Pop out inspector" onClick={popOut}>
                            <SquareArrowOutUpRightIcon aria-hidden="true" />
                        </button>
                    )
                )}
                <button type="button" aria-label="Close inspector" title="Close inspector" onClick={onClose}>
                    <XIcon aria-hidden="true" />
                </button>
            </div>
            <div
                className="workspace-inspector-body"
                role="tabpanel"
                id={`${id}-panel`}
                aria-labelledby={`${id}-${tab}`}
                key={tab}
            >
                {loading && <p className="workspace-inspector-note">Loading view…</p>}
                {!loading && tab === "chart" && <ChartTab chart={selected} runtime={runtime} />}
                {!loading && tab === "charts" && <ChartsTab {...chartsTab} />}
                {!loading && tab === "data" && (
                    <DataTab dataSources={state.dataSources} charts={state.charts} runtime={runtime} />
                )}
            </div>
        </aside>
    );
}
