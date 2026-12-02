/**
 * PROTOTYPE (layout lab) — throwaway. A tiling layout (dockview) hosting the same real charts,
 * to compare with the grid engines and with mosaic. Drag a chart's header onto an edge of another
 * chart to split it, or onto its middle to stack them as tabs; drag a divider to resize both
 * neighbours together. Kept per view in this browser only (`window.__labTiling` has it).
 */
import {
    DockviewDefaultTab,
    DockviewReact,
    type DockviewReadyEvent,
    type IDockviewPanelHeaderProps,
    type IDockviewPanelProps,
    Orientation,
    type SerializedDockview,
    themeDark,
    themeLightSpaced,
} from "dockview-react";
import "dockview-react/dist/styles/dockview.css";
import { useRef, useSyncExternalStore } from "react";
import type { Measurement } from "@/react/layout/gestures";
import { MIN_TILE, type Pane, type Tile, type Tiling } from "@/react/layout/tiling";
import ChartHost from "./ChartHost";
import type { LabChart } from "./labShared";
import TilingFrame, { loadTiling, saveTiling, startGesture } from "./TilingFrame";

export type TilingProps = {
    charts: LabChart[];
    panes: Pane[];
    onMeasured: (m: Measurement) => void;
    /** identifies the view, so each view keeps its own tiling */
    storageKey: string;
};

type PanelParams = { chartId: string };
type GridNode = SerializedDockview["grid"]["root"];

/** Dockview's own format for a tiling: the direction of a branch alternates with its depth. */
function toDockview({ root, height }: Tiling, width: number, charts: readonly LabChart[]): SerializedDockview {
    const node = (tile: Tile, size: number, w: number, h: number): GridNode => {
        if (typeof tile === "string") {
            return { type: "leaf", size, data: { id: `group-${tile}`, views: [tile], activeView: tile } };
        }
        const row = tile.split === "row";
        return {
            type: "branch",
            size,
            data: tile.children.map((child, n) => {
                const length = ((row ? w : h) * tile.sizes[n]) / 100;
                return node(child, length, row ? length : w, row ? h : length);
            }),
        };
    };
    const tree: Tile = typeof root === "string" ? { split: "row", sizes: [100], children: [root] } : root;
    const row = tree.split === "row";
    return {
        grid: {
            root: node(tree, row ? height : width, width, height),
            width,
            height,
            orientation: row ? Orientation.HORIZONTAL : Orientation.VERTICAL,
        },
        panels: Object.fromEntries(
            charts.map(({ id, title }) => [
                id,
                {
                    id,
                    contentComponent: "chart",
                    title: title || id,
                    params: { chartId: id },
                    renderer: "always",
                    minimumWidth: MIN_TILE.width / 2,
                    minimumHeight: MIN_TILE.height / 2,
                },
            ]),
        ),
    };
}

function useDarkTheme() {
    return useSyncExternalStore(
        (onChange) => {
            const mo = new MutationObserver(onChange);
            mo.observe(document.documentElement, { attributes: true, attributeFilter: ["class"] });
            return () => mo.disconnect();
        },
        () => document.documentElement.classList.contains("dark"),
    );
}

/** A closed panel could not be got back here. */
const HeaderTab = (props: IDockviewPanelHeaderProps) => <DockviewDefaultTab {...props} hideClose />;

export default function TilingMode({ charts, panes, onMeasured, storageKey }: TilingProps) {
    const dark = useDarkTheme();
    const chartsRef = useRef(charts);
    chartsRef.current = charts;
    const measured = useRef(onMeasured);
    measured.current = onMeasured;
    const ids = charts.map(({ id }) => id);
    const [saved] = useRef([loadTiling<SerializedDockview>("tiling", storageKey, ids)]).current;

    const components = useRef({
        chart: ({ params }: IDockviewPanelProps<PanelParams>) => {
            const chart = chartsRef.current.find((c) => c.id === params.chartId);
            return chart ? (
                <div className="lab-tile">
                    <ChartHost chart={chart.chart} />
                </div>
            ) : null;
        },
    }).current;

    const onReady = ({ api }: DockviewReadyEvent, tiling: Tiling) => {
        const initial = () => toDockview(tiling, api.width || 1200, charts);
        try {
            api.fromJSON(saved?.state ?? initial());
        } catch (error) {
            console.warn("layout lab: could not restore the tiling", error);
            api.clear();
            api.fromJSON(initial());
        }
        const record = () => {
            const state = api.toJSON();
            Object.assign(window, { __labTiling: state });
            saveTiling("tiling", storageKey, { ids, height: saved?.height ?? tiling.height, state });
        };
        record();
        api.onDidLayoutChange(record);
        // a tab drag is a move gesture: one redraw after it lands, and a measurement
        api.onWillDragPanel(() => {
            const stop = startGesture("dockview move", (m) => measured.current(m));
            const end = () => {
                window.removeEventListener("dragend", end, true);
                window.removeEventListener("drop", end, true);
                stop();
            };
            window.addEventListener("dragend", end, true);
            window.addEventListener("drop", end, true);
        });
    };

    const onPointerDown = (e: React.PointerEvent) => {
        // dragging a divider is a resize gesture
        if (!(e.target instanceof Element) || !e.target.closest(".dv-sash")) return;
        const stop = startGesture("dockview resize", (m) => measured.current(m));
        window.addEventListener("pointerup", stop, { capture: true, once: true });
    };

    return (
        <TilingFrame panes={panes} savedHeight={saved?.height}>
            {(tiling) => (
                <div style={{ height: "100%" }} onPointerDownCapture={onPointerDown}>
                    <DockviewReact
                        components={components}
                        defaultTabComponent={HeaderTab}
                        singleTabMode="fullwidth"
                        onReady={(event) => onReady(event, tiling)}
                        theme={dark ? themeDark : themeLightSpaced}
                        defaultRenderer="always"
                        disableFloatingGroups
                    />
                </div>
            )}
        </TilingFrame>
    );
}
