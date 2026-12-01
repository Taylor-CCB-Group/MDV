/**
 * PROTOTYPE (layout lab) — throwaway. A tiling layout (dockview) hosting the same real charts,
 * to compare with the grid engines. Drag a chart's tab onto an edge of another chart to split it,
 * or onto its middle to stack them as tabs; drag a divider to resize both neighbours together.
 *
 * The first layout is derived from the 12-column one: charts sharing a row become a horizontal
 * split, rows stack vertically. After that the tiling tree is its own state and is not written
 * back as `{x, y, w, h}`; it is kept per view in this browser only (`window.__labTiling` has it).
 */
import {
    type DockviewApi,
    DockviewReact,
    type DockviewReadyEvent,
    type IDockviewPanelProps,
    type SerializedDockview,
    themeDark,
    themeLightSpaced,
} from "dockview-react";
import "dockview-react/dist/styles/dockview.css";
import { useEffect, useRef, useSyncExternalStore } from "react";
import ChartHost from "./ChartHost";
import { type Layout12, toItems } from "./engine";
import { gestureStart, gestureStop, type LabChart, type Measurement, meterStart, meterStop } from "./labShared";

type Props = {
    charts: LabChart[];
    layout: Layout12;
    onMeasured: (m: Measurement) => void;
    /** identifies the view, so each view keeps its own tiling */
    storageKey: string;
};

type PanelParams = { chartId: string };

const storageName = (key: string) => `mdv.layoutLab.tiling.${key}`;

function loadTiling(key: string): SerializedDockview | null {
    try {
        const raw = localStorage.getItem(storageName(key));
        return raw ? (JSON.parse(raw) as SerializedDockview) : null;
    } catch {
        return null;
    }
}

function saveTiling(key: string, state: SerializedDockview) {
    try {
        localStorage.setItem(storageName(key), JSON.stringify(state));
    } catch {
        // best effort: the lab works without it
    }
}

export const clearTiling = (key: string) => {
    try {
        localStorage.removeItem(storageName(key));
    } catch {
        // nothing to clear
    }
};

/** Rows of the 12-column layout: charts whose tops share a row band, left to right. */
function rowsOf(layout: Layout12, ids: ReadonlySet<string>) {
    const items = toItems(layout)
        .filter(({ i }) => ids.has(i))
        .sort((a, b) => a.y - b.y || a.x - b.x);
    const rows: (typeof items)[] = [];
    for (const item of items) {
        const row = rows.at(-1);
        // same band when it starts before the row's first chart ends
        if (row && item.y < row[0].y + row[0].h) row.push(item);
        else rows.push([item]);
    }
    for (const row of rows) row.sort((a, b) => a.x - b.x);
    return rows;
}

function buildFromGrid(api: DockviewApi, charts: LabChart[], layout: Layout12) {
    const byId = new Map(charts.map((c) => [c.id, c]));
    const rows = rowsOf(layout, new Set(byId.keys()));
    // charts the layout doesn't place go in a last row
    const placed = new Set(rows.flat().map(({ i }) => i));
    const rest = charts.filter(({ id }) => !placed.has(id)).map(({ id }) => ({ i: id, x: 0, y: 0, w: 6, h: 6 }));
    if (rest.length) rows.push(rest);

    const add = (id: string, position?: Parameters<DockviewApi["addPanel"]>[0]["position"]) =>
        api.addPanel<PanelParams>({
            id,
            component: "chart",
            title: byId.get(id)?.title || id,
            params: { chartId: id },
            renderer: "always",
            ...(position ? { position } : {}),
        });

    rows.forEach((row, index) => {
        const [first, ...others] = row;
        // each row spans the whole width, below everything so far
        add(first.i, index ? { direction: "below" } : undefined);
        let previous = first.i;
        for (const item of others) {
            add(item.i, { referencePanel: previous, direction: "right" });
            previous = item.i;
        }
    });
    // proportions from the grid: widths within a row, heights between rows
    const width = api.width || 1200;
    const totalH = rows.reduce((sum, row) => sum + Math.max(...row.map((r) => r.h)), 0) || 1;
    const height = api.height || 800;
    for (const row of rows) {
        const rowH = Math.max(...row.map((r) => r.h));
        const rowW = row.reduce((sum, r) => sum + r.w, 0) || 1;
        for (const item of row) {
            api.getPanel(item.i)?.group.api.setSize({
                width: (width * item.w) / rowW,
                height: (height * rowH) / totalH,
            });
        }
    }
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

export default function TilingMode({ charts, layout, onMeasured, storageKey }: Props) {
    const dark = useDarkTheme();
    const chartsRef = useRef(charts);
    chartsRef.current = charts;
    const measured = useRef(onMeasured);
    measured.current = onMeasured;
    const apiRef = useRef<DockviewApi | null>(null);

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

    const onReady = ({ api }: DockviewReadyEvent) => {
        apiRef.current = api;
        const saved = loadTiling(storageKey);
        const ids = new Set(charts.map((c) => c.id));
        // a saved tiling is used only if it holds exactly this view's charts
        const savedIds = saved ? Object.keys(saved.panels) : [];
        if (saved && savedIds.length === ids.size && savedIds.every((id) => ids.has(id))) {
            try {
                api.fromJSON(saved);
            } catch {
                api.clear();
                buildFromGrid(api, charts, layout);
            }
        } else {
            buildFromGrid(api, charts, layout);
        }
        const record = () => {
            const state = api.toJSON();
            (window as unknown as { __labTiling?: SerializedDockview }).__labTiling = state;
            saveTiling(storageKey, state);
        };
        record();
        api.onDidLayoutChange(record);
        // a tab drag is a move gesture: one redraw after it lands, and a measurement
        api.onWillDragPanel(() => {
            gestureStart();
            meterStart();
            const end = () => {
                window.removeEventListener("dragend", end, true);
                window.removeEventListener("drop", end, true);
                gestureStop();
                void meterStop("tiling move").then((m) => measured.current(m));
            };
            window.addEventListener("dragend", end, true);
            window.addEventListener("drop", end, true);
        });
    };

    // dragging a divider is a resize gesture
    const rootRef = useRef<HTMLDivElement>(null);
    useEffect(() => {
        const root = rootRef.current;
        if (!root) return;
        const down = (e: PointerEvent) => {
            if (!(e.target instanceof Element) || !e.target.closest(".dv-sash")) return;
            gestureStart();
            meterStart();
            const up = () => {
                window.removeEventListener("pointerup", up, true);
                gestureStop();
                void meterStop("tiling resize").then((m) => measured.current(m));
            };
            window.addEventListener("pointerup", up, true);
        };
        root.addEventListener("pointerdown", down, true);
        return () => root.removeEventListener("pointerdown", down, true);
    }, []);

    return (
        <div ref={rootRef} className="lab-canvas lab-tiling">
            <DockviewReact
                components={components}
                onReady={onReady}
                theme={dark ? themeDark : themeLightSpaced}
                defaultRenderer="always"
                disableFloatingGroups
            />
        </div>
    );
}
