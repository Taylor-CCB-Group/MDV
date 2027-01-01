import { cleanup, render, screen } from "@testing-library/react";
import { observable, runInAction } from "mobx";
import { afterEach, describe, expect, test, vi } from "vitest";
import type { ChartPanel } from "@/charts/BaseChart";
import type ChartManager from "@/charts/ChartManager";
import ChartTab from "@/react/inspector/ChartTab";
import type { ChartPanelView, InspectorRuntime } from "@/react/inspector/types";
import type { RuntimeEvent } from "@/react/workspace/types";

vi.mock("@/charts/dialogs/AddChartDialogReact", () => ({ default: vi.fn() }));
vi.mock("@/charts/dialogs/ViewDialogWrapper", () => ({ default: vi.fn() }));
vi.mock("@/react/components/SettingsDialogComponent", () => ({ default: () => null }));

import { LegacyChartAdapter } from "@/react/workspace/legacy/LegacyChartAdapter";
import { WorkspaceNotices } from "@/react/workspace/notices";

afterEach(cleanup);

/** Just enough of ChartManager, with one chart, for the adapter to host it. */
function fakeChartManager(panels: ChartPanel[], dataSources: object[] = [], computed?: object) {
    const div = document.createElement("div");
    document.body.appendChild(div);
    const host: { panelHost?: { open(panelId: string): void } } = {};
    const chart = {
        ...host,
        config: { id: "c1", type: "spatial", title: "Tissue", size: [300, 200] },
        observable: {},
        paneGeometry: undefined,
        getDiv: () => div,
        setSize: () => {},
        panels: () => panels,
    };
    const fake = {
        charts: { c1: { chart, dataSource: { name: "cells" } } },
        dsIndex: {},
        dataSources,
        computed,
        viewManager: { current_view: "main", all_views: ["main"], checkAndChangeView: () => {} },
        addListener: () => {},
    };
    // the adapter reads only the parts above
    return { chart, cm: fake as unknown as ChartManager };
}

describe("LegacyChartAdapter chart panels", () => {
    test("offers a chart's panels with their content", () => {
        const { cm } = fakeChartManager([{ id: "layers", label: "Layers", render: () => "the layers" }]);
        const panels = new LegacyChartAdapter(cm, new WorkspaceNotices()).chartPanels("c1");
        expect(panels).toEqual([{ id: "layers", label: "Layers", content: "the layers" }]);
    });

    test("a hosted chart asks the workspace for its panels instead of opening a dialog", () => {
        const { chart, cm } = fakeChartManager([]);
        const adapter = new LegacyChartAdapter(cm, new WorkspaceNotices());
        const events: RuntimeEvent[] = [];
        adapter.subscribe((event) => events.push(event));
        const hosted = adapter.hostChart("c1", document.createElement("div"));
        chart.panelHost?.open("layers");
        expect(events).toEqual([{ type: "panel-requested", chartId: "c1", panel: "layers" }]);
        hosted.release();
        expect(chart.panelHost).toBeUndefined();
    });
});

describe("LegacyChartAdapter data sources", () => {
    /** ChartManager's datasource list as it keeps it: shallow observable, changed in place. */
    const observableList = () => observable.array<object>([], { deep: false });

    // a layer acquiring its patch table, say, after the view loaded: the Data tab shouldn't wait for a filter
    test("registering or removing a derived table tells the workspace its data sources changed", () => {
        const dataSources = observableList();
        const { cm } = fakeChartManager([], dataSources);
        const events: string[] = [];
        new LegacyChartAdapter(cm, new WorkspaceNotices()).subscribe((event) => events.push(event.type));
        runInAction(() => dataSources.push({ name: "patches", dataStore: {}, derived: true }));
        expect(events).toEqual(["data-changed"]);
        runInAction(() => dataSources.splice(0, 1));
        expect(events).toEqual(["data-changed", "data-changed"]);
    });

    test("a graph edit to the columns of a table not computed yet tells the workspace", () => {
        // the computed graph's derived tables, as `ProjectData` reads them
        const derived = observable.map<string, { columns: readonly unknown[] }>([["patches", { columns: ["id"] }]], {
            deep: false,
        });
        const computed = { runtime: { derived }, samplesOf: () => undefined };
        const { cm } = fakeChartManager([], observableList(), computed);
        const adapter = new LegacyChartAdapter(cm, new WorkspaceNotices());
        const events: string[] = [];
        adapter.subscribe((event) => events.push(event.type));
        runInAction(() => derived.set("patches", { columns: ["id", "mean"] }));
        expect(events).toEqual(["data-changed"]);
        expect(adapter.dataSourceSummaries().map(({ name, columnCount }) => [name, columnCount])).toEqual([
            ["patches", 2],
        ]);
    });

    test("a derived table registered after the view loaded reports its store being replaced", () => {
        const dataSources = observableList();
        const { cm } = fakeChartManager([], dataSources);
        const events: string[] = [];
        new LegacyChartAdapter(cm, new WorkspaceNotices()).subscribe((event) => events.push(event.type));
        // a table with no chart on it, registered after the adapter started
        const table: { name: string; dataStore: object; derived: true; rebuilding?: Promise<void> } = {
            name: "other",
            dataStore: {},
            derived: true,
        };
        const other = observable(table, { dataStore: observable.ref, rebuilding: observable.ref });
        runInAction(() => dataSources.push(other));
        // its store replaced, as a new patch size does
        runInAction(() => {
            other.rebuilding = new Promise(() => {});
            other.dataStore = {};
        });
        expect(events).toContain("data-source-rebuilding");
    });
});

function runtimeWith(panels: ChartPanelView[]): InspectorRuntime {
    return {
        settingsPanel: () => <p>the settings</p>,
        chartPanels: () => panels,
        columns: () => [],
        resetFilters: () => {},
    };
}
const chart = { id: "c1", title: "Tissue", type: "spatial", dataSource: "cells", description: "", filtering: false };

describe("ChartTab", () => {
    test("shows only the settings for a chart with no other panels", () => {
        render(<ChartTab chart={chart} runtime={runtimeWith([])} />);
        expect(screen.getByText("the settings")).toBeTruthy();
        expect(screen.queryByRole("heading")).toBeNull();
    });

    test("shows the settings of a chart selected before it was built once it is", () => {
        let built = false;
        const runtime: InspectorRuntime = {
            ...runtimeWith([]),
            settingsPanel: () => (built ? <p>the settings</p> : null),
        };
        const { rerender } = render(<ChartTab chart={chart} runtime={runtime} />);
        expect(screen.queryByText("the settings")).toBeNull();
        built = true;
        // built, the chart has a new summary under the same id
        rerender(<ChartTab chart={{ ...chart }} runtime={runtime} />);
        expect(screen.getByText("the settings")).toBeTruthy();
    });

    test("puts a chart's panels below its settings, each under its heading", () => {
        render(
            <ChartTab
                chart={chart}
                runtime={runtimeWith([{ id: "layers", label: "Layers", content: "the layers" }])}
            />,
        );
        expect(screen.getByRole("heading", { name: "Layers" })).toBeTruthy();
        const settings = screen.getByText("the settings");
        const layers = screen.getByText("the layers");
        expect(settings.compareDocumentPosition(layers) & Node.DOCUMENT_POSITION_FOLLOWING).toBeTruthy();
    });
});
