import { cleanup, render, screen } from "@testing-library/react";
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

afterEach(cleanup);

/** Just enough of ChartManager, with one chart, for the adapter to host it. */
function fakeChartManager(panels: ChartPanel[]) {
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
        dataSources: [],
        viewManager: { current_view: "main", all_views: ["main"], checkAndChangeView: () => {} },
        addListener: () => {},
    };
    // the adapter reads only the parts above
    return { chart, cm: fake as unknown as ChartManager };
}

describe("LegacyChartAdapter chart panels", () => {
    test("offers a chart's panels with their content", () => {
        const { cm } = fakeChartManager([{ id: "layers", label: "Layers", render: () => "the layers" }]);
        const panels = new LegacyChartAdapter(cm).chartPanels("c1");
        expect(panels).toEqual([{ id: "layers", label: "Layers", content: "the layers" }]);
    });

    test("a hosted chart asks the workspace for its panels instead of opening a dialog", () => {
        const { chart, cm } = fakeChartManager([]);
        const adapter = new LegacyChartAdapter(cm);
        const events: RuntimeEvent[] = [];
        adapter.subscribe((event) => events.push(event));
        const hosted = adapter.hostChart("c1", document.createElement("div"));
        chart.panelHost?.open("layers");
        expect(events).toEqual([{ type: "panel-requested", chartId: "c1", panel: "layers" }]);
        hosted.release();
        expect(chart.panelHost).toBeUndefined();
    });
});

function runtimeWith(panels: ChartPanelView[]): InspectorRuntime {
    return {
        settingsPanel: () => <p>the settings</p>,
        chartPanels: () => panels,
        columns: () => [],
        resetFilters: () => {},
        computeDataSource: async () => {},
    };
}
const chart = { id: "c1", title: "Tissue", type: "spatial", dataSource: "cells", description: "", filtering: false };

describe("ChartTab", () => {
    test("shows only the settings for a chart with no other panels", () => {
        render(<ChartTab chart={chart} runtime={runtimeWith([])} />);
        expect(screen.getByText("the settings")).toBeTruthy();
        expect(screen.queryByRole("heading")).toBeNull();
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
