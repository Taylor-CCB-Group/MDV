import { act, cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, describe, expect, test, vi } from "vitest";
import type { ChartPanel } from "@/charts/BaseChart";
import type ChartManager from "@/charts/ChartManager";
import ChartTab, { type PanelRequest } from "@/react/inspector/ChartTab";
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
    const chart = {
        config: { id: "c1", type: "spatial", title: "Tissue", size: [300, 200] },
        observable: {},
        panelHost: undefined as { open(panelId: string): void } | undefined,
        paneGeometry: undefined,
        getDiv: () => div,
        setSize: () => {},
        panels: () => panels,
    };
    const fake = {
        charts: { c1: { chart, dataSource: { name: "cells" } } },
        dsIndex: {},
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
    };
}
const chart = { id: "c1", title: "Tissue", type: "spatial", dataSource: "cells", description: "", filtering: false };

describe("ChartTab", () => {
    test("shows only the settings, with no heading, for a chart with no other panels", () => {
        render(<ChartTab chart={chart} runtime={runtimeWith([])} />);
        expect(screen.getByText("the settings")).toBeTruthy();
        expect(screen.queryByRole("button", { name: "Settings" })).toBeNull();
    });

    test("puts a chart's panels below its settings, each folding away", () => {
        render(
            <ChartTab
                chart={chart}
                runtime={runtimeWith([{ id: "layers", label: "Layers", content: "the layers" }])}
            />,
        );
        const headings = screen.getAllByRole("button").map((button) => button.textContent);
        expect(headings).toEqual(["Settings", "Layers"]);
        const layers = screen.getByRole("button", { name: "Layers" });
        fireEvent.click(layers);
        expect(layers.getAttribute("aria-expanded")).toBe("false");
        expect(screen.getByText("the layers").closest("[hidden]")).not.toBeNull();
    });

    test("opens and scrolls to a panel the chart asks for", () => {
        const runtime = runtimeWith([{ id: "layers", label: "Layers", content: "the layers" }]);
        const scrolled = vi.fn();
        Element.prototype.scrollIntoView = scrolled;
        const { rerender } = render(<ChartTab chart={chart} runtime={runtime} />);
        fireEvent.click(screen.getByRole("button", { name: "Layers" }));
        const request: PanelRequest = { chartId: "c1", panel: "layers", seq: 1 };
        act(() => rerender(<ChartTab chart={chart} runtime={runtime} request={request} />));
        expect(screen.getByRole("button", { name: "Layers" }).getAttribute("aria-expanded")).toBe("true");
        expect(scrolled).toHaveBeenCalled();
    });
});
