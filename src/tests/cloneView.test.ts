import { describe, expect, test, vi } from "vitest";
import ViewManager from "@/charts/ViewManager";

/** A chart manager showing one view, recording what cloning it does in order. */
function showingView() {
    const steps: string[] = [];
    const view = { name: "a", dataSources: { cells: {} }, initialCharts: { cells: [{ id: "c1" }] }, links: [] };
    const chartManager = {
        viewData: view,
        dsIndex: { cells: {} },
        contentDiv: document.createElement("div"),
        getState: () => ({ view: JSON.parse(JSON.stringify(view)) }),
        removeAllCharts: () => steps.push("remove charts"),
        _init: async (v: { name: string }) => {
            steps.push(`build ${v.name}`);
        },
    };
    Reflect.set(window, "mdv", { chartManager });
    const views = new ViewManager("a", ["a"]);
    vi.spyOn(views, "saveView").mockResolvedValue(undefined);
    return { views, steps };
}

describe("cloning a view", () => {
    test("removes the charts shown before building the clone's own", async () => {
        const { views, steps } = showingView();
        await views.addView("b", {}, true);
        expect(steps).toEqual(["remove charts", "build b"]);
    });
});
