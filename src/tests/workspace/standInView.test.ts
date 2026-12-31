import { describe, expect, test, vi } from "vitest";
import { realView, STAND_IN_VIEW, standInListener, standInStartup } from "@/react/workspace/legacy/standInView";

/** ChartManager opens only an empty stand-in view when the workspace runtime opens the views. */
describe("the stand-in view ChartManager opens", () => {
    const project = () => ({
        config: {
            initial_view: "cells",
            all_views: ["cells", "genes"],
            show_gallery_on_open: true,
            permission: "edit",
        },
        dataLoader: { viewLoader: vi.fn(async (viewId: string) => ({ name: viewId })), files: [] },
    });

    test("ChartManager is told to open the stand-in first, and not to open the gallery", () => {
        const { config, dataLoader } = project();
        const startup = standInStartup(config, dataLoader);
        expect(startup.config).toMatchObject({
            initial_view: STAND_IN_VIEW,
            all_views: ["cells", "genes"],
            show_gallery_on_open: false,
            // what reads ChartManager's permission edits the project and saves it, and its saves are dropped
            permission: "view",
        });
        expect(config.permission).toBe("edit");
        // the project's own config is what the runtime opens its first view from
        expect(config.initial_view).toBe("cells");
        expect(config.show_gallery_on_open).toBe(true);
    });

    test("the stand-in loads as a view with no datasources and no charts; any other view as saved", async () => {
        const { config, dataLoader } = project();
        const startup = standInStartup(config, dataLoader);
        expect(await startup.dataLoader.viewLoader(STAND_IN_VIEW)).toEqual({
            dataSources: {},
            initialCharts: {},
            links: [],
        });
        expect(dataLoader.viewLoader).not.toHaveBeenCalled();
        expect(await startup.dataLoader.viewLoader("genes")).toEqual({ name: "genes" });
        expect(startup.dataLoader.files).toBe(dataLoader.files);
    });

    test("the stand-in is no view to the runtime", () => {
        expect(realView(STAND_IN_VIEW)).toBeUndefined();
        expect(realView("cells")).toBe("cells");
        expect(realView(undefined)).toBeUndefined();
    });

    test("ChartManager's saves never reach the save handler", () => {
        const listener = vi.fn();
        const start = vi.fn();
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const wrapped = standInListener(listener, start);
        // its save on opening the stand-in, and any later one
        wrapped("state_saved", "cm", { view: {}, currentView: "cells" });
        wrapped("state_saved", "cm", { view: {}, currentView: STAND_IN_VIEW });
        warn.mockRestore();
        expect(listener).not.toHaveBeenCalled();
    });

    test("the workspace starts once, when ChartManager has opened the stand-in; other events pass on", () => {
        const listener = vi.fn();
        const start = vi.fn();
        const wrapped = standInListener(listener, start);
        wrapped("view_loaded", "cm", STAND_IN_VIEW);
        wrapped("view_loaded", "cm", STAND_IN_VIEW);
        expect(start).toHaveBeenCalledTimes(1);
        expect(start).toHaveBeenCalledWith("cm");
        wrapped("chart_added", "cm", "chart");
        expect(listener).toHaveBeenCalledWith("chart_added", "cm", "chart");
        expect(listener).toHaveBeenCalledTimes(1);
    });
});
