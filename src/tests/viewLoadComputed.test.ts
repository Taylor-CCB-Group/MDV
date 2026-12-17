import { describe, expect, test, vi } from "vitest";
import ViewManager from "@/charts/ViewManager";

/** A chart manager whose views load when the test says, with the computed graph's view hooks. */
function loadingViews() {
    const loads = new Map<string, PromiseWithResolvers<object>>();
    const computed = { leaveView: vi.fn(), closeView: vi.fn(async () => {}) };
    const chartManager = {
        viewData: { dataSources: {} },
        dsIndex: {},
        contentDiv: document.createElement("div"),
        computed,
        getState: () => ({ view: {} }),
        removeAllCharts: () => {},
        viewLoader: (view: string) => {
            const load = Promise.withResolvers<object>();
            loads.set(view, load);
            return load.promise;
        },
        _init: async () => {},
    };
    Reflect.set(window, "mdv", { chartManager });
    return { views: new ViewManager("a", ["a", "b", "c"]), loads, computed };
}

describe("a view that fails to load", () => {
    test("releases what the computed graph pulled for the old view", async () => {
        const { views, loads, computed } = loadingViews();
        const loading = views.changeView("b");
        expect(computed.leaveView).toHaveBeenCalledTimes(1);
        loads.get("b")?.reject(new Error("gone"));
        expect(await loading).toBe(false);
        expect(computed.closeView).toHaveBeenCalledTimes(1);
    });

    test("leaves a view opened after it alone", async () => {
        const { views, loads, computed } = loadingViews();
        const b = views.changeView("b");
        const c = views.changeView("c");
        loads.get("c")?.resolve({});
        expect(await c).toBe(true);
        loads.get("b")?.reject(new Error("gone"));
        expect(await b).toBe(false);
        expect(computed.closeView).not.toHaveBeenCalled();
    });
});
