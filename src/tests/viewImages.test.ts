import { afterEach, describe, expect, test, vi } from "vitest";
import ViewManager from "@/charts/ViewManager";

/** A chart manager showing view "a", saved with an image, which records each state it saves. */
function showingView() {
    const saved: { view: { viewImage?: string } }[] = [];
    const chartManager = {
        contentDiv: document.createElement("div"),
        getState: () => ({ view: { dataSources: {}, initialCharts: {} } }),
        viewLoader: async (viewId: string) => (viewId === "a" ? { viewImage: "the saved image" } : {}),
        _callListeners: (type: string, state: { view: { viewImage?: string } }) => {
            if (type === "state_saved") saved.push(state);
        },
    };
    Reflect.set(window, "mdv", { chartManager });
    const views = new ViewManager("a", ["a"]);
    const screenshot = vi.spyOn(views, "createImageofView").mockResolvedValue("a new image");
    return { views, saved, screenshot };
}

afterEach(() => Reflect.deleteProperty(window, "mdv"));

describe("the images the gallery shows", () => {
    test("are the pane views' own, as they always have been", async () => {
        const { views } = showingView();
        expect(await views.getViewDetails()).toEqual([{ name: "a", image: "the saved image" }]);
    });

    test("are the workspace's, where it has one for a view, and the pane view's where it has none", async () => {
        const { views } = showingView();
        views.all_views = ["a", "b"];
        views.viewImageLoader = async (view) => (view === "b" ? "the workspace image" : undefined);
        expect(await views.getViewDetails()).toEqual([
            { name: "a", image: "the saved image" },
            { name: "b", image: "the workspace image" },
        ]);
    });
});

describe("the image a view is saved with", () => {
    test("is taken anew with each save, as it always has been", async () => {
        const { views, saved, screenshot } = showingView();
        await views.saveView();
        expect(screenshot).toHaveBeenCalledTimes(1);
        expect(saved.at(-1)?.view.viewImage).toBe("a new image");
    });

    test("is the one the view was saved with while the workspace shows the views", async () => {
        const { views, saved, screenshot } = showingView();
        views.keepViewImages = true;
        await views.saveView();
        expect(screenshot).not.toHaveBeenCalled();
        expect(saved.at(-1)?.view.viewImage).toBe("the saved image");
    });
});
