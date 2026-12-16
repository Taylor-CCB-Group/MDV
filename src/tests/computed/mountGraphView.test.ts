import { afterEach, describe, expect, test, vi } from "vitest";
import { GraphViewState } from "@/computed/graphViewState";
import { leaveFullscreenWhenShown } from "@/computed/ui/mountGraphView";

/**
 * The legacy UI's graph view is fixed over the page, so a chart or datasource that is fullscreen
 * would hide it: each "Show in graph" leaves fullscreen first.
 */
describe("leaving fullscreen to show the graph", () => {
    const host = document.createElement("div");
    const other = document.createElement("div");
    let stop = () => {};
    afterEach(() => {
        stop();
        // jsdom has no fullscreen: these are the test's own
        Reflect.deleteProperty(document, "fullscreenElement");
        Reflect.deleteProperty(document, "exitFullscreen");
    });

    function fullscreen(element: Element | null) {
        const exit = vi.fn(async () => {});
        Object.defineProperty(document, "fullscreenElement", { value: element, configurable: true });
        Object.defineProperty(document, "exitFullscreen", { value: exit, configurable: true });
        return exit;
    }

    test("each show leaves another element's fullscreen, even when it shows the item already selected", () => {
        const view = new GraphViewState();
        stop = leaveFullscreenWhenShown(view, host);
        const exit = fullscreen(other);
        view.show({ table: "patches" });
        expect(exit).toHaveBeenCalledTimes(1);
        view.show({ table: "patches" });
        expect(exit).toHaveBeenCalledTimes(2);
    });

    test("closing the view, or a fullscreen that holds the view, is left alone", () => {
        const view = new GraphViewState();
        view.show({ table: "patches" });
        stop = leaveFullscreenWhenShown(view, host);
        const exit = fullscreen(other);
        view.setOpen(false);
        other.appendChild(host);
        view.show({ table: "patches" });
        other.removeChild(host);
        expect(exit).not.toHaveBeenCalled();
    });
});
