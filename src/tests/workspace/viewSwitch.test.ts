import { describe, expect, test } from "vitest";
import { ViewSwitch } from "@/react/workspace/legacy/viewSwitch";
import type { RuntimeEvent } from "@/react/workspace/types";

/**
 * Like ViewManager: the view asked for becomes current before it loads, and stays current if it fails. `load` says
 * whether it loaded, or "throws" for a view that fails to build and rejects.
 */
function switchWith(load: (viewId: string) => boolean | "throws") {
    let current = "a";
    const events: RuntimeEvent["type"][] = [];
    const views = new ViewSwitch(
        {
            current: () => current,
            change: async (viewId) => {
                current = viewId;
                const loaded = load(viewId);
                if (loaded === "throws") throw new Error(`view '${viewId}' failed to build`);
                if (loaded) views.viewLoaded();
                return loaded;
            },
        },
        (event) => events.push(event.type),
    );
    return { views, events, current: () => current };
}

const settle = () => new Promise((resolve) => setTimeout(resolve));

describe("opening a view", () => {
    test("reports a view that fails to load", async () => {
        const { views, events } = switchWith(() => false);
        views.open("b");
        await settle();
        expect(events).toEqual(["view-loading", "view-failed"]);
    });

    test("can ask again for a view that failed, though it is current", async () => {
        let works = false;
        const { views, events, current } = switchWith(() => works);
        views.open("b");
        await settle();
        expect(current()).toBe("b");
        works = true;
        views.open("b");
        await settle();
        expect(events).toEqual(["view-loading", "view-failed", "view-loading"]);
    });

    test("can go back to the view shown before a failure", async () => {
        const { views, events } = switchWith((viewId) => viewId === "a");
        views.open("b");
        await settle();
        views.open("a");
        await settle();
        expect(events).toEqual(["view-loading", "view-failed", "view-loading"]);
    });

    test("does nothing for the view already shown, then for one that has loaded", async () => {
        const { views, events } = switchWith(() => true);
        views.open("a");
        views.open("b");
        await settle();
        views.open("b");
        await settle();
        expect(events).toEqual(["view-loading"]);
    });

    test("reports a view that rejects, and can retry it or open another", async () => {
        let b: boolean | "throws" = "throws";
        const { views, events } = switchWith((viewId) => (viewId === "b" ? b : true));
        views.open("b");
        await settle();
        expect(events).toEqual(["view-loading", "view-failed"]);
        b = true;
        views.open("b");
        await settle();
        expect(events).toEqual(["view-loading", "view-failed", "view-loading"]);
        b = "throws";
        views.open("c");
        await settle();
        views.open("b");
        await settle();
        expect(events).toEqual([
            "view-loading",
            "view-failed",
            "view-loading",
            "view-loading",
            "view-loading",
            "view-failed",
        ]);
        views.open("c");
        await settle();
        expect(events.at(-1)).toBe("view-loading");
    });
});
