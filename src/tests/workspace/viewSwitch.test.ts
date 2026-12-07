import { describe, expect, test } from "vitest";
import { ViewSwitch } from "@/react/workspace/legacy/viewSwitch";
import type { RuntimeEvent } from "@/react/workspace/types";

/**
 * How loading a view ends: `loads`; `fails` (resolves false); `throws` (rejects while building); `throws late`
 * (reports `view_loaded` part way through building, then rejects, as ChartManager._init can).
 */
type Outcome = "loads" | "fails" | "throws" | "throws late";

/** Like ViewManager: the view asked for becomes current before it loads, and stays current if it fails. */
function switchWith(outcome: (viewId: string) => Outcome) {
    let current = "a";
    const events: string[] = [];
    const views = new ViewSwitch(
        {
            current: () => current,
            change: async (viewId) => {
                current = viewId;
                const how = outcome(viewId);
                if (how === "loads" || how === "throws late") views.viewLoaded();
                if (how === "throws" || how === "throws late") throw new Error(`view '${viewId}' failed to build`);
                return how === "loads";
            },
        },
        (event: RuntimeEvent) => events.push(event.type === "view-failed" ? `failed ${event.viewId}` : event.type),
    );
    /** Like ViewManager.renameView, which renames the current view if it is the one renamed. */
    const rename = (from: string, to: string) => {
        if (current === from) current = to;
        views.renamed(from, to);
    };
    return { views, events, current: () => current, rename };
}

const settle = () => new Promise((resolve) => setTimeout(resolve));
async function open(views: ViewSwitch, viewId: string) {
    views.open(viewId);
    await settle();
}

describe("opening a view", () => {
    test("reports a view that loads", async () => {
        const { views, events } = switchWith(() => "loads");
        await open(views, "b");
        expect(events).toEqual(["view-loading", "view-ready"]);
    });

    test.each(["fails", "throws"] as const)("reports a view that %s", async (how) => {
        const { views, events } = switchWith(() => how);
        await open(views, "b");
        expect(events).toEqual(["view-loading", "failed b"]);
    });

    test("reports a view that says it loaded, then fails to build", async () => {
        const { views, events } = switchWith(() => "throws late");
        await open(views, "b");
        expect(events).toEqual(["view-loading", "failed b"]);
    });

    test("can retry a view that failed, though it is current", async () => {
        let b: Outcome = "throws";
        const { views, events, current } = switchWith(() => b);
        await open(views, "b");
        expect(current()).toBe("b");
        b = "loads";
        await open(views, "b");
        expect(events).toEqual(["view-loading", "failed b", "view-loading", "view-ready"]);
    });

    test("can retry the first view after it and another both failed", async () => {
        // a is shown; b fails; going back to a fails; a must still be retried
        let a: Outcome = "fails";
        const { views, events } = switchWith((viewId) => (viewId === "a" ? a : "throws"));
        await open(views, "b");
        await open(views, "a");
        a = "loads";
        await open(views, "a");
        expect(events).toEqual(["view-loading", "failed b", "view-loading", "failed a", "view-loading", "view-ready"]);
    });

    test("can open another view after one failed", async () => {
        const { views, events } = switchWith((viewId) => (viewId === "b" ? "throws late" : "loads"));
        await open(views, "b");
        await open(views, "c");
        expect(events).toEqual(["view-loading", "failed b", "view-loading", "view-ready"]);
    });

    test("does nothing for the view already shown", async () => {
        const { views, events } = switchWith(() => "loads");
        await open(views, "a");
        await open(views, "b");
        await open(views, "b");
        expect(events).toEqual(["view-loading", "view-ready"]);
    });

    test("reports a view loaded some other way, outside a switch", () => {
        const { views, events } = switchWith(() => "loads");
        views.viewLoaded();
        expect(events).toEqual(["view-ready"]);
    });

    test("knows the view shown by its new name once it is renamed", async () => {
        const { views, events, rename } = switchWith(() => "loads");
        await open(views, "b");
        rename("b", "c");
        events.length = 0;
        await open(views, "c");
        expect(events).toEqual([]);
        // a view given the old name is another view, and opens
        rename("a", "b");
        await open(views, "b");
        expect(events).toEqual(["view-loading", "view-ready"]);
    });
});
