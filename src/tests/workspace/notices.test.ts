import { afterEach, describe, expect, test, vi } from "vitest";
import type { WorkspaceView } from "@/charts/schemas/WorkspaceViewSchema";
import { WorkspaceNotices } from "@/react/workspace/notices";
import { serverViewStore, TOO_OLD } from "@/react/workspace/runtime/viewStore";

const EMPTY_VIEW: WorkspaceView = {
    version: 2,
    charts: [],
    layout: { mode: "grid", grid: {}, tiling: null, hidden: {}, locked: [] },
    highlights: [],
    links: [],
};

afterEach(() => {
    vi.useRealTimers();
    vi.unstubAllGlobals();
});

describe("WorkspaceNotices", () => {
    test("a saved notice goes after a while; a failure stays until dismissed, so its reason can be read", () => {
        vi.useFakeTimers();
        const notices = new WorkspaceNotices();
        const heard = vi.fn();
        notices.subscribe(heard);
        notices.add("View saved", "info");
        notices.add("The view could not be saved: no space", "danger");
        expect(notices.getSnapshot().map(({ tone }) => tone)).toEqual(["info", "danger"]);
        vi.advanceTimersByTime(60000);
        expect(notices.getSnapshot().map(({ message }) => message)).toEqual(["The view could not be saved: no space"]);
        notices.dismiss(notices.getSnapshot()[0].id);
        expect(notices.getSnapshot()).toEqual([]);
        expect(heard).toHaveBeenCalled();
    });

    test("the same message again replaces the one shown", () => {
        const notices = new WorkspaceNotices();
        notices.add("same", "danger");
        notices.add("same", "danger");
        expect(notices.getSnapshot()).toHaveLength(1);
    });
});

describe("serverViewStore", () => {
    const respond = (status: number, body: unknown) =>
        vi.stubGlobal(
            "fetch",
            vi.fn(async () => new Response(JSON.stringify(body), { status })),
        );

    test("the server's reason for refusing a save is the error", async () => {
        respond(400, { success: false, error: "Not a valid workspace view: charts" });
        await expect(serverViewStore("/p").save("v", EMPTY_VIEW)).rejects.toThrow("Not a valid workspace view: charts");
    });

    test("a server without the routes says its MDV is too old to save, and has no workspace copies", async () => {
        respond(404, { message: "no matching route", status: "error" });
        const store = serverViewStore("/p");
        await expect(store.save("v", EMPTY_VIEW)).rejects.toThrow(TOO_OLD);
        await expect(store.load("v")).resolves.toBeNull();
    });
});
