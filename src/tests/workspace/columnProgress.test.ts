import { afterEach, describe, expect, test, vi } from "vitest";
import { ColumnProgress, type ColumnProgressState } from "@/react/workspace/runtime/columnProgress";

afterEach(() => vi.useRealTimers());

/** A store's loaded fields, and a loader whose requests finish when a test says. */
function setup(loaded: string[] = []) {
    const withData = [...loaded];
    const requests: { finish: () => void }[] = [];
    const reports: ColumnProgressState[] = [];
    const progress = new ColumnProgress(
        {
            load: (_ds, _fields, onLoaded) => requests.push({ finish: onLoaded }),
            ensure: () => new Promise<void>((resolve) => requests.push({ finish: resolve })),
        },
        () => withData,
        (state) => reports.push(state),
        100,
    );
    return { progress, withData, requests, reports };
}

describe("ColumnProgress", () => {
    test("counts fields without data once, and each batch as it arrives", () => {
        vi.useFakeTimers();
        const { progress, withData, requests, reports } = setup(["x"]);
        progress.columns.load("cells", ["x", "a", "b", "c"], () => {});
        progress.columns.load("cells", ["a", "d"], () => {});
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 4, failed: 0, done: false });
        withData.push("a", "b");
        vi.advanceTimersByTime(100);
        expect(reports.at(-1)).toEqual({ loaded: 2, total: 4, failed: 0, done: false });
        withData.push("c", "d");
        for (const request of requests) request.finish();
        expect(reports.at(-1)).toEqual({ loaded: 4, total: 4, failed: 0, done: true });
        // the next request starts a new count
        progress.columns.load("cells", ["e"], () => {});
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 1, failed: 0, done: false });
        progress.dispose();
    });

    test("a field its request finished without has failed", async () => {
        const { progress, requests, reports } = setup();
        const ensured = progress.columns.ensure("cells", ["a", { link: "rows" }]);
        // links are loaded, not counted
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 1, failed: 0, done: false });
        requests[0].finish();
        await ensured;
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 1, failed: 1, done: true });
    });

    test("a field two requests load has only failed once neither brought it", () => {
        const { progress, withData, requests, reports } = setup();
        progress.columns.load("cells", ["a"], () => {});
        progress.columns.load("cells", ["a"], () => {});
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 1, failed: 0, done: false });
        // the first finishes without it: the second is still loading it
        requests[0].finish();
        expect(reports.at(-1)).toEqual({ loaded: 0, total: 1, failed: 0, done: false });
        withData.push("a");
        requests[1].finish();
        expect(reports.at(-1)).toEqual({ loaded: 1, total: 1, failed: 0, done: true });
    });

    test("fields that all have data are not counted", () => {
        const { progress, reports } = setup(["x"]);
        const onLoaded = vi.fn();
        progress.columns.load("cells", ["x"], onLoaded);
        expect(reports).toEqual([]);
    });
});
