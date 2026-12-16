import { cleanup, fireEvent, render, screen, waitFor } from "@testing-library/react";
import { afterEach, describe, expect, test, vi } from "vitest";

const { postMock, chartManager } = vi.hoisted(() => ({
    postMock: vi.fn(),
    chartManager: {
        createInfoAlert: vi.fn(),
        setAllColumnsClean: vi.fn(),
        computed: { saveAnalyses: vi.fn(), reloadAnalyses: vi.fn() },
    },
}));
vi.mock("@/dataloaders/DataLoaderUtil", () => ({ getPostData: postMock }));
vi.mock("@/react/hooks", () => ({ useChartManager: () => chartManager }));

import ProjectStateHandlerWrapper from "@/react/ProjectStateHandler";

function save(data: object = { view: {} }) {
    render(<ProjectStateHandlerWrapper root="/project/p" data={data} staticFolder={false} permission={true} />);
}

const saved = () => waitFor(() => expect(chartManager.setAllColumnsClean).toHaveBeenCalled());
const alerted = (pattern: RegExp) =>
    waitFor(() =>
        expect(chartManager.createInfoAlert.mock.calls.some(([message]) => pattern.test(String(message)))).toBe(true),
    );

afterEach(() => {
    cleanup();
    vi.clearAllMocks();
});

describe("saving a project commits its analyses, then the view", () => {
    test("the analyses are committed before the view is posted, and the view no longer carries the graph", async () => {
        chartManager.computed.saveAnalyses.mockResolvedValue({ ok: true, committed: true });
        postMock.mockResolvedValue({ success: true });
        save({ view: {} });
        await saved();
        expect(postMock).toHaveBeenCalledWith("/project/p/save_state", { view: {} });
        expect(chartManager.computed.saveAnalyses.mock.invocationCallOrder[0]).toBeLessThan(
            postMock.mock.invocationCallOrder[0] ?? 0,
        );
    });

    test("a conflict stops the save and offers to reload the other version", async () => {
        chartManager.computed.saveAnalyses.mockResolvedValue({
            ok: false,
            kind: "conflict",
            documents: ["a1"],
            reason: "Changed by someone else since it was loaded: a1",
        });
        save();
        fireEvent.click(await screen.findByRole("button", { name: /reload their version/i }));
        expect(chartManager.computed.reloadAnalyses).toHaveBeenCalledWith(["a1"]);
        expect(postMock).not.toHaveBeenCalled();
    });

    test("a reload that fails or is refused is reported", async () => {
        chartManager.computed.saveAnalyses.mockResolvedValue({
            ok: false,
            kind: "conflict",
            documents: ["a1"],
            reason: "Changed by someone else since it was loaded: a1",
        });
        chartManager.computed.reloadAnalyses.mockResolvedValue({ ok: false, message: "Other changes depend on it" });
        save();
        fireEvent.click(await screen.findByRole("button", { name: /reload their version/i }));
        expect((await screen.findAllByText(/Other changes depend on it/)).length).toBeGreaterThan(0);
    });

    test("a wrong clock stops the save and says how far off it is", async () => {
        chartManager.computed.saveAnalyses.mockResolvedValue({
            ok: false,
            kind: "clock-skew",
            minutes: 25,
            message: "",
        });
        save();
        await alerted(/clock is 25 minutes/);
        expect(postMock).not.toHaveBeenCalled();
    });

    test("a save that couldn't be confirmed says so", async () => {
        chartManager.computed.saveAnalyses.mockResolvedValue({ ok: false, kind: "unconfirmed", message: "" });
        save();
        await alerted(/Couldn't confirm the save; reload to check/);
        expect(postMock).not.toHaveBeenCalled();
    });
});
