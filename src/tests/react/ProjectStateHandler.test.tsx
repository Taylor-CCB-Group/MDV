import { cleanup, render, waitFor } from "@testing-library/react";
import { afterEach, describe, expect, test, vi } from "vitest";

const { postMock, chartManager } = vi.hoisted(() => ({
    postMock: vi.fn(),
    chartManager: { createInfoAlert: vi.fn(), setAllColumnsClean: vi.fn() },
}));
vi.mock("@/dataloaders/DataLoaderUtil", () => ({ getPostData: postMock }));
vi.mock("@/react/hooks", () => ({ useChartManager: () => chartManager }));

import ProjectStateHandlerWrapper from "@/react/ProjectStateHandler";

const graph = { schemaVersion: 1, nodes: [{ id: "patches" }] };

function save(data: object) {
    render(<ProjectStateHandlerWrapper root="/project/p" data={data} staticFolder={false} permission={true} />);
    return waitFor(() => expect(chartManager.setAllColumnsClean).toHaveBeenCalled());
}

const warned = () =>
    chartManager.createInfoAlert.mock.calls.some(
        ([message, config]) =>
            String(message).includes("did not save the computed graph") && config?.type === "warning",
    );

afterEach(() => {
    cleanup();
    vi.clearAllMocks();
});

describe("saving the computed graph with the view", () => {
    test("a server that predates computed graphs: the view saves, and the user is told the graph did not", async () => {
        postMock.mockResolvedValue({ success: true });
        await save({ view: {}, computed_graph: graph });
        expect(postMock).toHaveBeenCalledWith(
            "/project/p/save_state",
            expect.objectContaining({ computed_graph: graph }),
        );
        expect(warned()).toBe(true);
    });

    test("a server that stored it says so: no warning", async () => {
        postMock.mockResolvedValue({ success: true, computed_graph_saved: true });
        await save({ view: {}, computed_graph: graph });
        expect(warned()).toBe(false);
    });

    test("nothing to save: no warning from any server", async () => {
        postMock.mockResolvedValue({ success: true });
        await save({ view: {} });
        expect(warned()).toBe(false);
    });
});
