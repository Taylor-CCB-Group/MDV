import { act, cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, describe, expect, test } from "vitest";
import DataTab from "@/react/inspector/DataTab";
import type { DataSourceSummary, InspectorRuntime } from "@/react/inspector/types";

afterEach(cleanup);

function runtimeComputing(compute: (name: string) => Promise<void>): InspectorRuntime & { calls: string[] } {
    const calls: string[] = [];
    return {
        calls,
        settingsPanel: () => null,
        chartPanels: () => [],
        columns: () => [],
        resetFilters: () => {},
        computeDataSource: (name) => {
            calls.push(name);
            return compute(name);
        },
    };
}

const summary = (name: string, more: Partial<DataSourceSummary> = {}): DataSourceSummary => ({
    name,
    label: name,
    columnCount: 2,
    computed: true,
    filtered: 2,
    total: 2,
    ...more,
});

describe("the Data tab's derived tables", () => {
    test("one not computed yet offers Compute, and says why if it fails", async () => {
        const runtime = runtimeComputing(async () => {
            throw new Error("no image");
        });
        render(<DataTab dataSources={[summary("patches", { computed: false })]} charts={[]} runtime={runtime} />);
        expect(screen.getByText(/Not computed yet/)).toBeTruthy();
        await act(async () => fireEvent.click(screen.getByRole("button", { name: "Compute" })));
        expect(runtime.calls).toEqual(["patches"]);
        expect(screen.getByRole("alert").textContent).toContain("no image");
    });

    test("one computed per sample is not offered for computing all at once", () => {
        const runtime = runtimeComputing(async () => {});
        render(
            <DataTab
                dataSources={[summary("sample_patches", { computed: false, perSample: true })]}
                charts={[]}
                runtime={runtime}
            />,
        );
        expect(screen.getByText(/Computed per sample, as views show them/)).toBeTruthy();
        expect(screen.queryByRole("button", { name: "Compute" })).toBeNull();
    });

    test("one whose writers failed shows the failure and offers to compute it again", async () => {
        const runtime = runtimeComputing(async () => {});
        render(<DataTab dataSources={[summary("patches", { error: "no image" })]} charts={[]} runtime={runtime} />);
        expect(screen.getByRole("alert").textContent).toContain("no image");
        await act(async () => fireEvent.click(screen.getByRole("button", { name: "Compute again" })));
        expect(runtime.calls).toEqual(["patches"]);
    });

    test("one that is complete offers no retry", () => {
        render(<DataTab dataSources={[summary("patches")]} charts={[]} runtime={runtimeComputing(async () => {})} />);
        expect(screen.queryByRole("alert")).toBeNull();
        expect(screen.queryByRole("button", { name: "Compute again" })).toBeNull();
    });
});
