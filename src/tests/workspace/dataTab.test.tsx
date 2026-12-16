import { cleanup, render, screen } from "@testing-library/react";
import { afterEach, describe, expect, test } from "vitest";
import DataTab from "@/react/inspector/DataTab";
import type { DataSourceSummary, InspectorRuntime } from "@/react/inspector/types";

afterEach(cleanup);

const runtime: InspectorRuntime = {
    settingsPanel: () => null,
    chartPanels: () => [],
    columns: () => [],
    resetFilters: () => {},
};

const summary = (name: string, more: Partial<DataSourceSummary> = {}): DataSourceSummary => ({
    name,
    label: name,
    columnCount: 2,
    computed: false,
    filtered: 0,
    total: 0,
    ...more,
});

describe("the Data tab's derived tables not computed yet", () => {
    test("are listed with their columns, to be computed by a view that uses them", () => {
        render(<DataTab dataSources={[summary("patches")]} charts={[]} runtime={runtime} />);
        expect(screen.getByText(/Computed when a view uses it · 2 columns/)).toBeTruthy();
        expect(screen.queryByRole("button", { name: /Compute/ })).toBeNull();
    });

    test("say when they are computed per sample", () => {
        render(
            <DataTab dataSources={[summary("sample_patches", { perSample: true })]} charts={[]} runtime={runtime} />,
        );
        expect(screen.getByText(/Computed per sample, as views show them/)).toBeTruthy();
    });
});
