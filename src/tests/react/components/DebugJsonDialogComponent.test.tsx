import { fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import type { ReactNode } from "react";
import { beforeEach, describe, expect, test, vi } from "vitest";
import type BaseChart from "@/charts/BaseChart";
import { browserSettings, isSettingListed, settingSection } from "@/lib/browserSettings";
import { g } from "@/lib/utils";
import ValidationFindingsStore from "@/lib/ValidationFindingsStore";
import DebugJsonDialogComponent from "../../../react/components/DebugJsonDialogComponent";

type MockChartManager = {
    validationFindings?: ValidationFindingsStore;
};

const mocks = vi.hoisted<{
    chartManager: MockChartManager;
    jsonViewSources: unknown[];
    jsonViewCollapsed: unknown[];
}>(() => ({
    chartManager: {},
    jsonViewSources: [],
    jsonViewCollapsed: [],
}));

vi.mock("../../../react/hooks", () => ({
    useChartManager: () => mocks.chartManager,
}));

vi.mock("../../../react/components/CustomTooltip", () => ({
    default: ({ children }: { children: ReactNode }) => <>{children}</>,
}));

vi.mock("react18-json-view", () => ({
    default: ({ src, collapsed }: { src: unknown; collapsed: unknown }) => {
        mocks.jsonViewSources.push(src);
        mocks.jsonViewCollapsed.push(collapsed);
        return <pre data-testid="json-view">{JSON.stringify(src)}</pre>;
    },
}));

/** A section's content, found through its heading's button (a closed section's region has no accessible name). */
function sectionOf(title: string): HTMLElement {
    const controls = screen.getByRole("button", { name: title, hidden: true }).getAttribute("aria-controls");
    const section = controls ? document.getElementById(controls) : null;
    if (!section) throw new Error(`no section '${title}'`);
    return section;
}

function buildStoreWithFindings() {
    const store = new ValidationFindingsStore();
    store.addChartFinding("scatter_plot v2", {
        issues: [
            {
                path: "param.0",
                message: "Expected numeric column",
                code: "invalid_type",
            },
        ],
        rawConfig: {
            type: "scatter_plot",
            param: ["cell_type"],
        },
        details: {
            chartId: "chart-1",
        },
    });
    store.addDatasourceFinding("cells", {
        issues: [
            {
                path: "columns.2.datatype",
                message: "Required",
            },
        ],
        rawConfig: {
            name: "cells",
        },
    });
    return store;
}

describe("DebugJsonDialogComponent", () => {
    beforeEach(() => {
        mocks.jsonViewSources.length = 0;
        mocks.jsonViewCollapsed.length = 0;
        mocks.chartManager.validationFindings = new ValidationFindingsStore();
    });

    test("lists datasource and chart config findings under Data quality, outside the generic JSON view", () => {
        mocks.chartManager.validationFindings = buildStoreWithFindings();

        render(
            <DebugJsonDialogComponent
                json={{
                    chartTypes: [],
                    validationFindings: { old: "payload should not be supplied here" },
                }}
                showValidationSection
            />,
        );

        const dataQuality = sectionOf("Data quality");
        // the datasource's issue is listed under it, once
        const cells = within(dataQuality).getByRole("region", { name: "Datasource cells", hidden: true });
        expect(within(cells).getByText("Required")).toBeTruthy();
        expect(within(cells).getByText("columns.2.datatype")).toBeTruthy();
        expect(screen.getAllByText("Required")).toHaveLength(1);
        // and the chart config finding, with its details
        expect(within(dataQuality).getByText("Charts (1)")).toBeTruthy();
        expect(within(dataQuality).getByText("scatter_plot v2")).toBeTruthy();
        expect(within(dataQuality).getByText("param.0 (invalid_type)")).toBeTruthy();
        expect(within(dataQuality).getByText("Expected numeric column")).toBeTruthy();
        expect(within(dataQuality).getByText("Raw config")).toBeTruthy();
        expect(within(dataQuality).getByText("Details")).toBeTruthy();

        // each top-level key is its own section; the supplied validationFindings payload is omitted
        expect(mocks.jsonViewSources).toContainEqual([]);
        expect(screen.queryByText("validationFindings")).toBeNull();
        expect(JSON.stringify(mocks.jsonViewSources)).not.toContain("payload should not be supplied here");
    });

    test("renders the empty chart config state", () => {
        render(<DebugJsonDialogComponent json={{ chartTypes: [] }} showValidationSection />);

        expect(screen.getByText("No chart config issues recorded.")).toBeTruthy();
    });

    test("clear button clears the chart config findings, not the datasource ones", () => {
        const store = buildStoreWithFindings();
        mocks.chartManager.validationFindings = store;

        render(<DebugJsonDialogComponent json={{ chartTypes: [] }} showValidationSection />);

        fireEvent.click(screen.getByRole("button", { name: "Clear", hidden: true }));

        expect(Object.keys(store.snapshot.charts)).toHaveLength(0);
        expect(Object.keys(store.snapshot.datasources)).toEqual(["cells"]);
    });

    describe("initial layout", () => {
        const expandedOf = (title: string) =>
            screen.getByRole("button", { name: title, hidden: true }).getAttribute("aria-expanded");

        test("opens Preferences when there are no validation issues", () => {
            render(<DebugJsonDialogComponent json={{ chartTypes: [] }} showValidationSection />);

            expect(expandedOf("Preferences")).toBe("true");
            expect(expandedOf("Data")).toBe("false");
            expect(expandedOf("Data quality")).toBe("false");
            expect(expandedOf("Debug and diagnostics")).toBe("false");
        });

        test("opens Data quality instead when there are some, and keeps that after clearing", () => {
            mocks.chartManager.validationFindings = buildStoreWithFindings();
            render(<DebugJsonDialogComponent json={{ chartTypes: [] }} showValidationSection />);

            expect(expandedOf("Preferences")).toBe("false");
            expect(expandedOf("Data")).toBe("true");
            expect(expandedOf("Data quality")).toBe("true");
            expect(expandedOf("Chart configs")).toBe("true");
            expect(expandedOf("Debug and diagnostics")).toBe("false");

            fireEvent.click(screen.getByRole("button", { name: "Clear", hidden: true }));
            expect(expandedOf("Data quality")).toBe("true");
        });

        test("leaves Chart configs closed when only datasources have issues", () => {
            const store = new ValidationFindingsStore();
            store.addDatasourceFinding("cells", { issues: [{ path: "size", message: "Required" }] });
            mocks.chartManager.validationFindings = store;
            render(<DebugJsonDialogComponent json={{ chartTypes: [] }} showValidationSection />);

            expect(expandedOf("Data quality")).toBe("true");
            expect(expandedOf("Datasources")).toBe("true");
            expect(expandedOf("Chart configs")).toBe("false");
        });
    });

    describe("search", () => {
        const json = {
            buildInfo: { version: "1.2.3", commit: "abc" },
            datasources: [{ name: "cells" }],
        };
        const search = (value: string) =>
            fireEvent.change(screen.getByLabelText("Search Settings, Sections and Data"), { target: { value } });

        test("splits json into a section per top-level key", () => {
            render(<DebugJsonDialogComponent json={json} />);

            expect(screen.getByText("buildInfo")).toBeTruthy();
            expect(screen.getByText("datasources")).toBeTruthy();
        });

        test("finds a section by title and a setting by label", async () => {
            render(<DebugJsonDialogComponent json={json} />);

            search("dragging on charts");
            // the search is debounced
            await waitFor(() => expect(screen.queryByText("buildInfo")).toBeNull());
            expect(screen.getByText("Preferences")).toBeTruthy();
            expect(screen.queryByText("Fault Injection")).toBeNull();

            // a technical setting is found under Debug and diagnostics, not Preferences
            search("rendering backend");
            await waitFor(() => expect(screen.queryByText("Preferences")).toBeNull());
            expect(screen.getByText("Debug and diagnostics")).toBeTruthy();
            expect(screen.getByText("Technical settings")).toBeTruthy();
            expect(screen.getAllByText("Default rendering backend").length).toBeGreaterThan(0);

            search("buildinfo");
            await waitFor(() => expect(screen.queryByText("Technical settings")).toBeNull());
            expect(screen.getByText("buildInfo")).toBeTruthy();
            expect(screen.queryByText("datasources")).toBeNull();
            expect(screen.queryByText("Preferences")).toBeNull();
        });

        test("a json view keeps one collapse rule across renders, and opens whole when the search pruned it", async () => {
            const nested = { config: { outer: { inner: { match: "needle" } }, other: { x: [1, 2, 3, 4, 5] } } };
            render(<DebugJsonDialogComponent json={nested} />);

            // the view resets opened nodes when the rule changes, so it must be the same function each render
            const [rule] = mocks.jsonViewCollapsed;
            expect(typeof rule).toBe("function");
            fireEvent.change(screen.getByLabelText("Filter"), { target: { value: "match" } });
            await waitFor(() => expect(mocks.jsonViewCollapsed.at(-1)).toBe(false));
            fireEvent.change(screen.getByLabelText("Filter"), { target: { value: "" } });
            await waitFor(() => expect(typeof mocks.jsonViewCollapsed.at(-1)).toBe("function"));
            expect(mocks.jsonViewCollapsed.at(-1)).toBe(rule);

            // a search that cuts the json down to a deep match opens all of it
            search("needle");
            await waitFor(() =>
                expect(screen.getByTestId("json-view").textContent).toBe(
                    JSON.stringify({ outer: { inner: { match: "needle" } } }),
                ),
            );
            expect(mocks.jsonViewCollapsed.at(-1)).toBe(false);

            // one that names the section keeps it whole, with the usual rule
            search("config");
            await waitFor(() => expect(mocks.jsonViewCollapsed.at(-1)).toBe(rule));
        });

        test("reports when nothing matches", async () => {
            render(<DebugJsonDialogComponent json={json} />);

            search("zzz-no-such-thing");
            expect(await screen.findByText("Nothing matches your search.")).toBeTruthy();
        });

        test("groups nested sections and gives each json its own filter", async () => {
            render(
                <DebugJsonDialogComponent
                    json={{ project: { datasources: [{ name: "cells" }, { name: "genes" }], views: { a: 1 } } }}
                    groupKeys={["project"]}
                />,
            );

            expect(screen.getByText("project")).toBeTruthy();
            expect(screen.getByText("datasources")).toBeTruthy();
            expect(screen.getByText("views")).toBeTruthy();
            expect(screen.getAllByLabelText("Filter")).toHaveLength(2);

            fireEvent.change(screen.getAllByLabelText("Filter")[0], { target: { value: "genes" } });
            // assert on what is rendered now, not on the history of renders
            await waitFor(() => {
                const rendered = screen.getAllByTestId("json-view").map((node) => node.textContent ?? "");
                expect(rendered.filter((text) => text.includes("genes") && !text.includes("cells"))).toHaveLength(1);
            });
        });

        test("shows Preferences first and groups debug content under Debug and diagnostics", () => {
            render(<DebugJsonDialogComponent json={json} showValidationSection />);

            const headings = screen.getAllByRole("heading", { level: 3, hidden: true }).map((h) => h.textContent);
            const top = ["Preferences", "Data", "Debug and diagnostics"];
            expect(headings.filter((h) => top.includes(h ?? ""))).toEqual(top);
            expect(headings[0]).toBe("Preferences");
            expect(within(sectionOf("Data")).getByText("Data quality")).toBeTruthy();
            expect(headings.indexOf("Technical settings")).toBeGreaterThan(headings.indexOf("Debug and diagnostics"));
            expect(headings.indexOf("buildInfo")).toBeGreaterThan(headings.indexOf("Technical settings"));
        });

        test("lists the project's json under Data, beside Data quality", async () => {
            render(
                <DebugJsonDialogComponent
                    json={{ ...json, project: { views: { a: 1 }, state: { b: 2 } } }}
                    groupKeys={["project"]}
                    dataKeys={["project"]}
                    showValidationSection
                />,
            );

            const data = sectionOf("Data");
            expect(within(data).getByText("project")).toBeTruthy();
            expect(within(data).getByText("Data quality")).toBeTruthy();
            expect(within(sectionOf("Debug and diagnostics")).queryByText("project")).toBeNull();
            expect(within(sectionOf("Debug and diagnostics")).getByText("buildInfo")).toBeTruthy();

            // a search for something in the project finds it under Data, and leaves Data quality out
            search("views");
            await waitFor(() => expect(screen.queryByText("Data quality")).toBeNull());
            expect(within(sectionOf("Data")).getByText("views")).toBeTruthy();
            expect(screen.queryByText("state")).toBeNull();
            expect(screen.queryByText("Debug and diagnostics")).toBeNull();
        });

        test("shows a chart's config whole, open, after its status", async () => {
            const config = { id: "c1", type: "SpatialDataChart", param: ["x", "y"], renderStack: [{ id: "a" }] };
            render(
                <DebugJsonDialogComponent
                    json={config}
                    jsonTitle="Chart config"
                    chartPanel={<p>WebGPU device lost</p>}
                />,
            );

            const headings = screen.getAllByRole("heading", { level: 3, hidden: true }).map((h) => h.textContent);
            expect(headings.slice(0, 2)).toEqual(["Chart status", "Chart config"]);
            expect(screen.getByText("WebGPU device lost")).toBeTruthy();
            for (const key of ["General", "param", "renderStack"]) expect(screen.queryByText(key)).toBeNull();
            expect(
                screen.getByRole("button", { name: "Chart config", hidden: true }).getAttribute("aria-expanded"),
            ).toBe("true");
            const rendered = screen.getAllByTestId("json-view").map((node) => node.textContent);
            expect(rendered).toEqual([JSON.stringify(config)]);

            search("renderstack");
            await waitFor(() =>
                expect(screen.getAllByTestId("json-view").map((node) => node.textContent)).toEqual([
                    JSON.stringify({ renderStack: config.renderStack }),
                ]),
            );
        });

        test("a chart's dialog has technical settings, and not the project-wide sections", async () => {
            const chart = {
                dataStore: {},
                getDebugSettings: () => [
                    g({ type: "check", label: "Rendering backend", current_value: false, func: () => {} }),
                ],
            } as unknown as BaseChart<any>;
            render(
                <DebugJsonDialogComponent
                    json={{ id: "c1" }}
                    jsonTitle="Chart config"
                    chartPanel={<p>status</p>}
                    chart={chart}
                    showValidationSection
                />,
            );

            const headings = screen.getAllByRole("heading", { level: 3, hidden: true }).map((h) => h.textContent);
            expect(headings).toEqual(["Chart status", "Technical settings", "Chart config"]);
            expect(screen.getByText("Rendering backend")).toBeTruthy();

            search("rendering");
            await waitFor(() => expect(screen.queryByText("Chart config")).toBeNull());
            expect(screen.getByText("Technical settings")).toBeTruthy();

            search("fault injection");
            expect(await screen.findByText("Nothing matches your search.")).toBeTruthy();
        });

        test("every listed browser setting appears in its section, and unlisted previews don't", () => {
            render(<DebugJsonDialogComponent json={json} showValidationSection />);

            const titles = { preferences: "Preferences", dataQuality: "Data quality", technical: "Technical settings" };
            for (const setting of browserSettings) {
                if (!isSettingListed(setting)) {
                    expect(screen.queryByText(setting.label)).toBeNull();
                    continue;
                }
                expect(
                    within(sectionOf(titles[settingSection(setting)])).getAllByText(setting.label).length,
                ).toBeGreaterThan(0);
            }
        });
    });
});
