import { act, fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import { afterAll, afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import { z } from "zod";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedNodeSpec } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import type { AnyComputedOp } from "@/computed/ops";
import { anchorScreenNodeSpec, anchorScreenOp } from "@/computed/ops/anchorScreen";
import { zonalStatsNodeSpec, zonalStatsOp } from "@/computed/ops/zonalStats";
import { GraphViewPanel } from "@/computed/ui/GraphViewPanel";
import CardHeader from "@/react/chartCard/CardHeader";
import type { CardRuntime } from "@/react/chartCard/types";
import ChartTab from "@/react/inspector/ChartTab";
import DataTab from "@/react/inspector/DataTab";
import type { InspectorRuntime } from "@/react/inspector/types";
import { testOp } from "./testOp";

/**
 * The graph view panel, from the project's `graphView` state: "Show in graph" opens it with an
 * item selected, the inspector shows that item, and its links select the items they name.
 */

const grid = testOp({
    name: "grid",
    version: 2,
    label: "Patch grid",
    describe: "Square patches over cells.",
    category: "Image & grid",
    help: { detail: "Keeps the patches with at least `minCells` cells.", math: "n_{\\text{cells}} \\ge m" },
    inputs: [{ name: "cells", kind: "rows", label: "Cells", describe: "The cells to grid." }],
    params: z.object({ size: z.number().positive(), minCells: z.number().int().default(1) }),
    run: { main: async () => ({ size: 0, columns: {} }) },
});
const stats = testOp({
    name: "stats",
    version: 1,
    params: z.object({ level: z.number().int().default(0), exact: z.boolean().default(true) }),
    run: { main: async () => ({ size: 0, columns: {} }) },
});
const sampled = testOp({
    name: "sampled",
    version: 1,
    perSample: true,
    params: z.object({}),
    run: { main: async (ctx) => ({ size: 1, columns: { id: [ctx.sample ?? ""] } }) },
});

/** An op whose params carry `.meta()`, one of each kind the inspector edits. */
const tune = testOp({
    name: "tune",
    version: 1,
    params: z.object({
        size: z.number().positive().meta({ label: "Patch size", units: "µm", help: "Side of a patch" }),
        stride: z.number().positive().optional().meta({ label: "Stride" }),
        bins: z.number().int().positive().default(1024).meta({ label: "Bins" }),
        mode: z.enum(["fast", "exact"]).default("fast"),
        exact: z.boolean().default(true),
        stats: z
            .array(z.enum(["median", "iqr", "mean"]))
            .min(1)
            .default(["median"]),
        regionKey: z
            .string()
            .default("patch_id")
            .meta({ tags: ["wiring"] }),
    }),
    run: { main: async () => ({ size: 0, columns: {} }) },
});
const ops = new Map<string, AnyComputedOp>(
    [grid, stats, sampled, tune, zonalStatsOp, anchorScreenOp].map((op) => [op.name, op]),
);

const sampledNode = (only?: string[]): ComputedNodeSpec => ({
    id: "sampled_1",
    op: "sampled",
    opVersion: 1,
    inputs: {},
    params: {},
    partition: { kind: "samples", datasource: "cells", ...(only ? { only } : {}) },
    output: { kind: "datasource", name: "per_sample", key: "id", columns: [{ field: "id", datatype: "unique" }] },
});

const gridNode = (
    params: Record<string, unknown> = { size: 300 },
    id = "patches_1",
    table = "patches",
): ComputedNodeSpec => ({
    id,
    op: "grid",
    opVersion: 2,
    inputs: { cells: { kind: "rows", datasource: "cells", rows: "all" } },
    params,
    output: {
        kind: "datasource",
        name: table,
        key: "patch_id",
        columns: [{ field: "patch_id", datatype: "unique" }],
    },
});
const statsNode: ComputedNodeSpec = {
    id: "stats_1",
    op: "stats",
    opVersion: 1,
    inputs: { regions: { kind: "node", node: "patches_1" }, imc: { kind: "image", region: "r1", element: "imc" } },
    params: {},
    output: {
        kind: "datasource",
        name: "patches",
        key: "patch_id",
        columns: [{ field: "imc_cu_median", datatype: "double" }],
    },
};

const host: DerivedDataSourceHost = {
    derivedDataStore: () => undefined,
    addDerivedDataSource: () => {},
    replaceDataStore: async () => {},
    removeDerivedDataSource: () => {},
};
/** The image sources the inspector's pickers opened, with the partition's datasource for a sample's image. */
const imageSources: { region: string; element: string; datasource?: string }[] = [];
const notUsed = (): never => {
    throw new Error("not used");
};
const env: InputEnv = {
    dataStore: notUsed,
    domainEnv: notUsed,
    loadColumn: notUsed,
    resolveFrame: notUsed,
    // what the image pickers read of an image source: its channel labels and levels
    image: (ref, datasource) => {
        imageSources.push({ ...ref, ...(datasource ? { datasource } : {}) });
        return {
            key: `image:${ref.element}`,
            load: async () => ({
                element: ref.element,
                elementKind: "images",
                channels: ["CD3", "CD8", "Ki-67"],
                levelCount: 3,
                planes: {},
                toAnalysis: [],
                unit: "µm",
                space: "store/global",
                channel: notUsed,
            }),
        };
    },
};

// React Flow measures its viewport and nodes; jsdom has none of these (as React Flow's testing guide sets up)
beforeAll(() => {
    vi.stubGlobal(
        "ResizeObserver",
        class {
            observe() {}
            unobserve() {}
            disconnect() {}
        },
    );
    vi.stubGlobal(
        "DOMMatrixReadOnly",
        class {
            m22: number;
            constructor(transform?: string) {
                const scale = transform?.match(/scale\(([1-9.])\)/)?.[1];
                this.m22 = scale === undefined ? 1 : +scale;
            }
        },
    );
});
afterAll(() => vi.unstubAllGlobals());

let project: ProjectComputed | undefined;
afterEach(() => project?.dispose());

function projectOf(graph: unknown) {
    const runtime = new ComputedGraphRuntime(env, (id) => ops.get(id));
    runtime.load(graph);
    project = new ProjectComputed(runtime, host);
    return project;
}

function setup(graph: unknown) {
    const p = projectOf(graph);
    render(<GraphViewPanel project={p} />);
    return p;
}

const graphOf = (...nodes: ComputedNodeSpec[]) => ({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes });
const inspector = () => screen.getByRole("complementary", { name: "Inspector" });
/** Choose a tab of the node inspector. */
const openTab = (name: string) => fireEvent.click(within(inspector()).getByRole("tab", { name }));
const board = () => screen.getByTestId("graph-view-board");
const chainPicker = () => {
    const picker = screen.getByRole("combobox", { name: "Chain" });
    if (!(picker instanceof HTMLSelectElement)) throw new Error("the chain picker isn't a select");
    return picker;
};

describe("GraphViewPanel", () => {
    test("Show in graph opens the panel on a node, and the inspector shows its op, inputs and params", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        expect(screen.queryByRole("region", { name: "Computed graph" })).toBeNull();
        act(() => p.graphView.show({ node: "stats_1" }));
        expect(screen.getByRole("region", { name: "Computed graph" })).toBeTruthy();
        const panel = within(inspector());
        expect(panel.getByRole("heading", { name: "stats_1" })).toBeTruthy();
        expect(panel.getByText("level")).toBeTruthy();
        expect(panel.getByText(/not pulled/i)).toBeTruthy();
        openTab("Inputs");
        expect(panel.getByText("regions")).toBeTruthy();
        expect(panel.getByRole("button", { name: "patches_1" })).toBeTruthy();
        // the image source the `imc` input reads
        expect(panel.getByRole("button", { name: "imc" })).toBeTruthy();
        openTab("About");
        expect(panel.getByText("stats v1")).toBeTruthy();
    });

    test("a node's card shows its op's label and category", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "patches_1" }));
        const card = within(board()).getByText("patches_1").closest(".gv-card");
        if (!(card instanceof HTMLElement)) throw new Error("no card");
        expect(within(card).getByText("Patch grid v2")).toBeTruthy();
        expect(within(card).getByText("Image & grid")).toBeTruthy();
    });

    test("the inspector's header shows the op's label and category; About, its op and version, description, and help folded", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "patches_1" }));
        const panel = within(inspector());
        expect(panel.getByText("Patch grid")).toBeTruthy();
        expect(panel.getByText("Image & grid")).toBeTruthy();
        expect(panel.queryByText("grid v2")).toBeNull();
        openTab("About");
        expect(panel.getByText("grid v2")).toBeTruthy();
        expect(panel.getByText("Square patches over cells.")).toBeTruthy();
        const help = panel.getByText("Help").closest("details");
        expect(help?.open).toBe(false);
        expect(within(help ?? document.body).getByText("minCells").tagName).toBe("CODE");
    });

    test("selecting another node folds its Help again, with its maths unmounted until opened", async () => {
        const p = setup(graphOf(gridNode(), gridNode({ size: 100 }, "patches_2", "patches_2")));
        act(() => p.graphView.show({ node: "patches_1" }));
        openTab("About");
        const summary = () => within(inspector()).getByText("Help");
        act(() => fireEvent.click(summary()));
        await waitFor(() => expect(inspector().querySelector(".gv-math")).not.toBeNull());
        act(() => fireEvent.click(summary()));
        await waitFor(() => expect(summary().closest("details")?.open).toBe(false));
        act(() => p.graphView.show({ node: "patches_2" }));
        expect(summary().closest("details")?.open).toBe(false);
        expect(inspector().querySelector(".gv-math")).toBeNull();
    });

    test("help written as maths waits for Help to open, then shows its LaTeX source and the rendered maths", async () => {
        const p = setup(graphOf(gridNode()));
        act(() => p.graphView.show({ node: "patches_1" }));
        openTab("About");
        // folded, nothing of the maths is mounted, so KaTeX isn't loaded yet
        expect(inspector().querySelector(".gv-math")).toBeNull();
        const summary = within(inspector()).getByText("Help");
        act(() => fireEvent.click(summary));
        await waitFor(() => expect(within(inspector()).getByText("n_{\\text{cells}} \\ge m")).toBeTruthy());
        await waitFor(() => expect(inspector().querySelector(".katex")).not.toBeNull());
        // the source is gone, but for KaTeX's own MathML annotation of it
        expect(within(inspector()).queryByText("n_{\\text{cells}} \\ge m", { selector: "code" })).toBeNull();
    });

    test("an input row shows the label and description of the port its op declares", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "patches_1" }));
        openTab("Inputs");
        expect(within(inspector()).getByText("Cells")).toBeTruthy();
        expect(within(inspector()).getByText("The cells to grid.")).toBeTruthy();
    });

    test("a node whose op this MDV doesn't have is filed under Other", () => {
        const p = setup(graphOf({ ...gridNode(), op: "fromTheFuture" }));
        act(() => p.graphView.show({ node: "patches_1" }));
        expect(within(inspector()).getByText("Other")).toBeTruthy();
        expect(within(inspector()).getByText(/can't run/i)).toBeTruthy();
    });

    test("the launcher opens the panel", () => {
        setup(graphOf(gridNode()));
        fireEvent.click(screen.getByRole("button", { name: "Computed graph" }));
        expect(screen.getByRole("region", { name: "Computed graph" })).toBeTruthy();
    });

    test("an input's link in the inspector selects the node it comes from", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "stats_1" }));
        openTab("Inputs");
        fireEvent.click(within(inspector()).getByRole("button", { name: "patches_1" }));
        expect(within(inspector()).getByRole("heading", { name: "patches_1" })).toBeTruthy();
        expect(within(inspector()).getByText("Patch grid")).toBeTruthy();
    });

    test("a node that can't run says why", () => {
        const p = setup(graphOf(gridNode({ size: -1 })));
        act(() => p.graphView.show({ node: "patches_1" }));
        expect(within(inspector()).getByText(/can't run/i)).toBeTruthy();
        expect(within(inspector()).getByText(/size:/)).toBeTruthy();
    });

    test("a stored value the schema refuses is shown as stored, not read as the schema's kind", () => {
        const p = setup(graphOf(gridNode(), { ...statsNode, params: { exact: "false" } }));
        act(() => p.graphView.show({ node: "stats_1" }));
        const panel = within(inspector());
        expect(panel.getByText(/exact:/)).toBeTruthy();
        expect(panel.getByText("false")).toBeTruthy();
        expect(panel.queryByText("yes")).toBeNull();
    });

    test("Show in graph on a table shows its key and which node makes each column", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ table: "patches" }));
        const panel = within(inspector());
        expect(panel.getByRole("heading", { name: "patches" })).toBeTruthy();
        expect(panel.getByText("imc_cu_median")).toBeTruthy();
        expect(panel.getByRole("button", { name: "stats_1" })).toBeTruthy();
    });

    test("a graph that couldn't be loaded is reported in the panel", () => {
        const p = setup({ schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION + 1, nodes: [] });
        act(() => p.graphView.setOpen(true));
        expect(screen.getByRole("alert").textContent).toMatch(/newer MDV/);
    });

    test("Show in graph draws only the chain of the item it shows", () => {
        const p = setup(graphOf(gridNode(), statsNode, gridNode({ size: 100 }, "patches_2", "other")));
        act(() => p.graphView.show({ node: "stats_1" }));
        expect(within(board()).getByText("stats_1")).toBeTruthy();
        expect(within(board()).queryByText("patches_2")).toBeNull();
        expect(chainPicker().selectedOptions[0].textContent).toBe("patches");
    });

    test("each card is a button that shows its item in the inspector", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "stats_1" }));
        // jsdom measures nothing, so React Flow keeps the cards hidden: found by text, not role
        const card = within(board()).getByText("patches_1").closest("button");
        if (!card) throw new Error("the card isn't a button");
        fireEvent.click(card);
        expect(within(inspector()).getByRole("heading", { name: "patches_1" })).toBeTruthy();
    });

    test("a card takes the pointer: React Flow doesn't turn its pointer events off", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "stats_1" }));
        const card = within(board()).getByText("patches_1").closest("button");
        if (!card) throw new Error("the card isn't a button");
        // a browser hands the click to whatever is under a box whose pointer-events resolve to none,
        // and fireEvent doesn't check: the nearest inline value up the tree is the one that counts
        let at: HTMLElement | null = card;
        while (at && !at.style.pointerEvents) at = at.parentElement;
        expect(at?.style.pointerEvents).not.toBe("none");
    });

    test("a chain picked and then removed falls back to one still there, not all of them", () => {
        const p = setup(graphOf(gridNode(), statsNode, gridNode({ size: 100 }, "patches_2", "other")));
        act(() => p.graphView.show({ node: "stats_1" }));
        fireEvent.change(chainPicker(), { target: { value: "chain:patches_2" } });
        act(() => p.runtime.removeNode("patches_2"));
        expect(chainPicker().value).toBe("chain:patches_1");
        expect(within(board()).getByText("stats_1")).toBeTruthy();
    });

    test("the chain picker draws another chain, or all of them", () => {
        const p = setup(graphOf(gridNode(), statsNode, gridNode({ size: 100 }, "patches_2", "other")));
        act(() => p.graphView.show({ node: "stats_1" }));
        fireEvent.change(chainPicker(), { target: { value: "chain:patches_2" } });
        expect(within(board()).getByText("patches_2")).toBeTruthy();
        expect(within(board()).queryByText("stats_1")).toBeNull();
        fireEvent.change(chainPicker(), { target: { value: "all" } });
        expect(within(board()).getByText("stats_1")).toBeTruthy();
        expect(within(board()).getByText("patches_2")).toBeTruthy();
    });

    test("a node run per sample says so on its card, and the inspector lists each sample pulled", async () => {
        const p = setup(graphOf(sampledNode()));
        act(() => p.graphView.show({ node: "sampled_1" }));
        const card = within(board());
        expect(card.getByText("sampled v1 · per sample of cells")).toBeTruthy();
        expect(card.getByText("Not pulled")).toBeTruthy();
        openTab("Samples");
        expect(within(inspector()).getByText(/Runs once per sample of cells/)).toBeTruthy();
        let release = () => {};
        await act(async () => {
            release = p.runtime.observe("sampled_1", "A");
            await new Promise((r) => setTimeout(r, 0));
        });
        expect(card.getByText("Done · 1 sample")).toBeTruthy();
        const samples = within(within(inspector()).getByRole("list", { name: "Samples" }));
        expect(samples.getByText("A")).toBeTruthy();
        expect(samples.getByText("Done.")).toBeTruthy();
        act(() => release());
        expect(card.getByText("Not pulled · 1 sample kept")).toBeTruthy();
    });

    test("a node run over some samples names them on its card", () => {
        const p = setup(graphOf(sampledNode(["Leap034"])));
        act(() => p.graphView.show({ node: "sampled_1" }));
        expect(within(board()).getByText("sampled v1 · only Leap034")).toBeTruthy();
        openTab("Samples");
        expect(within(inspector()).getByText(/only Leap034/)).toBeTruthy();
    });

    test("an image read with no region is drawn as each sample's own", () => {
        const p = setup(graphOf({ ...sampledNode(), inputs: { imc: { kind: "image", element: "imc" } } }));
        act(() => p.graphView.show({ node: "sampled_1" }));
        expect(within(board()).getByText("image, each sample's")).toBeTruthy();
        openTab("Inputs");
        expect(within(inspector()).getByText(/image imc, each sample's/)).toBeTruthy();
    });

    test("a node opens on its params, with its inputs and its op's description behind tabs", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "stats_1" }));
        const panel = within(inspector());
        expect(panel.getByRole("tab", { name: "Params" }).getAttribute("aria-selected")).toBe("true");
        expect(within(panel.getByRole("tabpanel")).getByText("level")).toBeTruthy();
        expect(panel.queryByRole("button", { name: "patches_1" })).toBeNull();
        fireEvent.click(panel.getByRole("tab", { name: "Inputs" }));
        expect(within(panel.getByRole("tabpanel")).getByRole("button", { name: "patches_1" })).toBeTruthy();
        expect(panel.queryByText("level")).toBeNull();
        // the title and state stay above the tabs
        expect(panel.getByRole("heading", { name: "stats_1" })).toBeTruthy();
        expect(panel.getByText(/not pulled/i)).toBeTruthy();
    });

    test("the tab chosen stays as another node is selected", () => {
        const p = setup(graphOf(gridNode(), statsNode));
        act(() => p.graphView.show({ node: "stats_1" }));
        fireEvent.click(within(inspector()).getByRole("tab", { name: "About" }));
        act(() => p.graphView.show({ node: "patches_1" }));
        const panel = within(inspector());
        expect(panel.getByRole("tab", { name: "About" }).getAttribute("aria-selected")).toBe("true");
        expect(within(panel.getByRole("tabpanel")).getByText("Square patches over cells.")).toBeTruthy();
    });

    test("only a node run per sample has a Samples tab; on another node, that choice falls back to Params", () => {
        const p = setup(graphOf(sampledNode(), gridNode()));
        act(() => p.graphView.show({ node: "sampled_1" }));
        fireEvent.click(within(inspector()).getByRole("tab", { name: "Samples" }));
        act(() => p.graphView.show({ node: "patches_1" }));
        const panel = within(inspector());
        expect(panel.queryByRole("tab", { name: "Samples" })).toBeNull();
        expect(panel.getByRole("tab", { name: "Params" }).getAttribute("aria-selected")).toBe("true");
    });
});

describe("Show in graph where a derived table is used, in the workspace's inspector", () => {
    const inspectorRuntime = (computed: ProjectComputed): InspectorRuntime => ({
        settingsPanel: () => null,
        chartPanels: () => [],
        columns: () => [],
        resetFilters: () => {},
        computed,
    });
    const source = (name: string) => ({ name, label: name, columnCount: 1, computed: true, filtered: 1, total: 1 });
    const chartOn = (dataSource: string) => ({
        id: "c1",
        title: "Patches",
        type: "table",
        dataSource,
        description: "",
        filtering: false,
    });

    test("a derived table's card in the Data tab shows it in the graph; a stored table's has no button", () => {
        const p = projectOf(graphOf(gridNode(), statsNode));
        render(
            <DataTab dataSources={[source("cells"), source("patches")]} charts={[]} runtime={inspectorRuntime(p)} />,
        );
        expect(screen.queryByRole("button", { name: "Show cells in the computed graph" })).toBeNull();
        fireEvent.click(screen.getByRole("button", { name: "Show patches in the computed graph" }));
        expect(p.graphView.open).toBe(true);
        expect(p.graphView.selected).toBe("table:patches");
    });

    test("a chart on a derived table shows its table in the graph from the chart's inspector", () => {
        const p = projectOf(graphOf(gridNode(), statsNode));
        const { rerender } = render(<ChartTab chart={chartOn("cells")} runtime={inspectorRuntime(p)} />);
        expect(screen.queryByRole("button", { name: /in the computed graph/ })).toBeNull();
        rerender(<ChartTab chart={chartOn("patches")} runtime={inspectorRuntime(p)} />);
        fireEvent.click(screen.getByRole("button", { name: "Show patches in the computed graph" }));
        expect(p.graphView.selected).toBe("table:patches");
    });
});

describe("Show in graph from the header of a chart on a derived table, in the workspace", () => {
    const cardRuntime = (computed: ProjectComputed): CardRuntime => ({
        chartActions: () => [],
        clearFilter: () => {},
        duplicateChart: async () => true,
        deleteChart: () => {},
        hostChart: () => ({ notifySizeSettled: () => {}, release: () => {} }),
        watchChart: () => () => {},
        computed,
    });
    const header = (computed: ProjectComputed, dataSource: string) => (
        <CardHeader
            chart={{ id: "c1", title: "Patches", type: "table", dataSource, description: "", filtering: false }}
            runtime={cardRuntime(computed)}
            locked={false}
            fullscreen={false}
            onToggleFullscreen={() => {}}
            onOpenSettings={() => {}}
            onHide={() => {}}
        />
    );

    test("the data source's name is a link to the graph for a derived table, and plain text otherwise", () => {
        const p = projectOf(graphOf(gridNode(), statsNode));
        const { rerender } = render(header(p, "cells"));
        expect(screen.getByText("cells").closest("button")).toBeNull();
        rerender(header(p, "patches"));
        fireEvent.click(screen.getByRole("button", { name: "Show patches in the computed graph" }));
        expect(p.graphView.open).toBe(true);
        expect(p.graphView.selected).toBe("table:patches");
    });

    test("the chart's menu shows its derived table in the graph", () => {
        const p = projectOf(graphOf(gridNode(), statsNode));
        const { rerender } = render(header(p, "cells"));
        fireEvent.click(screen.getByRole("button", { name: "More actions for Patches" }));
        expect(screen.queryByRole("menuitem", { name: "Show in computed graph" })).toBeNull();
        fireEvent.keyDown(screen.getByRole("menu"), { key: "Escape" });
        rerender(header(p, "patches"));
        fireEvent.click(screen.getByRole("button", { name: "More actions for Patches" }));
        fireEvent.click(screen.getByRole("menuitem", { name: "Show in computed graph" }));
        expect(p.graphView.selected).toBe("table:patches");
    });
});

describe("Editing a node's params in the inspector", () => {
    const tuneNode = (params: Record<string, unknown> = { size: 300 }, opVersion = 1): ComputedNodeSpec => ({
        ...gridNode(params, "tune_1", "tuned"),
        op: "tune",
        opVersion,
    });
    const paramsOf = (p: ProjectComputed, id: string) => p.runtime.spec(id)?.params;
    const params = () => within(within(inspector()).getByRole("tabpanel"));

    test("a typed number applies on Enter, labelled and with units from its .meta()", () => {
        const p = setup(graphOf(tuneNode()));
        act(() => p.graphView.show({ node: "tune_1" }));
        const size = params().getByRole("spinbutton", { name: "Patch size" });
        expect(params().getByText("µm")).toBeTruthy();
        expect(params().getByText("Side of a patch")).toBeTruthy();
        fireEvent.change(size, { target: { value: "250" } });
        expect(paramsOf(p, "tune_1")?.size).toBe(300);
        fireEvent.keyDown(size, { key: "Enter" });
        expect(paramsOf(p, "tune_1")?.size).toBe(250);
        fireEvent.change(size, { target: { value: "200" } });
        fireEvent.blur(size);
        expect(paramsOf(p, "tune_1")?.size).toBe(200);
    });

    test("an optional number emptied is left out again; a required one emptied is refused", () => {
        const p = setup(graphOf(tuneNode({ size: 300, stride: 100 })));
        act(() => p.graphView.show({ node: "tune_1" }));
        const stride = params().getByRole("spinbutton", { name: "Stride" });
        fireEvent.change(stride, { target: { value: "" } });
        fireEvent.blur(stride);
        expect(paramsOf(p, "tune_1")).not.toHaveProperty("stride");
        const size = params().getByRole("spinbutton", { name: "Patch size" });
        fireEvent.change(size, { target: { value: "" } });
        fireEvent.blur(size);
        expect(paramsOf(p, "tune_1")?.size).toBe(300);
        expect(params().getByRole("alert").textContent).toMatch(/enter a number/);
    });

    test("a number emptied when it holds its default is left out and shows the default again", () => {
        const p = setup(graphOf(tuneNode({ size: 300, bins: 1024 })));
        act(() => p.graphView.show({ node: "tune_1" }));
        const bins = params().getByRole("spinbutton", { name: "Bins" });
        fireEvent.change(bins, { target: { value: "" } });
        fireEvent.blur(bins);
        expect(paramsOf(p, "tune_1")).not.toHaveProperty("bins");
        expect(bins instanceof HTMLInputElement && bins.value).toBe("1024");
    });

    test("booleans, enums and lists of enum options apply at once", () => {
        const p = setup(graphOf(tuneNode()));
        act(() => p.graphView.show({ node: "tune_1" }));
        fireEvent.click(params().getByRole("checkbox", { name: "exact" }));
        expect(paramsOf(p, "tune_1")?.exact).toBe(false);
        fireEvent.change(params().getByRole("combobox", { name: "mode" }), { target: { value: "exact" } });
        expect(paramsOf(p, "tune_1")?.mode).toBe("exact");
        fireEvent.click(params().getByRole("checkbox", { name: "iqr" }));
        expect(paramsOf(p, "tune_1")?.stats).toEqual(["median", "iqr"]);
    });

    test("a refused edit leaves the node as it was and says why beside the field", () => {
        const p = setup(graphOf(tuneNode()));
        act(() => p.graphView.show({ node: "tune_1" }));
        const size = params().getByRole("spinbutton", { name: "Patch size" });
        fireEvent.change(size, { target: { value: "-5" } });
        fireEvent.keyDown(size, { key: "Enter" });
        expect(paramsOf(p, "tune_1")?.size).toBe(300);
        expect(params().getByRole("alert").textContent).toMatch(/size/);
        // put back as it was, the field says nothing more
        fireEvent.change(size, { target: { value: "300" } });
        fireEvent.blur(size);
        expect(params().queryByRole("alert")).toBeNull();
        // the last stat can't be unticked: the schema wants one
        fireEvent.click(params().getByRole("checkbox", { name: "median" }));
        expect(paramsOf(p, "tune_1")?.stats).toBeUndefined();
    });

    test("fields tagged wiring are shown, not edited; a node saved by an older op version is read-only", () => {
        const p = setup(
            graphOf(tuneNode(), { ...tuneNode(), id: "old_1", opVersion: 0, output: { kind: "value", type: "n" } }),
        );
        act(() => p.graphView.show({ node: "tune_1" }));
        expect(params().getByText("regionKey")).toBeTruthy();
        expect(params().queryByRole("textbox", { name: "regionKey" })).toBeNull();
        act(() => p.graphView.show({ node: "old_1" }));
        expect(params().queryByRole("spinbutton")).toBeNull();
    });

    const zonalOptions = {
        id: "zonal_1",
        regionsNode: "patches_1",
        table: "patches",
        key: "patch_id",
        image: { region: "r1", element: "imc" },
        channels: ["CD3", "CD8"],
        stats: ["median" as const],
    };
    const zonalNode = zonalStatsNodeSpec(zonalOptions);

    const samples = { kind: "samples" as const, datasource: "cells" };
    /** Statistics over a grid run per sample, reading each sample's own image (a ref with no region). */
    const perSample = (only?: string[]) => [
        { ...gridNode(), partition: samples },
        {
            ...zonalStatsNodeSpec({ ...zonalOptions, image: { element: "imc" } }),
            partition: { ...samples, ...(only ? { only } : {}) },
        },
    ];

    test("an image read per sample lists its channels from the sample the node covers", async () => {
        imageSources.length = 0;
        const p = setup(graphOf(...perSample(["r2"])));
        act(() => p.graphView.show({ node: "zonal_1" }));
        await waitFor(
            () => expect(params().getByRole("combobox", { name: "Channels" }).getAttribute("aria-disabled")).toBeNull(),
            { timeout: 3000 },
        );
        expect(imageSources).toContainEqual({ region: "r2", element: "imc", datasource: "cells" });
    });

    test("an image read per sample, with no sample computed yet, shows the channels it reads and says why it can't list more", async () => {
        const p = setup(graphOf(...perSample()));
        act(() => p.graphView.show({ node: "zonal_1" }));
        expect(await params().findByText(/read per sample/)).toBeTruthy();
        expect(params().getByRole("combobox", { name: "Channels" }).getAttribute("aria-disabled")).toBe("true");
        expect(params().getByRole("combobox", { name: "Channels" }).textContent).toMatch(/CD3/);
    });

    test("zonal statistics' channels are picked by OME label, and its table gains their columns", async () => {
        const p = setup(graphOf(gridNode(), zonalNode));
        act(() => p.graphView.show({ node: "zonal_1" }));
        // the picker opens once the image's channel labels have loaded
        const channels = await waitFor(
            () => {
                const c = params().getByRole("combobox", { name: "Channels" });
                expect(c.getAttribute("aria-disabled")).toBeNull();
                return c;
            },
            { timeout: 3000 },
        );
        fireEvent.mouseDown(channels);
        fireEvent.click(await screen.findByRole("option", { name: "Ki-67" }));
        // the menu stays open for more ticks until it's closed
        fireEvent.keyDown(screen.getByRole("listbox"), { key: "Escape" });
        expect(p.runtime.derived.get("patches")?.columns.map((c) => c.field)).toContain("imc_ki_67_median");
        fireEvent.click(params().getByRole("checkbox", { name: /acquired/ }));
        expect(paramsOf(p, "zonal_1")?.images).toMatchObject({
            imc: { channels: ["CD3", "CD8", "Ki-67"], acquiredArea: false },
        });
    });

    test("zonal statistics' resolution is picked from the image's levels", async () => {
        const p = setup(graphOf(gridNode(), zonalNode));
        act(() => p.graphView.show({ node: "zonal_1" }));
        fireEvent.mouseDown(await params().findByRole("combobox", { name: "Resolution" }));
        // the levels come from the image, once it has loaded
        fireEvent.click(await screen.findByRole("option", { name: /Pyramid level 2/ }, { timeout: 5000 }));
        expect(paramsOf(p, "zonal_1")?.level).toBe(2);
        expect(screen.queryByRole("option", { name: /Pyramid level 3/ })).toBeNull();
    });

    /** A screen over a zonal node of three channels and two statistics. */
    function screenSetup(features: string[]) {
        const zonal = zonalStatsNodeSpec({
            id: "zonal_2",
            regionsNode: "patches_1",
            table: "patches",
            key: "patch_id",
            image: { region: "r1", element: "imc" },
            channels: ["CD3", "CD8", "Ki-67"],
            stats: ["median", "iqr"],
        });
        const screenNode = anchorScreenNodeSpec({
            id: "screen_1",
            table: "patches",
            key: "patch_id",
            tableNode: "zonal_2",
            name: "patches_screen",
            anchor: { node: "zonal_2", field: "imc_cd3_median" },
            features,
            filtered: false,
            permutations: 9,
        });
        const p = setup(graphOf(gridNode(), zonal, screenNode));
        act(() => p.graphView.show({ node: "screen_1" }));
        const group = (name: string) => within(params().getByRole("group", { name }));
        return { p, group };
    }

    test("an anchor screen's features are picked by statistic, for every channel picked", () => {
        const { p, group } = screenSetup(["imc_cd8_median", "imc_ki_67_median"]);
        const stats = group("Features: statistics");
        const channels = group("Features: channels");
        expect(stats.getByRole("checkbox", { name: "median" })).toHaveProperty("checked", true);
        expect(stats.getByRole("checkbox", { name: "iqr" })).toHaveProperty("checked", false);
        expect(channels.getByRole("checkbox", { name: "imc_cd3" })).toHaveProperty("checked", false);
        expect(channels.getByRole("checkbox", { name: "imc_ki_67" })).toHaveProperty("checked", true);
        fireEvent.click(stats.getByRole("checkbox", { name: "iqr" }));
        expect(paramsOf(p, "screen_1")?.features).toEqual([
            "imc_cd8_median",
            "imc_cd8_iqr",
            "imc_ki_67_median",
            "imc_ki_67_iqr",
        ]);
        fireEvent.click(channels.getByRole("checkbox", { name: "imc_ki_67" }));
        expect(paramsOf(p, "screen_1")?.features).toEqual(["imc_cd8_median", "imc_cd8_iqr"]);
    });

    test("a statistic only some channels' features have shows as partly picked, and picking it fills it in", () => {
        const { p, group } = screenSetup(["imc_cd8_median", "imc_cd8_iqr", "imc_ki_67_median"]);
        const iqr = group("Features: statistics").getByRole("checkbox", { name: "iqr" });
        expect(iqr).toHaveProperty("indeterminate", true);
        fireEvent.click(iqr);
        expect(paramsOf(p, "screen_1")?.features).toEqual([
            "imc_cd8_median",
            "imc_cd8_iqr",
            "imc_ki_67_median",
            "imc_ki_67_iqr",
        ]);
    });

    test("the anchor's own column isn't offered, so every other median reads as all medians", () => {
        const { group } = screenSetup(["imc_cd8_median", "imc_ki_67_median"]);
        expect(group("Features: statistics").getByRole("checkbox", { name: "median" })).toHaveProperty(
            "indeterminate",
            false,
        );
        expect(group("Features: each column").queryByRole("checkbox", { name: "imc_cd3_median" })).toBeNull();
        expect(group("Features: each column").getByRole("checkbox", { name: "imc_cd3_iqr" })).toBeTruthy();
    });

    test("single columns can still be picked one by one", () => {
        const { p, group } = screenSetup(["imc_cd8_median"]);
        fireEvent.click(group("Features: each column").getByRole("checkbox", { name: "imc_ki_67_iqr" }));
        expect(paramsOf(p, "screen_1")?.features).toEqual(["imc_cd8_median", "imc_ki_67_iqr"]);
    });
});
