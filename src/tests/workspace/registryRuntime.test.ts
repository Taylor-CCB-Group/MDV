import { observable, runInAction } from "mobx";
import { afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import { z } from "zod";
import BaseChart, { type BaseConfig } from "@/charts/BaseChart";
import type { ChartHost } from "@/charts/chartHost";
import type { DataSource } from "@/charts/charts";
import { chartManagerProjectData } from "@/charts/projectData";
import { type WorkspaceLayout, WorkspaceViewSchema } from "@/charts/schemas/WorkspaceViewSchema";
import { COMPUTED_GRAPH_SCHEMA_VERSION, type ComputedGraph, type ComputedNodeSpec } from "@/computed/computedSpec";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import type { DerivedTable } from "@/computed/derivedTable";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import { getOp } from "@/computed/opRegistry";
import type { AnyComputedOp } from "@/computed/ops";
import type DataStore from "@/datastore/DataStore";
import type { ColumnProgressState } from "@/react/workspace/runtime/columnProgress";
import { type PaneView, parsePaneView, savedSize, savedTitle } from "@/react/workspace/runtime/paneView";
import {
    CONVERTED_NOTICE,
    FAILED_COPY,
    IMAGE_TIMEOUT_MS,
    RegistryRuntime,
    type RegistryRuntimeHost,
} from "@/react/workspace/runtime/RegistryRuntime";
import type { WorkspaceViewStore } from "@/react/workspace/runtime/viewStore";
import { readWorkspaceView } from "@/react/workspace/runtime/workspaceView";
import type { RuntimeEvent, ViewSnapshot } from "@/react/workspace/types";
import { testOp } from "../computed/testOp";
import { createStore, stubWorker } from "../datastore/dimensionHarness";

/** Each built test chart by id, the ids told of a theme change, and a menu with a conversion in it. */
class TestChart extends BaseChart<BaseConfig> {
    static built = new Map<string, TestChart>();
    static themed: string[] = [];
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        TestChart.built.set(config.id, this);
    }
    themeChanged() {
        TestChart.themed.push(this.config.id);
    }
    getContextMenu() {
        return [
            { text: "convert to Newer chart", icon: "", func: () => {} },
            { text: "other thing", icon: "", func: () => {} },
        ];
    }
}

/** Fails to build the first time, as a chart can whose data is not there yet, and builds once retried. */
class FlakyChart extends TestChart {
    static fails = 1;
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        if (FlakyChart.fails-- > 0) throw new Error("not yet");
    }
}

/** As the old row charts are: it redraws as it resizes, and throws if asked to before it has data. */
class UnreadyChart extends BaseChart<BaseConfig> {
    static built: UnreadyChart[] = [];
    resized = 0;
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        UnreadyChart.built.push(this);
    }
    setSize(x?: number, y?: number) {
        super.setSize(x, y);
        this.resized++;
        throw new Error("no data to draw yet");
    }
}

class FailingChart extends BaseChart<BaseConfig> {
    constructor(dataStore: DataStore, div: HTMLDivElement, config: BaseConfig) {
        super(dataStore, div, config);
        throw new Error("cannot draw");
    }
}

beforeAll(() => {
    BaseChart.types.runtime_test_chart = { class: TestChart, name: "Test chart" };
    BaseChart.types.runtime_failing_chart = { class: FailingChart, name: "Failing chart" };
    BaseChart.types.runtime_unready_chart = { class: UnreadyChart, name: "Unready chart" };
    BaseChart.types.runtime_flaky_chart = { class: FlakyChart, name: "Flaky chart" };
});

const notUsed = () => {
    throw new Error("not used");
};
const env: InputEnv = { dataStore: notUsed, domainEnv: notUsed, loadColumn: notUsed, resolveFrame: notUsed };

let computed: ProjectComputed | undefined;
afterEach(() => {
    TestChart.built.clear();
    TestChart.themed.length = 0;
    FlakyChart.fails = 1;
    computed?.dispose();
    computed = undefined;
    document.body.replaceChildren();
});

/** A computed table of three rows, made from nothing: a layer a chart can draw, and a copy fork. */
const rowsOp = testOp({
    name: "runtime_test_rows",
    version: 1,
    params: z.object({}),
    run: {
        main: async (): Promise<DerivedTable> => ({
            size: 3,
            columns: { id: ["r0", "r1", "r2"], v: Float32Array.from([0, 1, 2]) },
        }),
    },
});

const rowsNode = (): ComputedNodeSpec => ({
    id: "make_rows",
    op: rowsOp.name,
    opVersion: 1,
    inputs: {},
    params: {},
    output: {
        kind: "datasource",
        name: "rows",
        key: "id",
        columns: [
            { field: "id", datatype: "unique" },
            { field: "v", datatype: "double" },
        ],
    },
});

const chart = (id: string, type = "runtime_test_chart") => ({
    id,
    type,
    title: id,
    param: ["x"],
    position: [0, 0],
    size: [300, 200],
});

const VIEWS: Record<string, PaneView> = {
    first: {
        dataSources: { cells: {} },
        initialCharts: { cells: [chart("a"), chart("b")] },
        links: [],
    },
    second: {
        dataSources: { cells: {}, genes: {} },
        initialCharts: { cells: [chart("c")], genes: [] },
        links: [],
    },
    broken: {
        dataSources: { cells: {} },
        initialCharts: { cells: [chart("d"), chart("f", "runtime_failing_chart")] },
        links: [],
    },
    highlighted: {
        dataSources: { cells: { highlight: [2, 0] } },
        initialCharts: { cells: [chart("h")] },
        links: [],
    },
    /** its chart needs a column the store has no data for yet */
    slow: {
        dataSources: { cells: {} },
        initialCharts: {
            cells: [
                { ...chart("y1"), param: ["y"] },
                { ...chart("y2"), param: ["y"] },
            ],
        },
        links: [],
    },
    partial: {
        dataSources: { cells: {}, spatial: {} },
        initialCharts: { cells: [chart("p")], spatial: [chart("s")] },
        links: [],
    },
    /** a view with no datasources */
    bare: { dataSources: {}, initialCharts: {}, links: [] },
    /** clicking a row of "src" titles "tgt" with that row's kind */
    linked: {
        dataSources: { cells: {} },
        initialCharts: { cells: [chart("src"), chart("tgt")] },
        links: [
            {
                type: "chart_columnval_link",
                source_chart: "src",
                column: "kind",
                target_charts: ["tgt"],
                set_title: true,
            },
        ],
    },
    /** as "linked", with a source chart that fails to build until it is retried */
    flaky: {
        dataSources: { cells: {} },
        initialCharts: { cells: [chart("src", "runtime_flaky_chart"), chart("tgt")] },
        links: [
            {
                type: "chart_columnval_link",
                source_chart: "src",
                column: "kind",
                target_charts: ["tgt"],
                set_title: true,
            },
        ],
    },
};

type Setup = {
    first?: string | null;
    galleryOnOpen?: boolean;
    saved?: Record<string, unknown>;
    /** how the charts' columns are loaded: at once, unless a test holds them back */
    ensure?: ChartHost["columns"]["ensure"];
    /** the project has only the cells datasource */
    single?: boolean;
    /** views' workspace copies, as `views_v2.json` has them */
    workspace?: Record<string, unknown>;
    editable?: boolean;
    /** the project also has "patches", a derived datasource whose store a test can replace */
    patches?: boolean;
    /** ops the computed graph runs besides MDV's own, and the graph the project starts with */
    ops?: readonly AnyComputedOp[];
    graph?: ComputedGraph;
};

/** A runtime on two datasources, whose server has the views above (or `saved`). */
function setup({
    first = "first",
    galleryOnOpen = false,
    saved = VIEWS,
    ensure = async () => {},
    single = false,
    workspace: copies = {},
    editable = true,
    patches: withPatches = false,
    ops = [],
    graph,
}: Setup = {}) {
    const cells = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
    const genes = createStore(2, [{ field: "x", datatype: "double", data: [1, 2] }]);
    cells.addColumn({ field: "y", name: "y", datatype: "double" });
    // a text column, as the server sends one: an index into its values for each row
    const kind = new SharedArrayBuffer(3);
    new Uint8Array(kind).set([0, 1, 0]);
    cells.addColumn({ field: "kind", name: "kind", datatype: "text", values: ["T", "B"] }, kind);
    const record = (name: string, dataStore: DataStore): DataSource => ({
        name,
        dataStore,
        size: dataStore.size,
        columns: [],
        charts: [],
        contentDiv: document.createElement("div"),
        menuBar: document.createElement("div"),
    });
    // as ChartManager has a derived datasource: its store is replaced when a recompute changes its rows
    const patches = observable(
        { ...record("patches", createStore(2, [{ field: "x", datatype: "double", data: [1, 2] }])), derived: true },
        { dataStore: observable.ref },
        { deep: false },
    );
    const dataSources = observable.array<DataSource & { derived?: boolean }>(
        single ? [record("cells", cells)] : [record("cells", cells), record("genes", genes)],
        { deep: false },
    );
    if (withPatches) dataSources.push(patches);
    const derivedHost: DerivedDataSourceHost = {
        derivedDataStore: () => undefined,
        addDerivedDataSource: (dataStore) => runInAction(() => dataSources.push(record(dataStore.name, dataStore))),
        replaceDataStore: async () => {},
        removeDerivedDataSource: () => {},
    };
    const opsById = new Map(ops.map((op) => [op.name, op]));
    computed = new ProjectComputed(new ComputedGraphRuntime(env, (id) => opsById.get(id) ?? getOp(id)), derivedHost);
    if (graph) computed.runtime.load(graph);
    const base: Pick<ChartHost, "dataSources" | "columns"> = {
        dataSources: { get: (name) => dataSources.find((d) => d.name === name), all: () => dataSources },
        columns: { load: (_ds, _fields, onLoaded) => onLoaded(), ensure },
    };
    // as the server would give them: a fresh copy each time
    const server = JSON.stringify(saved);
    const load = vi.fn(async (viewId: string): Promise<unknown> => JSON.parse(server)[viewId] ?? null);
    const views = observable({
        current: "",
        all: first === null ? [] : [...new Set([...Object.keys(saved), ...Object.keys(copies)])],
    });
    // as the server keeps them: a copy of what it was given
    const workspace: Record<string, unknown> = JSON.parse(JSON.stringify(copies));
    /** the computed graph each view was saved with */
    const graphs: Record<string, ComputedGraph | undefined> = {};
    const store = {
        load: vi.fn(async (viewId: string): Promise<unknown> => workspace[viewId] ?? null),
        save: vi.fn(async (viewId: string, view: unknown, graph?: ComputedGraph) => {
            workspace[viewId] = JSON.parse(JSON.stringify(view));
            graphs[viewId] = graph;
        }),
        rename: vi.fn(async (oldName: string, newName: string) => {
            workspace[newName] = workspace[oldName];
            delete workspace[oldName];
        }),
        remove: vi.fn(async (viewId: string) => {
            delete workspace[viewId];
        }),
    } satisfies WorkspaceViewStore;
    let saveAs: ((viewId: string) => Promise<void>) | undefined;
    let remove: (() => Promise<void>) | undefined;
    let confirming: string | undefined;
    const notices: { message: string; type: string }[] = [];
    let converted = 0;
    const calls: string[] = [];
    /** each view the runtime records as shown */
    const shown: string[] = [];
    let addView: Parameters<RegistryRuntimeHost["openAddView"]>[2] | undefined;
    let addViewCurrent: readonly string[] = [];
    let addChart: Parameters<RegistryRuntimeHost["openAddChart"]>[1] | undefined;
    const themeListeners: (() => void)[] = [];
    const host: RegistryRuntimeHost = {
        data: chartManagerProjectData({ dataSources, computed }),
        computed,
        base,
        editable,
        unavailable: [{ name: "spatial", schemaVersion: 9 }],
        views: {
            initial: first ?? undefined,
            galleryOnOpen,
            current: () => views.current,
            all: () => views.all,
            setCurrent: (viewId) => {
                shown.push(viewId);
                runInAction(() => (views.current = viewId));
            },
            setAll: (viewIds) => runInAction(() => (views.all = [...viewIds])),
            load,
            store,
            watch: () => () => {},
        },
        resetLinkedRows: () => calls.push("reset links"),
        trackViewFilters: (charts) => {
            calls.push(`track ${Object.entries(charts).map(([name, configs]) => `${name}:${configs.length}`)}`);
            // settled by identity: by the configs as the view gave them
            const waiting = new Set(Object.values(charts).flat());
            return {
                settle: (dataSource, config) =>
                    calls.push(`settle ${dataSource}${waiting.delete(config) ? "" : " (not tracked)"}`),
            };
        },
        prepareChart: () => {},
        // each pane view opened says it was converted: counted on its own
        notify: (message, type) => (message === CONVERTED_NOTICE ? converted++ : notices.push({ message, type })),
        getTheme: () => "light",
        setTheme: (theme) => calls.push(`theme ${theme}`),
        watchTheme: (listener) => themeListeners.push(listener),
        openGallery: () => calls.push("gallery"),
        openAddChart: (_dataStore, add) => {
            addChart = add;
        },
        openAddView: (_sources, current, create) => {
            addView = create;
            addViewCurrent = current;
        },
        openSaveAs: (_taken, save) => {
            saveAs = save;
        },
        confirmDelete: (viewId, confirmed) => {
            confirming = viewId;
            remove = confirmed;
        },
    };
    const runtime = new RegistryRuntime(host);
    const events: RuntimeEvent["type"][] = [];
    const all: RuntimeEvent[] = [];
    runtime.subscribe((event) => {
        // the column count is tested on its own
        if (event.type === "columns-progress") return;
        events.push(event.type);
        all.push(event);
    });
    return {
        runtime,
        events,
        all,
        notices,
        calls,
        cells,
        load,
        computed,
        addView: () => addView,
        addViewCurrent: () => addViewCurrent,
        addChart: () => addChart,
        store,
        workspace,
        graphs,
        /** a recompute replaces the derived datasource's store */
        replacePatches: () =>
            runInAction(() => {
                patches.dataStore = createStore(3, [{ field: "x", datatype: "double", data: [1, 2, 3] }]);
            }),
        /** the system's theme changes */
        systemTheme: () => {
            for (const listener of themeListeners) listener();
        },
        converted: () => converted,
        shown,
        saveAs: () => saveAs,
        remove: () => remove,
        /** the view the user was asked whether to delete */
        confirming: () => confirming,
    };
}

/** A runtime with its first view open, and the events since. */
async function started(options?: Setup) {
    const context = setup(options);
    await context.runtime.start();
    context.events.length = 0;
    return context;
}

describe("readWorkspaceView", () => {
    test("reads a datasource with the name of an object's own property", () => {
        const opened = readWorkspaceView({
            version: 2,
            charts: [{ id: "a", data: { dataSource: "constructor" }, config: { type: "runtime_test_chart" } }],
            layout: EMPTY,
            highlights: [],
            links: [],
        });
        expect("error" in opened).toBe(false);
        if ("error" in opened) return;
        expect(opened.view.initialCharts.constructor).toEqual([{ type: "runtime_test_chart", id: "a" }]);
    });
});

describe("parsePaneView", () => {
    test("reads a view, keeping what it does not read", () => {
        const parsed = parsePaneView({
            dataSources: { cells: { layout: "gridstack", highlight: [1], extra: 1 } },
            initialCharts: { cells: [chart("a")] },
            links: [{ type: "chart_columnval_link" }],
            viewImage: "data:",
        });
        expect(parsed?.rejectedCharts).toBe(0);
        expect(parsed?.view.dataSources.cells).toEqual({ layout: "gridstack", highlight: [1], extra: 1 });
        expect(parsed?.view.initialCharts.cells).toEqual([chart("a")]);
        expect(parsed?.view.links).toEqual([{ type: "chart_columnval_link" }]);
    });

    test("leaves out a chart without a type, and counts it", () => {
        const parsed = parsePaneView({
            dataSources: { cells: {} },
            initialCharts: { cells: [chart("a"), { id: "x" }] },
        });
        expect(parsed?.view.initialCharts.cells.map(({ id }) => id)).toEqual(["a"]);
        expect(parsed?.rejectedCharts).toBe(1);
    });

    test("keeps a chart whose title was saved as a list, with the title as saved", () => {
        // older views saved a table's title as ["genes"]; the old runtime builds and shows it
        const table = { id: "t", type: "table_chart", title: ["genes"] };
        const parsed = parsePaneView({ dataSources: { genes: {} }, initialCharts: { genes: [table] } });
        expect(parsed?.rejectedCharts).toBe(0);
        expect(parsed?.view.initialCharts.genes).toEqual([table]);
    });

    test("a saved title reads as text, as the old runtime shows it", () => {
        expect(savedTitle({ title: "UMAP" })).toBe("UMAP");
        expect(savedTitle({ title: ["genes"] })).toBe("genes");
        expect(savedTitle({ title: 3 })).toBe("3");
        expect(savedTitle({ title: { a: 1 } })).toBe("");
        expect(savedTitle({})).toBe("");
    });

    test("a pane's unreadable parts are dropped, not the view", () => {
        const parsed = parsePaneView({ dataSources: { cells: { highlight: "all", panelWidth: "wide" }, genes: 3 } });
        expect(parsed?.view.dataSources).toEqual({ cells: {}, genes: {} });
    });

    test("a view from before dataSources were saved shows its charts' datasources", () => {
        expect(parsePaneView({ initialCharts: { cells: [] } })?.view.dataSources).toEqual({ cells: {} });
    });

    test("no view, or not a view, is undefined", () => {
        expect(parsePaneView(null)).toBeUndefined();
        expect(parsePaneView("view")).toBeUndefined();
        expect(parsePaneView({ initialCharts: [] })).toBeUndefined();
    });

    test("a saved size is two positive numbers", () => {
        expect(savedSize({ size: [300, 200] })).toEqual([300, 200]);
        expect(savedSize({ size: [300] })).toBeUndefined();
        expect(savedSize({ size: [0, 200] })).toBeUndefined();
        expect(savedSize({})).toBeUndefined();
    });
});

describe("RegistryRuntime", () => {
    test("is loading until its first view is read, which it opens itself, then builds each chart", async () => {
        const { runtime, cells, load, events } = setup();
        expect(runtime.snapshot().loading).toBe(true);
        await runtime.start();
        expect(load).toHaveBeenCalledWith("first");
        expect(events).toEqual(["view-loading", "view-ready", "chart-built", "chart-built"]);
        const snapshot = runtime.snapshot();
        expect(snapshot.loading).toBe(false);
        expect(snapshot.viewId).toBe("first");
        expect(snapshot.charts.map(({ id, dataSource }) => [id, dataSource])).toEqual([
            ["a", "cells"],
            ["b", "cells"],
        ]);
        expect(Object.keys(snapshot.layout).sort()).toEqual(["a", "b"]);
        expect(cells.hasListener("a")).toBe(true);
        expect(window.mdv?.chartManager).toBeUndefined();
    });

    test("computes the view's derived tables before building its charts", async () => {
        const { runtime, computed } = setup({ first: "second" });
        const prepare = vi.spyOn(computed, "prepareView");
        await runtime.start();
        expect(prepare).toHaveBeenCalledWith(["cells", "genes"]);
    });

    test("restores the view's highlights, and resets linked rows first", async () => {
        const { runtime, cells, calls } = setup({ first: "highlighted" });
        const highlight = vi.spyOn(cells, "dataHighlighted");
        await runtime.start();
        expect(calls).toEqual(["track cells:1", "reset links", "settle cells"]);
        // before the charts are built, and again after, for charts that only show one they are told of
        expect(highlight).toHaveBeenCalledTimes(2);
        expect(highlight).toHaveBeenLastCalledWith([0, 2], null);
    });

    test("links wait for the filters saved with the view's charts, each settled once built or failed", async () => {
        const { runtime, calls } = setup({ first: "broken" });
        await runtime.start();
        expect(calls).toEqual(["track cells:2", "reset links", "settle cells", "settle cells"]);
    });

    test("links do not wait for charts on a datasource the project doesn't have", async () => {
        const { runtime, calls } = setup({ first: "partial" });
        await runtime.start();
        expect(calls).toEqual(["track cells:1", "reset links", "settle cells"]);
    });

    test("never changes the view as loaded while building its charts", async () => {
        const { runtime } = await started();
        // the clone of the view open is what was loaded: built charts have not written into it
        runtime.addView();
        expect(runtime.snapshot().charts).toHaveLength(2);
        expect(VIEWS.first.initialCharts.cells[0]).toEqual(chart("a"));
    });

    test("leaves out a datasource the project doesn't have, with its charts, and says so", async () => {
        const { runtime, notices } = await started({ first: "partial" });
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["p"]);
        // one pane, for the datasource shown
        expect(runtime.snapshot().panes).toHaveLength(1);
        expect(notices).toHaveLength(1);
        expect(notices[0].message).toContain("spatial");
    });

    test("leaves out a chart without a type, and says so", async () => {
        const saved = { first: { dataSources: { cells: {} }, initialCharts: { cells: [chart("a"), { id: "x" }] } } };
        const { runtime, notices } = await started({ saved });
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["a"]);
        expect(notices).toEqual([{ message: "A chart in this view has no type, and was left out", type: "warning" }]);
    });

    test("opens the gallery after the first view when the project asks", async () => {
        const { calls } = await started({ galleryOnOpen: true });
        expect(calls).toContain("gallery");
    });

    test("a project without views shows its datasources and offers to make one", async () => {
        const { runtime, events, addView, load } = setup({ first: null });
        await runtime.start();
        expect(load).not.toHaveBeenCalled();
        expect(events).toEqual(["view-ready"]);
        expect(runtime.snapshot().loading).toBe(false);
        expect(runtime.snapshot().charts).toEqual([]);
        expect(addView()).toBeDefined();
    });

    test("opening another view removes this one's charts and builds the next one's", async () => {
        const { runtime, events, cells } = await started();
        await runtime.openView("second");
        expect(events).toEqual(["view-loading", "view-ready", "chart-built"]);
        expect(runtime.snapshot().viewId).toBe("second");
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["c"]);
        expect(cells.hasListener("a")).toBe(false);
        expect(cells.hasListener("c")).toBe(true);
    });

    test("a view opened while another is opening wins", async () => {
        const { runtime, events } = await started();
        const second = runtime.openView("second");
        await runtime.openView("highlighted");
        await second;
        expect(events.filter((type) => type !== "view-loading")).toEqual(["view-ready", "chart-built"]);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["h"]);
    });

    test("the view is ready with each chart's card before any is built, and each says when it is", async () => {
        const columns = deferred();
        const context = setup({
            first: "slow",
            ensure: async () => {
                await columns.promise;
                context.cells.setColumnData("y", [1, 2, 3]);
            },
        });
        const { runtime, all } = context;
        let ready: ViewSnapshot | undefined;
        runtime.subscribe((event) => {
            if (event.type === "view-ready") ready = runtime.snapshot();
        });
        const opening = runtime.start();
        await until(() => ready !== undefined);
        expect(ready?.loading).toBe(false);
        expect(ready?.building).toEqual(["y1", "y2"]);
        // placed as the view saved them
        expect(Object.keys(ready?.layout ?? {}).sort()).toEqual(["y1", "y2"]);
        expect(ready?.charts.map(({ id, title, type }) => [id, title, type])).toEqual([
            ["y1", "y1", "runtime_test_chart"],
            ["y2", "y2", "runtime_test_chart"],
        ]);
        await new Promise((done) => setTimeout(done, 0));
        expect(all.some(({ type }) => type === "chart-built")).toBe(false);
        columns.resolve();
        await opening;
        const built = all.flatMap((event) => (event.type === "chart-built" ? [event] : []));
        expect(built.map(({ chartId, chart }) => [chartId, chart?.id])).toEqual([
            ["y1", "y1"],
            ["y2", "y2"],
        ]);
        expect(runtime.snapshot().building).toEqual([]);
    });

    test("counts the columns its charts load, as the old runtime does", async () => {
        const columns = deferred();
        const context = setup({
            first: "slow",
            ensure: async () => {
                await columns.promise;
                context.cells.setColumnData("y", [1, 2, 3]);
            },
        });
        const progress: ColumnProgressState[] = [];
        context.runtime.subscribe((event) => {
            if (event.type === "columns-progress") progress.push(event.progress);
        });
        const opening = context.runtime.start();
        await until(() => progress.length > 0);
        // both charts want "y": it is counted once
        expect(progress.at(-1)).toEqual({ loaded: 0, total: 1, failed: 0, done: false });
        columns.resolve();
        await opening;
        expect(progress.at(-1)).toEqual({ loaded: 1, total: 1, failed: 0, done: true });
    });

    test("a chart that fails says so without a chart", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, all } = setup({ first: "broken" });
        await runtime.start();
        error.mockRestore();
        const built = all.flatMap((event) => (event.type === "chart-built" ? [event] : []));
        expect(built.map(({ chartId, chart }) => [chartId, chart?.id]).sort()).toEqual([
            ["d", "d"],
            ["f", undefined],
        ]);
    });

    test("a view opened while the charts of another are building stops them, and hears nothing of them", async () => {
        const columns = deferred();
        const { runtime, all, cells } = setup({ first: "slow", ensure: () => columns.promise });
        const first = runtime.start();
        await until(() => all.some(({ type }) => type === "view-ready"));
        all.length = 0;
        await runtime.openView("second");
        columns.resolve();
        await first;
        const built = all.flatMap((event) => (event.type === "chart-built" ? [event.chartId] : []));
        expect(built).toEqual(["c"]);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["c"]);
        expect(cells.hasListener("y1")).toBe(false);
        expect(cells.hasListener("y2")).toBe(false);
    });

    test("a view that does not load is reported", async () => {
        const { runtime, events } = await started();
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        await runtime.openView("missing");
        error.mockRestore();
        expect(events).toEqual(["view-loading", "view-failed"]);
        expect(runtime.snapshot().charts).toEqual([]);
    });

    test("a chart that fails keeps its card, which says so, with a notice, and can be built again", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, notices } = await started({ first: "broken" });
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["d", "f"]);
        expect(runtime.snapshot().failed).toEqual(["f"]);
        expect(Object.keys(runtime.snapshot().layout).sort()).toEqual(["d", "f"]);
        expect(notices).toEqual([{ message: "A chart in this view could not be built", type: "warning" }]);
        await runtime.retryChart("f");
        error.mockRestore();
        expect(notices.at(-1)).toEqual({ message: "The chart could not be built", type: "danger" });
    });

    test("a card shows the chart, and gives it back to the stash when it lets go", async () => {
        const { runtime } = await started();
        const slot = document.body.appendChild(document.createElement("div"));
        const hosted = runtime.hostChart("a", slot);
        const div = slot.firstElementChild;
        expect(div).not.toBeNull();
        hosted.release();
        expect(slot.childElementCount).toBe(0);
        expect(div?.isConnected).toBe(true);
    });

    test("a chart that throws as its card sizes it, before it has data, is still sized", async () => {
        const saved = {
            unready: { dataSources: { cells: {} }, initialCharts: { cells: [chart("u", "runtime_unready_chart")] } },
        };
        const { runtime } = await started({ first: "unready", saved });
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const hosted = runtime.hostChart("u", document.body.appendChild(document.createElement("div")));
        expect(() => hosted.notifySizeSettled()).not.toThrow();
        expect(UnreadyChart.built.map(({ resized }) => resized)).toEqual([1]);
        expect(warn).toHaveBeenCalledOnce();
        warn.mockRestore();
    });

    test("copies and deletes charts, telling the workspace", async () => {
        const { runtime, cells } = await started();
        const added: RuntimeEvent[] = [];
        runtime.subscribe((event) => added.push(event));
        expect(await runtime.duplicateChart("a")).toBe(true);
        const copy = added.find((event) => event.type === "chart-added");
        expect(copy?.type === "chart-added" && copy.copyOf).toBe("a");
        runtime.deleteChart("a");
        expect(added.at(-1)).toEqual({ type: "chart-removed", chartId: "a" });
        expect(cells.hasListener("a")).toBe(false);
        expect(runtime.snapshot().charts.map(({ id }) => id)).not.toContain("a");
    });

    test("offers every datasource for a chart, not only the view's", async () => {
        const { runtime } = await started();
        expect(runtime.chartSources().map(({ name }) => name)).toEqual(["cells", "genes"]);
    });

    test("a new view is saved as a workspace copy with no charts, opens, and keeps its name when renamed", async () => {
        const { runtime, addView, load, workspace, shown } = await started();
        runtime.addView();
        await addView()?.("fresh", { cells: false, genes: true }, false);
        let snapshot = runtime.snapshot();
        expect(snapshot.viewId).toBe("fresh");
        expect(snapshot.availableViews).toContain("fresh");
        expect(snapshot.charts).toEqual([]);
        expect(snapshot.panes).toEqual([]);
        expect(workspace.fresh).toMatchObject({ version: 2, charts: [], highlights: [] });
        await runtime.renameView("fresh", "renamed");
        runtime.viewRenamed("fresh", "renamed");
        // where the rest of the app reads the view shown: the address bar, which a reload opens
        expect(shown.at(-1)).toBe("renamed");
        await runtime.openView("first");
        await runtime.openView("renamed");
        snapshot = runtime.snapshot();
        expect(snapshot.viewId).toBe("renamed");
        expect(load).not.toHaveBeenCalledWith("renamed");
    });

    test("a cloned view is saved with the charts and layout of the view it copies", async () => {
        const { runtime, addView, workspace } = await started();
        const layout = { ...EMPTY, grid: { a: { x: 0, y: 0, w: 6, h: 5 }, b: { x: 6, y: 0, w: 6, h: 5 } } };
        runtime.setLayoutSource(() => layout);
        runtime.addView();
        await addView()?.("clone", {}, true);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["a", "b"]);
        expect(runtime.snapshot().layout).toEqual(layout.grid);
        expect(workspace.clone).toMatchObject({ layout: { grid: layout.grid } });
    });

    test("sets up the view's chart-to-chart links once its charts are built", async () => {
        const { runtime } = await started({ first: "linked" });
        TestChart.built.get("src")?._callListeners("data_highlighted", { indexes: [1] });
        await until(() => runtime.snapshot().charts.find(({ id }) => id === "tgt")?.title === "B");
    });

    test("a link's source chart built again, once retried, is its source again", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, all } = await started({ first: "flaky" });
        expect(runtime.snapshot().failed).toEqual(["src"]);
        await runtime.retryChart("src");
        error.mockRestore();
        // its card hears of the chart now built in it
        expect(all.some((event) => event.type === "chart-changed" && event.chart.id === "src")).toBe(true);
        TestChart.built.get("src")?._callListeners("data_highlighted", { indexes: [1] });
        await until(() => runtime.snapshot().charts.find(({ id }) => id === "tgt")?.title === "B");
    });

    test("a chart being added when another view opens is dropped, unannounced", async () => {
        const columns = deferred();
        const { runtime, all, notices, cells, addChart } = await started({ ensure: () => columns.promise });
        runtime.openAddChart("cells");
        await until(() => addChart() !== undefined);
        all.length = 0;
        // its column has no data, so its build waits for it
        addChart()?.("cells", { ...chart("n"), param: ["y"] });
        await runtime.openView("second");
        columns.resolve();
        await new Promise((done) => setTimeout(done, 0));
        expect(all.some(({ type }) => type === "chart-added")).toBe(false);
        expect(notices).toEqual([]);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["c"]);
        expect(cells.hasListener("n")).toBe(false);
    });

    test("a view that did not load can be tried again", async () => {
        const { runtime, load } = await started();
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        await runtime.openView("missing");
        expect(runtime.snapshot().viewFailed).toBe(true);
        await runtime.openView("missing");
        error.mockRestore();
        expect(load.mock.calls.filter(([viewId]) => viewId === "missing")).toHaveLength(2);
        // one that loaded is not read again
        await runtime.openView("first");
        await runtime.openView("first");
        expect(load.mock.calls.filter(([viewId]) => viewId === "first")).toHaveLength(2);
        expect(runtime.snapshot().viewFailed).toBe(false);
    });

    test("tells its charts when the theme changes, as the old runtime tells its own", async () => {
        const { runtime, calls } = await started();
        expect(runtime.toggleTheme()).toBe("dark");
        expect(calls).toContain("theme dark");
        expect(TestChart.themed.sort()).toEqual(["a", "b"]);
    });

    test("tells its charts when the system's theme changes, which the old runtime tells only its own", async () => {
        const { systemTheme } = await started();
        TestChart.themed.length = 0;
        systemTheme();
        expect(TestChart.themed.sort()).toEqual(["a", "b"]);
    });

    test("does not offer to convert a chart, which only the old runtime can", async () => {
        const { runtime } = await started();
        const labels = runtime.chartActions("a").map(({ label }) => label);
        expect(labels).toContain("Other thing");
        expect(labels.some((label) => label.startsWith("Convert to"))).toBe(false);
    });

    test("a new view starts with the datasources of the view shown", async () => {
        const { runtime, addViewCurrent } = await started({ first: "second" });
        runtime.addView();
        expect(addViewCurrent()).toEqual(["cells", "genes"]);
    });

    test("with one datasource to offer, a new view has it, though the view shown has none", async () => {
        // the dialog then hides its checkbox, so it could not be ticked
        const { runtime, addViewCurrent } = await started({ first: "bare", single: true });
        runtime.addView();
        expect(addViewCurrent()).toEqual(["cells"]);
    });

    test("a view without a workspace copy is converted, and says so to a user who can save it", async () => {
        const { converted, store, load } = await started();
        expect(store.load).toHaveBeenCalledWith("first");
        expect(load).toHaveBeenCalledWith("first");
        expect(converted()).toBe(1);
        const viewOnly = await started({ editable: false });
        expect(viewOnly.converted()).toBe(0);
    });

    test("saves the view as a workspace copy, with the workspace's layout and no highlights", async () => {
        const { runtime, all, notices, workspace } = await started();
        const layout: WorkspaceLayout = {
            mode: "tiling",
            grid: { a: { x: 0, y: 0, w: 6, h: 5 } },
            tiling: { root: { split: "row", sizes: [50, 50], children: ["a", "b"] }, height: 600 },
            hidden: { b: { x: 6, y: 0, w: 6, h: 5 } },
            locked: ["a"],
        };
        runtime.setLayoutSource(() => layout);
        await runtime.saveView();
        // with the layout read for the save, so the workspace keeps edits made since unsaved
        expect(all.at(-1)).toEqual({ type: "view-saved", layout });
        expect(notices.at(-1)?.message).toContain("Highlighted rows are not saved");
        const saved = WorkspaceViewSchema.parse(workspace.first);
        expect(saved.layout).toEqual(layout);
        expect(saved.highlights).toEqual([]);
        expect(saved.charts.map(({ id, data }) => [id, data.dataSource])).toEqual([
            ["a", "cells"],
            ["b", "cells"],
        ]);
        // its place is the layout's: the config has none
        expect(saved.charts[0].config).not.toHaveProperty("position");
        expect(saved.charts[0].config).not.toHaveProperty("size");
        expect(saved.charts[0].config).toMatchObject({ id: "a", type: "runtime_test_chart", title: "a" });
    });

    test("a saved view opens from its workspace copy, arranged as it was saved", async () => {
        const first = await started();
        const layout: WorkspaceLayout = {
            mode: "tiling",
            grid: { a: { x: 2, y: 1, w: 6, h: 5 } },
            tiling: { root: "a", height: 400 },
            hidden: { b: { x: 6, y: 0, w: 6, h: 5 } },
            locked: ["a"],
        };
        first.runtime.setLayoutSource(() => layout);
        await first.runtime.saveView();
        const { runtime, load, converted } = await started({ workspace: { first: first.workspace.first } });
        expect(load).not.toHaveBeenCalled();
        expect(converted()).toBe(0);
        const snapshot = runtime.snapshot();
        expect(snapshot.charts.map(({ id }) => id)).toEqual(["a", "b"]);
        // locked, so it keeps its place
        expect(snapshot.layout).toEqual({ a: { x: 2, y: 1, w: 6, h: 5 } });
        expect(snapshot.arrangement).toEqual({
            mode: "tiling",
            tiling: { root: "a", height: 400 },
            hidden: { b: { x: 6, y: 0, w: 6, h: 5 } },
            locked: ["a"],
        });
    });

    test("a chart without a saved place is placed in the first free spot, and given a tile", async () => {
        const { runtime } = await started({
            workspace: {
                first: {
                    version: 2,
                    charts: [
                        { id: "a", data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } },
                        { id: "b", data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } },
                    ],
                    layout: { ...EMPTY, grid: { a: { x: 0, y: 0, w: 4, h: 7 } }, tiling: { root: "a", height: 400 } },
                    highlights: [],
                    links: [],
                },
            },
        });
        const { layout, arrangement } = runtime.snapshot();
        expect(layout.b).toEqual({ x: 4, y: 0, w: 4, h: 7 });
        expect(arrangement?.tiling && JSON.stringify(arrangement.tiling.root)).toContain('"b"');
    });

    test("a workspace copy saved by a newer MDV, or not valid, is not opened, and says why", async () => {
        const newer = setup({ workspace: { first: { version: 3 } } });
        await newer.runtime.start();
        expect(newer.all.at(-1)).toEqual({ type: "view-failed", viewId: "first" });
        expect(newer.notices.at(-1)).toMatchObject({ type: "danger", message: expect.stringContaining("newer MDV") });
        const invalid = setup({ workspace: { first: { version: 2, charts: "no" } } });
        await invalid.runtime.start();
        expect(invalid.all.at(-1)).toEqual({ type: "view-failed", viewId: "first" });
    });

    test("a save the server refuses says why, and the view stays unsaved", async () => {
        const { runtime, all, notices, store } = await started();
        store.save.mockRejectedValueOnce(new Error("Not a valid workspace view"));
        await runtime.saveView();
        expect(all.some(({ type }) => type === "view-saved")).toBe(false);
        expect(notices.at(-1)).toEqual({
            message: "The view could not be saved: Not a valid workspace view",
            type: "danger",
        });
    });

    test("a chart on a datasource the project lacks is saved too, in the place it was saved in", async () => {
        const place = { x: 0, y: 3, w: 4, h: 4 };
        const { runtime, workspace } = await started({
            workspace: {
                partial: {
                    version: 2,
                    charts: [
                        { id: "p", data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } },
                        { id: "s", data: { dataSource: "spatial" }, config: { type: "runtime_test_chart" } },
                    ],
                    layout: { ...EMPTY, grid: { p: { x: 0, y: 0, w: 4, h: 3 }, s: place } },
                    highlights: [],
                    links: [],
                },
            },
            first: "partial",
        });
        runtime.setLayoutSource(() => ({ ...EMPTY, grid: runtime.snapshot().layout }));
        await runtime.saveView();
        const saved = WorkspaceViewSchema.parse(workspace.partial);
        expect(saved.charts.map(({ id }) => id)).toEqual(["p", "s"]);
        expect(saved.layout.grid.s).toEqual(place);
    });

    test("a chart on a datasource the project lacks keeps its hidden place, lock and tile when saved", async () => {
        const hiddenPlace = { x: 4, y: 0, w: 4, h: 4 };
        const { runtime, workspace } = await started({
            workspace: {
                partial: {
                    version: 2,
                    charts: [
                        { id: "p", data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } },
                        { id: "s", data: { dataSource: "spatial" }, config: { type: "runtime_test_chart" } },
                        { id: "t", data: { dataSource: "spatial" }, config: { type: "runtime_test_chart" } },
                    ],
                    layout: {
                        mode: "tiling",
                        grid: { p: { x: 0, y: 0, w: 4, h: 3 }, t: { x: 0, y: 3, w: 4, h: 3 } },
                        tiling: { root: { split: "row", sizes: [50, 50], children: ["p", "t"] }, height: 400 },
                        hidden: { s: hiddenPlace },
                        locked: ["t"],
                    },
                    highlights: [],
                    links: [],
                },
            },
            first: "partial",
        });
        // the workspace has cards only for the charts it can show
        runtime.setLayoutSource(() => ({
            ...EMPTY,
            mode: "tiling",
            grid: { p: { x: 0, y: 0, w: 4, h: 3 } },
            tiling: { root: "p", height: 400 },
        }));
        await runtime.saveView();
        const { layout } = WorkspaceViewSchema.parse(workspace.partial);
        expect(layout.hidden).toEqual({ s: hiddenPlace });
        expect(layout.grid.s).toBeUndefined();
        expect(layout.locked).toEqual(["t"]);
        expect(JSON.stringify(layout.tiling?.root)).toContain('"t"');
        expect(JSON.stringify(layout.tiling?.root)).not.toContain('"s"');
    });

    test("a view opened while another is being read keeps its own layout, and says nothing of the other", async () => {
        const copy = (id: string, layout: WorkspaceLayout) => ({
            version: 2,
            charts: [{ id, data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } }],
            layout,
            highlights: [],
            links: [],
        });
        const slowLayout = {
            ...EMPTY,
            grid: { a: { x: 0, y: 0, w: 3, h: 3 } },
            mode: "tiling" as const,
            tiling: { root: "a", height: 300 },
        };
        const fastLayout = { ...EMPTY, grid: { b: { x: 2, y: 0, w: 5, h: 5 } } };
        const { runtime, store, notices } = await started({
            workspace: { slow: copy("a", slowLayout), fast: copy("b", fastLayout) },
        });
        const slowRead = deferred();
        store.load.mockImplementationOnce(async () => {
            await slowRead.promise;
            return { ...copy("a", slowLayout), version: 3 };
        });
        const slow = runtime.openView("slow");
        await runtime.openView("fast");
        const told = notices.length;
        slowRead.resolve();
        await slow;
        expect(runtime.snapshot().viewId).toBe("fast");
        expect(runtime.snapshot().arrangement?.mode).toBe("grid");
        expect(runtime.snapshot().layout).toEqual(fastLayout.grid);
        expect(notices.length).toBe(told);
    });

    test("a view read late, though valid, does not take the place of the layout of the view opened since", async () => {
        const copy = (id: string, layout: WorkspaceLayout) => ({
            version: 2,
            charts: [{ id, data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } }],
            layout,
            highlights: [],
            links: [],
        });
        const slowLayout = { ...EMPTY, grid: { a: { x: 0, y: 0, w: 3, h: 3 } } };
        const fastLayout = { ...EMPTY, grid: { b: { x: 2, y: 0, w: 5, h: 5 } } };
        const { runtime, store } = await started({
            workspace: { slow: copy("a", slowLayout), fast: copy("b", fastLayout) },
        });
        const slowRead = deferred();
        store.load.mockImplementationOnce(async () => {
            await slowRead.promise;
            return copy("a", slowLayout);
        });
        const slow = runtime.openView("slow");
        await runtime.openView("fast");
        slowRead.resolve();
        await slow;
        expect(runtime.snapshot().layout).toEqual(fastLayout.grid);
    });

    test("saves reach the server one at a time, in the order asked", async () => {
        const { runtime, store, workspace } = await started();
        const first = deferred();
        const order: string[] = [];
        store.save.mockImplementationOnce(async (viewId, view) => {
            await first.promise;
            order.push("first");
            workspace[viewId] = JSON.parse(JSON.stringify(view));
        });
        let width = 3;
        runtime.setLayoutSource(() => ({ ...EMPTY, grid: { a: { x: 0, y: 0, w: width, h: 3 } } }));
        const older = runtime.saveView();
        width = 6;
        const newer = runtime.saveView();
        await new Promise((done) => setTimeout(done, 0));
        // the newer save waits for the older one, which the server has not answered
        expect(store.save).toHaveBeenCalledTimes(1);
        first.resolve();
        await Promise.all([older, newer]);
        expect(order).toEqual(["first"]);
        expect(store.save).toHaveBeenCalledTimes(2);
        expect(WorkspaceViewSchema.parse(workspace.first).layout.grid.a.w).toBe(6);
    });

    test("a rename waits for a save asked for before it, which cannot then bring the old name back", async () => {
        const { runtime, store, workspace } = await started();
        const answer = deferred();
        store.save.mockImplementationOnce(async (viewId, view) => {
            await answer.promise;
            workspace[viewId] = JSON.parse(JSON.stringify(view));
        });
        const saving = runtime.saveView();
        const renaming = runtime.renameView("first", "renamed");
        await new Promise((done) => setTimeout(done, 0));
        expect(store.rename).not.toHaveBeenCalled();
        answer.resolve();
        await Promise.all([saving, renaming]);
        expect(Object.keys(workspace)).toEqual(["renamed"]);
    });

    test("a chart being built again is saved, with the config it had", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, workspace } = await started({ first: "flaky" });
        expect(runtime.snapshot().failed).toEqual(["src"]);
        // saved while the retry is building it, which is neither built nor failed meanwhile
        const retry = runtime.retryChart("src");
        const saving = runtime.saveView();
        await Promise.all([retry, saving]);
        error.mockRestore();
        expect(
            WorkspaceViewSchema.parse(workspace.flaky)
                .charts.map(({ id }) => id)
                .sort(),
        ).toEqual(["src", "tgt"]);
    });

    test("a chart that cannot give its config refuses the save, and says why", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, store, notices, all } = await started();
        const getConfig = vi.spyOn(BaseChart.prototype, "getConfig").mockImplementation(() => {
            throw new Error("viewer not loaded");
        });
        try {
            await runtime.saveView();
        } finally {
            getConfig.mockRestore();
            error.mockRestore();
        }
        expect(store.save).not.toHaveBeenCalled();
        expect(all.some(({ type }) => type === "view-saved")).toBe(false);
        expect(notices.at(-1)?.type).toBe("danger");
        expect(notices.at(-1)?.message).toContain("viewer not loaded");
    });

    test("a converted view's chart on a datasource the project lacks keeps its pane's place, below the others", async () => {
        const { runtime, workspace } = await started({ first: "partial" });
        const shown = runtime.snapshot().layout;
        runtime.setLayoutSource(() => ({ ...EMPTY, grid: shown }));
        await runtime.saveView();
        const { layout } = WorkspaceViewSchema.parse(workspace.partial);
        expect(layout.grid.s).toBeDefined();
        expect(layout.grid.s.y).toBeGreaterThanOrEqual(shown.p.y + shown.p.h);
    });

    test("a new view made empty takes none of the places of the charts the view shown keeps", async () => {
        const { runtime, workspace, addView } = await started({
            workspace: {
                partial: {
                    version: 2,
                    charts: [
                        { id: "p", data: { dataSource: "cells" }, config: { type: "runtime_test_chart" } },
                        { id: "s", data: { dataSource: "spatial" }, config: { type: "runtime_test_chart" } },
                    ],
                    layout: { ...EMPTY, grid: { p: { x: 0, y: 0, w: 4, h: 3 }, s: { x: 0, y: 3, w: 4, h: 4 } } },
                    highlights: [],
                    links: [],
                },
            },
            first: "partial",
        });
        runtime.addView();
        await addView()?.("empty", {}, false);
        expect(WorkspaceViewSchema.parse(workspace.empty).layout.grid).toEqual({});
    });

    test("a save asked for while a rename is under way lands under the new name", async () => {
        const { runtime, store, workspace } = await started();
        await runtime.saveView();
        const answer = deferred();
        store.rename.mockImplementationOnce(async (oldName, newName) => {
            await answer.promise;
            workspace[newName] = workspace[oldName];
            delete workspace[oldName];
        });
        const renaming = runtime.renameView("first", "renamed");
        const saving = runtime.saveView();
        answer.resolve();
        await Promise.all([renaming, saving]);
        expect(Object.keys(workspace)).toEqual(["renamed"]);
        expect(store.save).toHaveBeenLastCalledWith("renamed", expect.anything(), undefined);
    });

    test("a save asked for while the view is being deleted does not bring it back", async () => {
        const { runtime, store, workspace, remove, notices } = await started();
        await runtime.saveView();
        const answer = deferred();
        store.remove.mockImplementationOnce(async (viewId) => {
            await answer.promise;
            delete workspace[viewId];
        });
        runtime.deleteView();
        const deleting = remove()?.();
        const saving = runtime.saveView();
        answer.resolve();
        await Promise.all([deleting, saving]);
        expect(workspace.first).toBeUndefined();
        expect(store.save).toHaveBeenCalledTimes(1);
        expect(notices.some(({ message }) => message.includes("being deleted"))).toBe(true);
    });

    test("a chart deleted while it is being built again is not saved", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, workspace } = await started({ first: "flaky" });
        const retry = runtime.retryChart("src");
        runtime.deleteChart("src");
        await runtime.saveView();
        await retry;
        error.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.flaky).charts.map(({ id }) => id)).toEqual(["tgt"]);
    });

    test("a copy saved with a computed layer has its own node in the graph saved with it, which computes the layer when reloaded", async () => {
        const layered: PaneView = {
            dataSources: { cells: {} },
            initialCharts: { cells: [{ ...chart("g"), layer: "computed:make_rows" }] },
            links: [],
        };
        const graph: ComputedGraph = { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [rowsNode()] };
        const context = await started({ saved: { layered }, first: "layered", ops: [rowsOp], graph });
        context.runtime.saveViewAs();
        await context.saveAs()?.("copy");
        const saved = WorkspaceViewSchema.parse(context.workspace.copy);
        const forkId = String(saved.charts[0].config.layer).replace("computed:", "");
        // the copy draws a node of its own, which the graph saved with it has
        expect(forkId).not.toBe("make_rows");
        const savedGraph = context.graphs.copy;
        if (!savedGraph) throw new Error("no graph was saved with the copy");
        // reloaded: a new project reads that graph, and computes the copy's layer from it
        stubWorker();
        const stores = new Map<string, DataStore>();
        const reloaded = new ProjectComputed(
            new ComputedGraphRuntime(env, (id) => (id === rowsOp.name ? rowsOp : getOp(id))),
            {
                derivedDataStore: (name) => stores.get(name),
                addDerivedDataSource: (store) => stores.set(store.name, store),
                replaceDataStore: async (name, store) => {
                    stores.set(name, store);
                },
                removeDerivedDataSource: (name) => stores.delete(name),
            },
        );
        try {
            reloaded.runtime.load(savedGraph);
            const table = reloaded.runtime.spec(forkId)?.output;
            const name = table?.kind === "datasource" ? table.name : undefined;
            expect(name).toBeDefined();
            const held = reloaded.acquire(String(name));
            await held.binding.ready;
            expect(stores.get(String(name))?.size).toBe(3);
            held.release();
        } finally {
            reloaded.dispose();
            vi.unstubAllGlobals();
        }
    });

    test("a save asked for after the deleted view's name is given to another by a rename is made", async () => {
        const { runtime, store, workspace, remove } = await started({ first: "second" });
        runtime.deleteView();
        await remove()?.();
        expect(runtime.snapshot().viewId).toBe("first");
        await runtime.renameView("first", "second");
        runtime.viewRenamed("first", "second");
        await runtime.saveView();
        expect(store.save).toHaveBeenLastCalledWith("second", expect.anything(), undefined);
        expect(workspace.second).toBeDefined();
    });

    test("a view whose links cannot be copied is not saved, and says why", async () => {
        const error = vi.spyOn(console, "error").mockImplementation(() => {});
        const { runtime, store, notices } = await started();
        // a link the view cannot be written with
        Reflect.get(runtime, "registry").links.push({ type: "chart_columnval_link", source_chart: "a", rows: 1n });
        await runtime.saveView();
        error.mockRestore();
        expect(store.save).not.toHaveBeenCalled();
        expect(notices.at(-1)?.type).toBe("danger");
        expect(notices.at(-1)?.message).toMatch(/^The view could not be saved/);
    });

    test("a chart deleted while its derived datasource's charts are built again is not saved", async () => {
        const columns = deferred();
        let hold = false;
        const rebuilt: PaneView = {
            dataSources: { patches: {} },
            initialCharts: { patches: [chart("r1"), chart("r2")] },
            links: [],
        };
        const { runtime, workspace, replacePatches, all } = await started({
            saved: { rebuilt },
            first: "rebuilt",
            patches: true,
            // the rebuild waits for its charts' columns, which the test lets through
            ensure: async () => {
                if (hold) await columns.promise;
            },
        });
        hold = true;
        replacePatches();
        await until(() => all.some(({ type }) => type === "data-source-rebuilding"));
        runtime.deleteChart("r1");
        await runtime.saveView();
        columns.resolve();
        await until(() => all.some(({ type }) => type === "data-source-rebuilt"));
        expect(WorkspaceViewSchema.parse(workspace.rebuilt).charts.map(({ id }) => id)).toEqual(["r2"]);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["r2"]);
    });

    test("a view is saved with the project's computed graph, which a copy's forked layers are in", async () => {
        const { runtime, saveAs, graphs, computed } = await started();
        const graph = { schemaVersion: 1, nodes: [], edges: [] };
        const savedGraph = vi.spyOn(computed, "savedGraph").mockReturnValue(graph);
        await runtime.saveView();
        expect(graphs.first).toBe(graph);
        runtime.saveViewAs();
        savedGraph.mockClear();
        await saveAs()?.("copy");
        // read after the copy's layers were forked into it
        expect(savedGraph).toHaveBeenCalled();
        expect(graphs.copy).toBe(graph);
    });

    test("a new view's name is trimmed, and one taken, trimmed, is refused rather than overwritten", async () => {
        const { runtime, saveAs, workspace, notices } = await started();
        runtime.saveViewAs();
        await saveAs()?.("  copy ");
        expect(runtime.snapshot().viewId).toBe("copy");
        expect(workspace.copy).toBeDefined();
        expect(workspace["  copy "]).toBeUndefined();
        runtime.saveViewAs();
        await saveAs()?.(" copy");
        expect(notices.at(-1)).toEqual({ message: 'There is already a view called "copy"', type: "danger" });
        runtime.saveViewAs();
        await saveAs()?.("   ");
        expect(notices.at(-1)).toEqual({ message: "A view needs a name", type: "danger" });
    });

    test("saves the view under a new name, and opens it", async () => {
        const { runtime, saveAs, workspace, notices } = await started();
        runtime.saveViewAs();
        await saveAs()?.("copy");
        expect(runtime.snapshot().viewId).toBe("copy");
        expect(runtime.snapshot().availableViews).toContain("copy");
        expect(WorkspaceViewSchema.parse(workspace.copy).charts.map(({ id }) => id)).toEqual(["a", "b"]);
        expect(workspace.first).toBeUndefined();
        expect(notices.at(-1)?.message).toContain('saved as "copy"');
    });

    test("a save keeps a thumbnail of the workspace, which the gallery then shows", async () => {
        const { runtime, workspace } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,first");
        await runtime.saveView();
        expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBe("data:image/png;base64,first");
        expect(await runtime.thumbnailOf("first")).toBe("data:image/png;base64,first");
        // a view with no workspace copy has none of its own here
        expect(await runtime.thumbnailOf("second")).toBeUndefined();
    });

    test("a save that cannot take a thumbnail keeps the one the view was saved with", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,first");
        await runtime.saveView();
        // opened again, it has the thumbnail from its workspace copy
        await runtime.openView("second");
        await runtime.openView("first");
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        await runtime.saveView();
        warn.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBe("data:image/png;base64,first");
    });

    test("a save that cannot take a thumbnail keeps the one the save before it took", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace, store } = await started();
        let layout = { ...EMPTY, grid: { a: { x: 0, y: 0, w: 6, h: 5 }, b: { x: 6, y: 0, w: 6, h: 5 } } };
        runtime.setLayoutSource(() => layout);
        let give: (image: string) => void = () => {};
        const image = new Promise<string>((done) => (give = done));
        runtime.setImageSource(() => image);
        const saves = store.save.mock.calls.length;
        // the first save is still taking its thumbnail when the second is asked for, with a new layout
        const first = runtime.saveView();
        layout = { ...EMPTY, grid: { a: { x: 0, y: 5, w: 6, h: 5 }, b: { x: 6, y: 5, w: 6, h: 5 } } };
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        const second = runtime.saveView();
        give("data:image/png;base64,first");
        await Promise.all([first, second]);
        warn.mockRestore();
        expect(store.save.mock.calls.length - saves).toBe(2);
        const saved = WorkspaceViewSchema.parse(workspace.first);
        expect(saved.layout.grid).toEqual(layout.grid);
        expect(saved.viewImage).toBe("data:image/png;base64,first");
    });

    test("a view opened again keeps the thumbnail it is saved with now, if another tab saved it", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,old");
        await runtime.saveView();
        await runtime.openView("second");
        // saved from another tab meanwhile
        workspace.first = { ...WorkspaceViewSchema.parse(workspace.first), viewImage: "data:image/png;base64,new" };
        await runtime.openView("first");
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        await runtime.saveView();
        warn.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBe("data:image/png;base64,new");
    });

    test("a view opened again takes its thumbnail as read, though another view was saved meanwhile", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace, store } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,old");
        await runtime.saveView();
        await runtime.openView("second");
        // saved from another tab meanwhile
        workspace.first = { ...WorkspaceViewSchema.parse(workspace.first), viewImage: "data:image/png;base64,new" };
        // "second" is being saved, and "first" read, at once: the save lands during the read
        let giveImage: (image: string) => void = () => {};
        runtime.setImageSource(() => new Promise<string>((done) => (giveImage = done)));
        const saving = runtime.saveView();
        let read: () => void = () => {};
        const reading = new Promise<void>((done) => (read = done));
        const load = store.load.getMockImplementation();
        store.load.mockImplementation(async (viewId: string) => {
            if (viewId === "first") await reading;
            return load?.(viewId) ?? null;
        });
        const opening = runtime.openView("first");
        giveImage("data:image/png;base64,second");
        await saving;
        read();
        await opening;
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        await runtime.saveView();
        warn.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBe("data:image/png;base64,new");
    });

    test("a view opened while it is being saved takes its thumbnail as read after that save", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace, store } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,old");
        await runtime.saveView();
        // a save of "first" on its way while it is opened again
        let land: () => void = () => {};
        const landing = new Promise<void>((done) => (land = done));
        const save = store.save.getMockImplementation();
        store.save.mockImplementationOnce(async (viewId: string, view: unknown, graph?: ComputedGraph) => {
            await landing;
            await save?.(viewId, view, graph);
        });
        const saving = runtime.saveView();
        const load = store.load.getMockImplementation();
        store.load.mockImplementation(async (viewId: string) => {
            // saved from another tab once that save has landed, as the view is read
            if (viewId === "first")
                workspace.first = {
                    ...WorkspaceViewSchema.parse(workspace.first),
                    viewImage: "data:image/png;base64,new",
                };
            return load?.(viewId) ?? null;
        });
        const away = runtime.openView("second");
        const back = runtime.openView("first");
        land();
        await Promise.all([saving, away, back]);
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        await runtime.saveView();
        warn.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBe("data:image/png;base64,new");
    });

    test("a renamed view keeps its thumbnail when a save cannot take a new one", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const { runtime, workspace } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,first");
        await runtime.saveView();
        await runtime.renameView("first", "renamed");
        runtime.viewRenamed("first", "renamed");
        runtime.setImageSource(async () => {
            throw new Error("no canvas");
        });
        await runtime.saveView();
        warn.mockRestore();
        expect(WorkspaceViewSchema.parse(workspace.renamed).viewImage).toBe("data:image/png;base64,first");
    });

    test("a thumbnail that never comes does not hold up the save", async () => {
        vi.useFakeTimers();
        try {
            const { runtime, workspace, store } = await started();
            runtime.setImageSource(() => new Promise(() => {}));
            const saving = runtime.saveView();
            await vi.advanceTimersByTimeAsync(IMAGE_TIMEOUT_MS);
            await saving;
            expect(store.save).toHaveBeenCalledTimes(1);
            expect(WorkspaceViewSchema.parse(workspace.first).viewImage).toBeUndefined();
        } finally {
            vi.useRealTimers();
        }
    });

    test("a copy of the view has its thumbnail, and an empty new view has none", async () => {
        const { runtime, workspace, addView } = await started();
        runtime.setImageSource(async () => "data:image/png;base64,shown");
        runtime.addView();
        await addView()?.("copy", {}, true);
        expect(WorkspaceViewSchema.parse(workspace.copy).viewImage).toBe("data:image/png;base64,shown");
        runtime.addView();
        await addView()?.("empty", {}, false);
        expect(WorkspaceViewSchema.parse(workspace.empty).viewImage).toBeUndefined();
    });

    test("says a view was converted from the old layout once, however often it is opened", async () => {
        const { runtime, converted } = await started();
        const once = converted();
        await runtime.openView("second");
        await runtime.openView("first");
        await runtime.openView("second");
        // "first" was said as it started, "second" the first time it opened
        expect(converted()).toBe(once + 1);
    });

    test("a delete that finishes after another view was opened leaves that view shown", async () => {
        const { runtime, store, remove } = await started();
        const answer = deferred();
        store.remove.mockImplementationOnce(async () => {
            await answer.promise;
        });
        runtime.deleteView();
        const deleting = remove()?.();
        const opening = runtime.openView("linked");
        answer.resolve();
        await Promise.all([deleting, opening]);
        expect(runtime.snapshot().viewId).toBe("linked");
        expect(runtime.snapshot().availableViews).not.toContain("first");
    });

    test("a view opened again while its save is on its way opens as that save left it", async () => {
        const { runtime, store, converted } = await started();
        const answer = deferred();
        const save = store.save.getMockImplementation();
        store.save.mockImplementationOnce(async (viewId, view, graph) => {
            await answer.promise;
            await save?.(viewId, view, graph);
        });
        const before = converted();
        const saving = runtime.saveView();
        const away = runtime.openView("second");
        const back = runtime.openView("first");
        answer.resolve();
        await Promise.all([saving, away, back]);
        // "first" opens from the copy just saved, not converted again ("second", opened between, is dropped unshown)
        expect(converted()).toBe(before);
        expect(runtime.snapshot().viewId).toBe("first");
    });

    test("a derived datasource rebuild ends, and each chart is told of again, though a chart cannot give its settings", async () => {
        const warn = vi.spyOn(console, "warn").mockImplementation(() => {});
        const rebuilt: PaneView = {
            dataSources: { patches: {} },
            initialCharts: { patches: [chart("r1"), chart("r2")] },
            links: [],
        };
        const { runtime, replacePatches, all } = await started({ saved: { rebuilt }, first: "rebuilt", patches: true });
        // as a Viv chart whose viewer has not loaded yet
        vi.spyOn(Reflect.get(runtime, "registry").get("r1").chart, "getConfig").mockImplementation(() => {
            throw new TypeError("no viewer yet");
        });
        replacePatches();
        await until(() => all.some(({ type }) => type === "data-source-rebuilt"));
        warn.mockRestore();
        expect(all.find((event) => event.type === "data-source-rebuilt")).toMatchObject({ chartIds: ["r1", "r2"] });
        const changed = all.flatMap((event) => (event.type === "chart-changed" ? [event.chart.id] : []));
        expect(changed).toEqual(["r1", "r2"]);
    });

    test("a view that could not be opened cannot be copied, though an empty view can be made", async () => {
        const { runtime, store, notices, addView, saveAs } = setup({ workspace: { first: { version: 3 } } });
        await runtime.start();
        runtime.addView();
        await addView()?.("copy", {}, true);
        runtime.saveViewAs();
        await saveAs()?.("saved as");
        expect(store.save).not.toHaveBeenCalled();
        expect(notices.filter(({ message }) => message === FAILED_COPY)).toHaveLength(2);
        await addView()?.("empty", {}, false);
        expect(store.save).toHaveBeenCalledWith("empty", expect.anything(), undefined);
    });

    test("deletes the view shown and opens the next; with none left, offers to make one", async () => {
        const { runtime, remove, confirming, store, addView } = await started({
            saved: { first: VIEWS.first, second: VIEWS.second },
        });
        runtime.deleteView();
        expect(confirming()).toBe("first");
        await remove()?.();
        expect(store.remove).toHaveBeenCalledWith("first");
        expect(runtime.snapshot().viewId).toBe("second");
        expect(runtime.snapshot().availableViews).toEqual(["second"]);
        runtime.deleteView();
        await remove()?.();
        const snapshot = runtime.snapshot();
        expect(snapshot.viewId).toBe("");
        expect(snapshot.charts).toEqual([]);
        expect(snapshot.availableViews).toEqual([]);
        expect(addView()).toBeDefined();
    });

    test("a view only shown cannot be saved or deleted, and upload is not offered yet", async () => {
        const { runtime, store, notices } = await started({ editable: false });
        await runtime.saveView();
        runtime.deleteView();
        expect(store.save).not.toHaveBeenCalled();
        await runtime.openUpload();
        expect(notices).toEqual([expect.objectContaining({ type: "warning" })]);
    });
});

const EMPTY: WorkspaceLayout = { mode: "grid", grid: {}, tiling: null, hidden: {}, locked: [] };

function deferred() {
    let resolve = () => {};
    const promise = new Promise<void>((done) => (resolve = done));
    return { promise, resolve };
}

/** Waits for `condition`, a turn of the event loop at a time. */
async function until(condition: () => boolean) {
    for (let turns = 0; turns < 50 && !condition(); turns++) await new Promise((done) => setTimeout(done, 0));
    expect(condition()).toBe(true);
}
