import { observable, runInAction } from "mobx";
import { afterEach, beforeAll, describe, expect, test, vi } from "vitest";
import BaseChart, { type BaseConfig } from "@/charts/BaseChart";
import type { ChartHost } from "@/charts/chartHost";
import type { DataSource } from "@/charts/charts";
import { chartManagerProjectData } from "@/charts/projectData";
import { type DerivedDataSourceHost, ProjectComputed } from "@/computed/derivedDataSources";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { InputEnv } from "@/computed/inputs";
import type DataStore from "@/datastore/DataStore";
import type { ColumnProgressState } from "@/react/workspace/runtime/columnProgress";
import { type PaneView, parsePaneView, savedSize, savedTitle } from "@/react/workspace/runtime/paneView";
import { RegistryRuntime, type RegistryRuntimeHost } from "@/react/workspace/runtime/RegistryRuntime";
import type { RuntimeEvent, ViewSnapshot } from "@/react/workspace/types";
import { createStore } from "../datastore/dimensionHarness";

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
};

/** A runtime on two datasources, whose server has the views above (or `saved`). */
function setup({
    first = "first",
    galleryOnOpen = false,
    saved = VIEWS,
    ensure = async () => {},
    single = false,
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
    const dataSources = observable.array(
        single ? [record("cells", cells)] : [record("cells", cells), record("genes", genes)],
        { deep: false },
    );
    const derivedHost: DerivedDataSourceHost = {
        derivedDataStore: () => undefined,
        addDerivedDataSource: (dataStore) => runInAction(() => dataSources.push(record(dataStore.name, dataStore))),
        replaceDataStore: async () => {},
        removeDerivedDataSource: () => {},
    };
    computed = new ProjectComputed(new ComputedGraphRuntime(env), derivedHost);
    const base: Pick<ChartHost, "dataSources" | "columns"> = {
        dataSources: { get: (name) => dataSources.find((d) => d.name === name), all: () => dataSources },
        columns: { load: (_ds, _fields, onLoaded) => onLoaded(), ensure },
    };
    // as the server would give them: a fresh copy each time
    const server = JSON.stringify(saved);
    const load = vi.fn(async (viewId: string): Promise<unknown> => JSON.parse(server)[viewId] ?? null);
    const views = observable({ current: "", all: first === null ? [] : Object.keys(saved) });
    const notices: { message: string; type: string }[] = [];
    const calls: string[] = [];
    let addView: Parameters<RegistryRuntimeHost["openAddView"]>[2] | undefined;
    let addViewCurrent: readonly string[] = [];
    let addChart: Parameters<RegistryRuntimeHost["openAddChart"]>[1] | undefined;
    const host: RegistryRuntimeHost = {
        data: chartManagerProjectData({ dataSources, computed }),
        computed,
        base,
        editable: true,
        unavailable: [{ name: "spatial", schemaVersion: 9 }],
        views: {
            initial: first ?? undefined,
            galleryOnOpen,
            current: () => views.current,
            all: () => views.all,
            setCurrent: (viewId) => runInAction(() => (views.current = viewId)),
            setAll: (viewIds) => runInAction(() => (views.all = [...viewIds])),
            load,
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
        notify: (message, type) => notices.push({ message, type }),
        getTheme: () => "light",
        setTheme: (theme) => calls.push(`theme ${theme}`),
        openGallery: () => calls.push("gallery"),
        openAddChart: (_dataStore, add) => {
            addChart = add;
        },
        openAddView: (_sources, current, create) => {
            addView = create;
            addViewCurrent = current;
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
    };
}

/** A runtime with its first view open, and the events since. */
async function started(options?: Setup) {
    const context = setup(options);
    await context.runtime.start();
    context.events.length = 0;
    return context;
}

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

    test("a new view opens with the datasources chosen and no charts, and keeps its name when renamed", async () => {
        const { runtime, addView, load } = await started();
        runtime.addView();
        await addView()?.("fresh", { cells: false, genes: true }, false);
        let snapshot = runtime.snapshot();
        expect(snapshot.viewId).toBe("fresh");
        expect(snapshot.availableViews).toContain("fresh");
        expect(snapshot.charts).toEqual([]);
        expect(snapshot.panes).toEqual([]);
        runtime.viewRenamed("fresh", "renamed");
        await runtime.openView("first");
        await runtime.openView("renamed");
        snapshot = runtime.snapshot();
        expect(snapshot.viewId).toBe("renamed");
        expect(load).not.toHaveBeenCalledWith("renamed");
    });

    test("a cloned view has the charts of the view it copies", async () => {
        const { runtime, addView } = await started();
        runtime.addView();
        await addView()?.("clone", {}, true);
        expect(runtime.snapshot().charts.map(({ id }) => id)).toEqual(["a", "b"]);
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

    test("saving is off, and says so", async () => {
        const { runtime, notices } = await started();
        await runtime.saveView();
        runtime.saveViewAs();
        runtime.deleteView();
        await runtime.openUpload();
        expect(notices).toHaveLength(4);
        expect(new Set(notices.map(({ type }) => type))).toEqual(new Set(["warning"]));
    });
});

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
