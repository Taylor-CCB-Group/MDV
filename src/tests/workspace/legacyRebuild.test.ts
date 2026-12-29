import { makeObservable, observable, runInAction } from "mobx";
import { describe, expect, test, vi } from "vitest";
import type ChartManager from "@/charts/ChartManager";
import { type ReplaceableDataSource, replaceDataStore } from "@/charts/dataStoreReplacement";
import { FailedCharts } from "@/charts/viewChartConfigs";
import type DataStore from "@/datastore/DataStore";
import { LegacyChartAdapter } from "@/react/workspace/legacy/LegacyChartAdapter";
import { WorkspaceNotices } from "@/react/workspace/notices";
import type { RuntimeEvent } from "@/react/workspace/types";
import { createStore } from "../datastore/dimensionHarness";

/**
 * Replacing a derived datasource's store (#736) under charts hosted in cards: the cards hear that their
 * charts are rebuilding, then which came back, and the rebuilt charts can be hosted again.
 */

const store = (rows: number): DataStore =>
    createStore(rows, [{ field: "v", datatype: "double", data: Array.from({ length: rows }, (_, i) => i) }]);

function fakeChart(id: string, dsName: string) {
    const div = document.createElement("div");
    document.body.append(div);
    // what the adapter sets on a chart while it is hosted
    const hosted: {
        paneGeometry?: { position: [number, number]; size?: [number, number] };
        onFullscreenExit?: () => void;
    } = {};
    const observable: { toolHost?: HTMLElement } = {};
    return {
        ...hosted,
        div,
        config: { id, type: "table", title: id, size: [200, 100] },
        observable,
        resetButton: document.createElement("span"),
        dsName,
        getConfig() {
            return JSON.parse(JSON.stringify(this.config));
        },
        getDiv: () => div,
        remove: vi.fn(),
        setSize: vi.fn(),
    };
}
type FakeChart = ReturnType<typeof fakeChart>;

function setup(failing = new Set<string>()) {
    // a derived datasource, as ChartManager registers one: the only kind whose store is replaced
    const patches: ReplaceableDataSource & { derived: true } = { name: "patches", dataStore: store(2), derived: true };
    makeObservable(patches, { dataStore: observable.ref });
    const cells: ReplaceableDataSource = { name: "cells", dataStore: store(2) };
    const charts: Record<string, { chart: FakeChart; dataSource: ReplaceableDataSource }> = {
        a: { chart: fakeChart("a", "patches"), dataSource: patches },
        b: { chart: fakeChart("b", "patches"), dataSource: patches },
        c: { chart: fakeChart("c", "cells"), dataSource: cells },
    };
    const failedCharts = new FailedCharts();
    const built: { id: string; store: DataStore; position: unknown }[] = [];
    const dsIndex: Record<string, ReplaceableDataSource> = { patches, cells };
    const cm = {
        config: {},
        // observable as ChartManager keeps it, so a datasource added later is seen
        dataSources: observable.array<ReplaceableDataSource & { derived?: boolean }>([patches, cells], { deep: false }),
        dsIndex,
        charts,
        failedCharts,
        viewData: { dataSources: { patches: {}, cells: {} }, links: [] },
        viewManager: { current_view: "v", all_views: ["v"], checkAndChangeView: vi.fn() },
        addListener: vi.fn(),
        createInfoAlert: vi.fn(),
        _attachDataStore: vi.fn(),
        _setUpLink: vi.fn(),
        removeFailedChart: (id: string) => failedCharts.take(id),
        // as ChartManager does: a chart that fails to build is kept aside with its config
        addChart: vi.fn(async (dsName: string, config: Record<string, unknown>) => {
            const id = String(config.id);
            const dataSource = cm.dsIndex[dsName];
            built.push({ id, store: dataSource.dataStore, position: config.position });
            if (failing.has(id)) {
                failedCharts.add(dsName, config);
                return;
            }
            charts[id] = { chart: fakeChart(id, dsName), dataSource };
        }),
    };
    // the fake has only what the adapter and replaceDataStore use
    const adapter = new LegacyChartAdapter(cm as unknown as ChartManager, new WorkspaceNotices());
    const events: RuntimeEvent[] = [];
    adapter.subscribe((event) => events.push(event));
    adapter.snapshot();
    return { cm, adapter, events, built, charts, patches, failing };
}

const settled = () => new Promise((resolve) => setTimeout(resolve, 0));

describe("LegacyChartAdapter: replacing a store under hosted cards", () => {
    test("cards hear that their charts are rebuilding, then that they are back, and host the new charts", async () => {
        const { cm, adapter, events, built, charts } = setup();
        const slot = document.createElement("div");
        const old = charts.a.chart;
        old.div.style.left = "40px";
        Object.defineProperty(old.div, "offsetLeft", { value: 40 });
        Object.defineProperty(old.div, "offsetTop", { value: 50 });
        const hosted = adapter.hostChart("a", slot);
        expect(slot.contains(old.div)).toBe(true);

        const next = store(5);
        const done = replaceDataStore(cm, "patches", next);
        expect(events).toContainEqual({ type: "data-source-rebuilding", dataSource: "patches" });
        // the card lets go of the old chart, as it unmounts its body to show that it is rebuilding
        hosted.release();
        await done;
        await settled();

        expect(events).toContainEqual({ type: "data-source-rebuilt", dataSource: "patches", chartIds: ["a", "b"] });
        expect(built.map(({ id, store }) => [id, store === next])).toEqual([
            ["a", true],
            ["b", true],
        ]);
        // rebuilt where its pane had it, not where its card did
        expect(built[0].position).toEqual([40, 50]);
        const rebuilt = charts.a.chart;
        expect(rebuilt).not.toBe(old);
        adapter.hostChart("a", slot);
        expect(slot.contains(rebuilt.div)).toBe(true);
    });

    test("a chart that fails to rebuild is reported, and can be retried or removed", async () => {
        const failing = new Set(["b"]);
        const { cm, adapter, events, charts } = setup(failing);
        await replaceDataStore(cm, "patches", store(3));
        await settled();
        expect(events).toContainEqual({ type: "data-source-rebuilt", dataSource: "patches", chartIds: ["a"] });

        failing.clear();
        await adapter.retryChart("b");
        expect(charts.b).toBeDefined();
        expect(events.at(-1)).toEqual({ type: "data-source-rebuilt", dataSource: "patches", chartIds: ["a", "b"] });

        failing.add("a");
        await replaceDataStore(cm, "patches", store(4));
        await settled();
        adapter.deleteChart("a");
        expect(events.at(-1)).toEqual({ type: "chart-removed", chartId: "a" });
        expect(cm.failedCharts.take("a")).toBeUndefined();
    });

    test("a store that cannot be replaced is not watched", async () => {
        const { cm, events } = setup();
        await replaceDataStore(cm, "cells", store(3));
        await settled();
        expect(events.filter(({ type }) => type.startsWith("data-source-"))).toEqual([]);
    });

    test("a datasource registered after the workspace opened is reported and summarised", () => {
        const { cm, adapter, events } = setup();
        const tiles: ReplaceableDataSource & { derived: true } = { name: "tiles", dataStore: store(4), derived: true };
        runInAction(() => cm.dataSources.push(tiles));
        expect(events).toEqual([{ type: "data-changed" }]);
        expect(adapter.dataSourceSummaries().map(({ name }) => name)).toEqual(["patches", "cells", "tiles"]);
    });
});
