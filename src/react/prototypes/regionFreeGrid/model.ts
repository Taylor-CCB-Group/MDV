/**
 * PROTOTYPE (analyses across regions, docs/design/analyses-across-regions.md): one patch grid that
 * names no region, drawn in every cell of a grid by region. Each cell in view pulls (node, its
 * region); the first pull of a region computes it, later ones reuse it. A view's pulls share one
 * budget: more than `askAbove` uncomputed regions at once ask first.
 *
 * Throwaway: it runs a private `ComputedGraphRuntime`, so nothing enters the project's graph or
 * its saves. Each region's run is a single-region patch grid node made from the template, which
 * stands in for decision 1's partition slot.
 */
import { action, makeObservable, observable, runInAction } from "mobx";
import { appInputEnv } from "@/computed/appInputEnv";
import type { ComputedNodeSpec } from "@/computed/computedSpec";
import { ComputedGraphRuntime } from "@/computed/graphRuntime";
import type { PatchGridResponse } from "@/computed/ops/patchGridCompute";
import type DataStore from "@/datastore/DataStore";
import { resolveAnalysisFrame } from "@/spatial_stats/crossPcf";

/** The render stack entry the region-free layer is drawn for, as any computed layer. */
export const REGION_FREE_ENTRY_ID = "computed:region_free_patch_grid";

export type TemplateParams = { size: number; minCells: number };
type Frame = { toAnalysis: readonly number[] };
export type RegionState = "not pulled" | "declined" | "queued" | "computing" | "done" | "stale" | "error";

const paramsKey = (p: TemplateParams) => `${p.size}/${p.minCells}`;

/** One region's run of the template: the only place a region is written into a spec. */
function regionSpec(ds: DataStore, region: string, p: TemplateParams): ComputedNodeSpec {
    const regionField = ds.regions?.region_field ?? "sample_id";
    const [x, y] = ds.regions?.position_fields ?? ["x", "y"];
    const table = `region_free_patches@${region}`;
    const column = (field: string, datatype: string) => ({ field, datatype });
    // the zod schema checks it; this literal is what a partitioned node's run would see
    const spec = {
        id: `region_free@${region}`,
        label: `Patch grid (region-free) for ${region}`,
        op: "patchGrid",
        opVersion: 1,
        inputs: {
            x: { kind: "column", datasource: ds.name, field: x },
            y: { kind: "column", datasource: ds.name, field: y },
            regionColumn: { kind: "column", datasource: ds.name, field: regionField },
            frame: { kind: "frame", datasource: ds.name, region },
        },
        params: { size: p.size, minCells: p.minCells, region },
        output: {
            kind: "element",
            elementType: "shapes",
            name: table,
            coordinates: { datasource: ds.name, region },
            table: {
                name: table,
                key: "patch_id",
                columns: [
                    column("patch_id", "unique"),
                    column("sample", "text"),
                    ...["x0", "y0", "x1", "y1", "cx", "cy"].map((f) => column(f, "double")),
                    column("edge", "integer"),
                    column("n_cells", "integer"),
                ],
            },
        },
    };
    return spec as ComputedNodeSpec;
}

export class RegionFreeGrid {
    params: TemplateParams = { size: 214, minCells: 10 };
    /** A param edit waiting for the go-ahead, when it would recompute more than `askAbove`. */
    proposed: TemplateParams | undefined = undefined;
    askAbove = 3;
    /** Regions in view that would compute and are waiting for the go-ahead. */
    pendingAsk: string[] = [];
    /** Regions whose cells are in view right now, across every grid that draws the layer. */
    inView: string[] = [];
    /** What each region's cell is waiting for or showing. */
    states = observable.map<string, RegionState>();
    log: string[] = [];
    /** Bumped when a run settles, so the layers re-read the results. */
    version = 0;

    readonly runtime = new ComputedGraphRuntime(appInputEnv);
    private readonly released = new Map<string, () => void>();
    /** (params, region) pairs computed at least once: pulling them again costs nothing. */
    private readonly computed = new Set<string>();
    private readonly declined = new Set<string>();
    readonly frames = observable.map<string, Frame>();
    private dataStore: DataStore | undefined;
    private disposers: (() => void)[] = [];

    constructor() {
        makeObservable(this, {
            params: observable.ref,
            proposed: observable.ref,
            askAbove: observable,
            pendingAsk: observable.ref,
            inView: observable.ref,
            log: observable.ref,
            version: observable,
            setInView: action,
            confirmAsk: action,
            dismissAsk: action,
            proposeParams: action,
        });
    }

    private say(line: string) {
        this.log = [`${new Date().toLocaleTimeString()} ${line}`, ...this.log].slice(0, 30);
    }

    private isComputed(region: string, p = this.params) {
        return this.computed.has(`${paramsKey(p)}|${region}`);
    }

    /**
     * The view's cells in view. Computed regions are pulled at once; uncomputed ones too while
     * they're within the budget, else they wait for the ask. Regions out of view are released
     * (they keep their result).
     */
    setInView(dataStore: DataStore, regions: readonly string[]) {
        this.dataStore = dataStore;
        const next = [...new Set(regions)].sort();
        if (next.join("\0") === this.inView.join("\0")) return;
        this.inView = next;
        const wanted = new Set(next);
        for (const [region, release] of this.released) {
            if (wanted.has(region)) continue;
            release();
            this.released.delete(region);
            if (this.states.get(region) !== "done") this.states.set(region, "not pulled");
        }
        const fresh: string[] = [];
        for (const region of next) {
            if (this.released.has(region)) continue;
            if (this.isComputed(region)) this.pull(region);
            else if (!this.declined.has(`${paramsKey(this.params)}|${region}`)) fresh.push(region);
            else this.states.set(region, "declined");
        }
        // the budget counts every uncomputed pull of the view at once, not each cell alone
        const computing = [...this.released.keys()].filter((r) => !this.isComputed(r)).length;
        if (fresh.length + computing <= this.askAbove) {
            for (const region of fresh) this.pull(region);
            this.pendingAsk = [];
        } else {
            for (const region of fresh) this.states.set(region, "queued");
            this.pendingAsk = fresh;
        }
    }

    confirmAsk() {
        if (this.proposed) {
            this.applyParams(this.proposed);
            this.proposed = undefined;
            return;
        }
        this.say(`computing ${this.pendingAsk.length} regions in view (asked first)`);
        for (const region of this.pendingAsk) this.pull(region);
        this.pendingAsk = [];
    }

    dismissAsk() {
        if (this.proposed) {
            this.say("param edit not applied: the regions in view keep their results");
            this.proposed = undefined;
            return;
        }
        for (const region of this.pendingAsk) {
            this.declined.add(`${paramsKey(this.params)}|${region}`);
            this.states.set(region, "declined");
        }
        this.say(`left ${this.pendingAsk.length} regions in view uncomputed`);
        this.pendingAsk = [];
    }

    /** A param edit: one for every region. Only those in view recompute, and many ask first. */
    proposeParams(p: TemplateParams) {
        const recompute = [...this.released.keys()].filter((r) => !this.isComputed(r, p));
        if (recompute.length > this.askAbove) {
            this.proposed = p;
            return;
        }
        this.applyParams(p);
    }

    private applyParams(p: TemplateParams) {
        this.params = p;
        this.declined.clear();
        const ds = this.dataStore;
        if (!ds) return;
        this.say(`patch size ${p.size} µm: ${this.released.size} regions in view recompute; the rest when pulled`);
        // every region's run takes the new params; only observed ones recompute (stale meanwhile)
        for (const spec of this.runtime.graph.nodes) {
            const region = String(spec.params.region);
            this.runtime.setParams(spec.id, { ...spec.params, size: p.size, minCells: p.minCells });
            if (this.released.has(region) && !this.isComputed(region)) {
                this.states.set(region, "stale");
                this.watch(region);
            }
        }
        // a region queued under the old params is asked for again under the new ones
        const inView = this.inView;
        this.inView = [];
        this.setInView(ds, inView);
    }

    private pull(region: string) {
        const ds = this.dataStore;
        if (!ds || this.released.has(region)) return;
        const spec = regionSpec(ds, region, this.params);
        if (!this.runtime.spec(spec.id)) this.runtime.addNode(spec);
        const release = this.runtime.observe(spec.id);
        this.released.set(region, release);
        if (!this.frames.has(region)) {
            resolveAnalysisFrame(ds, region).then(
                (frame) => runInAction(() => this.frames.set(region, frame)),
                (e) => this.say(`no frame for ${region}: ${e}`),
            );
        }
        this.states.set(region, this.isComputed(region) ? "done" : "computing");
        if (!this.isComputed(region)) this.watch(region);
    }

    /** Follow a region's run until it settles under the current params. */
    private watch(region: string) {
        const run = this.runtime.run(`region_free@${region}`);
        if (!run) return;
        const t0 = performance.now();
        // after a param edit the run still holds its old result for a moment: wait for a new key
        const startKey = run.result ? run.key?.key : undefined;
        // follow the run until it settles under the params it was pulled with
        const watch = setInterval(() => {
            if (!this.released.has(region)) return clearInterval(watch);
            const unchanged = startKey !== undefined && run.key?.key === startKey && run.status !== "error";
            if (run.status === "running" || run.status === "idle" || unchanged) {
                runInAction(() => this.states.set(region, run.result ? "stale" : "computing"));
                return;
            }
            clearInterval(watch);
            runInAction(() => {
                if (run.status === "error") {
                    this.states.set(region, "error");
                    this.say(`${region}: ${run.error}`);
                } else {
                    if (!this.isComputed(region)) {
                        const n = (run.result as PatchGridResponse | undefined)?.size ?? 0;
                        this.say(`computed ${region}: ${n} patches in ${Math.round(performance.now() - t0)} ms`);
                    }
                    this.computed.add(`${paramsKey(this.params)}|${region}`);
                    this.states.set(region, "done");
                }
                this.version++;
            });
        }, 100);
        this.disposers.push(() => clearInterval(watch));
    }

    /** A region's patches, while it has a result (stale ones too, until the new one lands). */
    result(region: string): { result: PatchGridResponse; stale: boolean } | undefined {
        void this.version;
        const run = this.runtime.run(`region_free@${region}`);
        const result = run?.result as PatchGridResponse | undefined;
        if (!result) return undefined;
        return { result, stale: run?.status === "running" || this.states.get(region) === "stale" };
    }

    counts() {
        const counts: Partial<Record<RegionState, number>> = {};
        for (const region of this.inView) {
            const s = this.states.get(region) ?? "not pulled";
            counts[s] = (counts[s] ?? 0) + 1;
        }
        return counts;
    }

    dispose() {
        for (const d of this.disposers) d();
        for (const release of this.released.values()) release();
        this.released.clear();
        this.runtime.dispose();
    }
}

/** The one prototype instance, while `?regionfree` is on. */
export const regionFree = observable.box<RegionFreeGrid | undefined>(undefined, { deep: false });
