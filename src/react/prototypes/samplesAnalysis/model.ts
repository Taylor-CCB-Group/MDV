/**
 * PROTOTYPE (analyses across regions, docs/design/analyses-across-regions.md) — throwaway.
 *
 * The pull model the design proposes, in memory, over a live project:
 * - one analysis spans every sample (a SpatialData store + coordinate system; here one region key each);
 * - the unit of pull, run and cache is (analysis, sample), counted per puller;
 * - nothing runs unless pulled; a pull of more than `askAbove` uncached samples waits for "compute all";
 * - runs are queued one at a time, as GPU zonal statistics would be, with a simulated cost per sample.
 *
 * The per-sample analysis is real but small: a patch grid over the sample's cells, each patch's mean
 * of a few genes, and an anchor screen (Spearman ρ of the anchor gene against each feature over the
 * sample's patches, with a within-sample permutation p). The simulated delay stands in for zonal
 * statistics on images, which this project's per-slide stores make slow to try here.
 */
import { action, computed, makeObservable, observable, runInAction } from "mobx";
import type ChartManager from "@/charts/ChartManager";
import { loadColumn } from "@/dataloaders/DataLoaderUtil";
import type DataStore from "@/datastore/DataStore";

export type SampleStatus = "not pulled" | "stale" | "waiting to ask" | "queued" | "computing" | "done" | "failed";

/** One sample's screen: a value per feature for each measure, as a features × {rho, p, n} block. */
export type SampleResult = {
    patches: number;
    cells: number;
    rho: Float64Array;
    p: Float64Array;
    n: Float64Array;
    ms: number;
};

export type Sample = {
    key: string;
    label: string;
    file: string;
    cs: string;
    cells: number;
};

export type Params = { size: number; minCells: number; anchor: string; permutations: number };

const PREFERRED_GENES = [
    "COL2A1",
    "ACAN",
    "SOX9",
    "COL10A1",
    "MMP13",
    "COL1A1",
    "PTPRC",
    "CD68",
    "VEGFA",
    "MKI67",
    "PECAM1",
    "ACTA2",
    "SPP1",
    "COL3A1",
];

/** A spatial datasource with several regions: the cells the analysis runs over. */
export function findCells(cm: ChartManager): DataStore | undefined {
    for (const { dataStore } of cm.dataSources) {
        const r = dataStore.regions;
        if (r?.all_regions && Object.keys(r.all_regions).length > 1 && r.position_fields && r.region_field)
            return dataStore;
    }
    return undefined;
}

function mulberry32(seed: number) {
    let a = seed >>> 0;
    return () => {
        a = (a + 0x6d2b79f5) >>> 0;
        let t = a;
        t = Math.imul(t ^ (t >>> 15), t | 1);
        t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
}

function hash(s: string) {
    let h = 2166136261;
    for (let i = 0; i < s.length; i++) h = Math.imul(h ^ s.charCodeAt(i), 16777619);
    return h >>> 0;
}

function ranks(v: Float64Array): Float64Array {
    const idx = Array.from(v.keys()).sort((a, b) => v[a] - v[b]);
    const r = new Float64Array(v.length);
    for (let i = 0; i < idx.length; ) {
        let j = i;
        while (j + 1 < idx.length && v[idx[j + 1]] === v[idx[i]]) j++;
        const rank = (i + j) / 2;
        for (let k = i; k <= j; k++) r[idx[k]] = rank;
        i = j + 1;
    }
    return r;
}

function pearson(a: Float64Array, b: Float64Array) {
    const n = a.length;
    let ma = 0;
    let mb = 0;
    for (let i = 0; i < n; i++) {
        ma += a[i];
        mb += b[i];
    }
    ma /= n;
    mb /= n;
    let sab = 0;
    let saa = 0;
    let sbb = 0;
    for (let i = 0; i < n; i++) {
        const da = a[i] - ma;
        const db = b[i] - mb;
        sab += da * db;
        saa += da * da;
        sbb += db * db;
    }
    return saa > 0 && sbb > 0 ? sab / Math.sqrt(saa * sbb) : Number.NaN;
}

export class SamplesAnalysis {
    samples: Sample[] = [];
    features: string[] = [];
    params: Params = { size: 300, minCells: 20, anchor: "", permutations: 199 };
    /** Pull more than this many uncached samples at once only after asking. */
    askAbove = 3;
    /** Simulated cost per sample, ms: the stand-in for zonal statistics. */
    simulatedMs = 1200;
    status = new Map<string, SampleStatus>();
    errors = new Map<string, string>();
    /** Results by `<params key>|<sample>`: switching params back is free. */
    cache = new Map<string, SampleResult>();
    /** Who pulls each sample: `<puller>` ids. */
    pulledBy = new Map<string, Set<string>>();
    /** A pull that would compute more than `askAbove` samples, waiting for "compute all". */
    pendingAsk: { by: string; samples: string[] } | undefined = undefined;
    log: string[] = [];
    ready = false;
    loadError: string | undefined = undefined;

    private queue: string[] = [];
    private running = false;
    private data: { x: Float32Array | number[]; y: Float32Array | number[]; codes: ArrayLike<number> } | undefined;
    private regionCodes = new Map<string, number>();
    private featureData = new Map<string, ArrayLike<number>>();

    constructor(
        private readonly cm: ChartManager,
        readonly cells: DataStore,
    ) {
        makeObservable<SamplesAnalysis, "setStatus" | "note">(this, {
            samples: observable.ref,
            features: observable.ref,
            params: observable.ref,
            askAbove: observable,
            simulatedMs: observable,
            status: observable,
            errors: observable,
            cache: observable.shallow,
            pulledBy: observable,
            pendingAsk: observable.ref,
            log: observable.ref,
            ready: observable,
            loadError: observable,
            paramsKey: computed,
            setStatus: action,
            note: action,
            pull: action,
            release: action,
            confirmAsk: action,
            dismissAsk: action,
            setParams: action,
        });
        void this.init();
    }

    get paramsKey() {
        const p = this.params;
        return `${p.size}|${p.minCells}|${p.anchor}|${p.permutations}`;
    }

    result(sample: string): SampleResult | undefined {
        return this.cache.get(`${this.paramsKey}|${sample}`);
    }

    private note(line: string) {
        this.log = [`${new Date().toLocaleTimeString()} ${line}`, ...this.log].slice(0, 40);
    }

    private setStatus(sample: string, s: SampleStatus, error?: string) {
        this.status.set(sample, s);
        if (error) this.errors.set(sample, error);
        else this.errors.delete(sample);
    }

    private async init() {
        try {
            const ds = this.cells;
            const r = ds.regions!;
            const [xf, yf] = r.position_fields as [string, string];
            const regionField = r.region_field as string;
            const [x, y, region] = await Promise.all([
                loadColumn(ds.name, xf),
                loadColumn(ds.name, yf),
                loadColumn(ds.name, regionField),
            ]);
            const values = (region.values ?? []) as string[];
            for (const [i, v] of values.entries()) this.regionCodes.set(v, i);
            const counts = new Map<number, number>();
            const codes = region.data as ArrayLike<number>;
            for (let i = 0; i < codes.length; i++) counts.set(codes[i], (counts.get(codes[i]) ?? 0) + 1);
            const samples: Sample[] = Object.entries(r.all_regions as Record<string, any>).map(([key, entry]) => ({
                key,
                label: key.replace(/\.zarr(\.zip)?_.*$/, ""),
                file: entry?.spatial?.file ?? "",
                cs: entry?.spatial?.coordinate_system ?? "global",
                cells: counts.get(this.regionCodes.get(key) ?? -1) ?? 0,
            }));
            this.data = { x: x.data as Float32Array, y: y.data as Float32Array, codes };
            const features = await this.loadFeatures();
            runInAction(() => {
                this.samples = samples;
                this.features = features;
                this.params = { ...this.params, anchor: features[0] };
                for (const s of samples) this.status.set(s.key, "not pulled");
                this.ready = true;
            });
            this.note(`ready: ${samples.length} samples, ${features.length} features, nothing computed`);
        } catch (e) {
            runInAction(() => {
                this.loadError = e instanceof Error ? e.message : String(e);
            });
        }
    }

    /** A few genes from the rows-as-columns link, loaded once as cell columns. */
    private async loadFeatures(): Promise<string[]> {
        const ds = this.cells;
        const links = (ds as any).links ?? {};
        const out: string[] = [];
        for (const [linked, link] of Object.entries<any>(links)) {
            const rac = link.rows_as_columns;
            if (!rac) continue;
            const sg = Object.keys(rac.subgroups ?? {})[0];
            const genes = this.cm.getDataSource(linked);
            const names = await loadColumn(linked, rac.name_column);
            const all: string[] = [];
            for (let i = 0; i < genes.size; i++) all.push(String(names.values?.[names.data[i]] ?? names.data[i]));
            const picked = PREFERRED_GENES.filter((g) => all.includes(g));
            for (const g of all) if (picked.length < 10 && !picked.includes(g)) picked.push(g);
            for (const g of picked) {
                const field = `${sg}|${g}|${all.indexOf(g)}`;
                ds.addColumnFromField(field);
                const c = await loadColumn(ds.name, field);
                this.featureData.set(g, c.data as ArrayLike<number>);
                out.push(g);
            }
            break;
        }
        for (const f of ["transcript_counts", "cell_area"]) {
            if (!ds.columnIndex[f]) continue;
            const c = await loadColumn(ds.name, f);
            this.featureData.set(f, c.data as ArrayLike<number>);
            out.push(f);
        }
        return out;
    }

    /** Ask for samples on behalf of `by`; replaces what `by` pulled before. */
    pull(by: string, samples: string[]) {
        const want = new Set(samples);
        for (const [s, set] of this.pulledBy) if (set.has(by) && !want.has(s)) set.delete(by);
        const uncached = samples.filter((s) => !this.result(s) && this.status.get(s) !== "computing");
        const fresh = uncached.filter((s) => !this.queue.includes(s));
        if (fresh.length > this.askAbove) {
            this.pendingAsk = { by, samples };
            for (const s of fresh) if (this.status.get(s) === "not pulled") this.setStatus(s, "waiting to ask");
            this.note(`${by} wants ${fresh.length} uncached samples: asking first`);
            return;
        }
        this.apply(by, samples);
    }

    private apply(by: string, samples: string[]) {
        for (const s of samples) {
            // the map converts a Set into an observable one: add to the one it holds
            if (!this.pulledBy.has(s)) this.pulledBy.set(s, new Set());
            this.pulledBy.get(s)!.add(by);
            if (this.result(s)) this.setStatus(s, "done");
            else if (!this.queue.includes(s) && this.status.get(s) !== "computing") {
                this.queue.push(s);
                this.setStatus(s, "queued");
            }
        }
        this.drop();
        void this.drain();
    }

    release(by: string) {
        for (const set of this.pulledBy.values()) set.delete(by);
        if (this.pendingAsk?.by === by) this.dismissAsk();
        this.drop();
    }

    confirmAsk() {
        const ask = this.pendingAsk;
        if (!ask) return;
        this.pendingAsk = undefined;
        this.note(`compute all: ${ask.samples.length} samples for ${ask.by}`);
        if (ask.by === "param edit") {
            for (const s of ask.samples) {
                this.queue.push(s);
                this.setStatus(s, "queued");
            }
            void this.drain();
            return;
        }
        this.apply(ask.by, ask.samples);
    }

    dismissAsk() {
        const edit = this.pendingAsk?.by === "param edit";
        this.pendingAsk = undefined;
        for (const [s, st] of this.status)
            if (st === "waiting to ask") this.setStatus(s, edit ? "stale" : "not pulled");
    }

    /** Queued samples nothing pulls any more leave the queue. */
    private drop() {
        this.queue = this.queue.filter((s) => {
            const keep = (this.pulledBy.get(s)?.size ?? 0) > 0;
            if (!keep) this.setStatus(s, "not pulled");
            return keep;
        });
    }

    setParams(patch: Partial<Params>) {
        this.params = { ...this.params, ...patch };
        this.note(`params ${this.paramsKey}: every sample stale, pulled ones recompute`);
        this.queue = [];
        const stale: string[] = [];
        for (const s of this.samples) {
            const pulled = (this.pulledBy.get(s.key)?.size ?? 0) > 0;
            if (this.result(s.key)) this.setStatus(s.key, "done");
            else if (pulled) stale.push(s.key);
            else this.setStatus(s.key, "not pulled");
        }
        // an edit that would recompute many pulled samples asks too (decision 4)
        if (stale.length > this.askAbove) {
            this.pendingAsk = { by: "param edit", samples: stale };
            for (const s of stale) this.setStatus(s, "waiting to ask");
            this.note(`param edit makes ${stale.length} pulled samples stale: asking first`);
            return;
        }
        for (const s of stale) {
            this.queue.push(s);
            this.setStatus(s, "queued");
        }
        void this.drain();
    }

    private async drain() {
        if (this.running) return;
        this.running = true;
        try {
            while (this.queue.length) {
                const s = this.queue.shift()!;
                const key = this.paramsKey;
                this.setStatus(s, "computing");
                const t0 = performance.now();
                try {
                    await new Promise((r) => setTimeout(r, this.simulatedMs));
                    const result = this.compute(s);
                    result.ms = performance.now() - t0;
                    runInAction(() => this.cache.set(`${key}|${s}`, result));
                    this.setStatus(s, key === this.paramsKey ? "done" : "not pulled");
                    this.note(`computed ${s.replace(/\.zarr.*$/, "")} (${result.patches} patches)`);
                } catch (e) {
                    this.setStatus(s, "failed", e instanceof Error ? e.message : String(e));
                }
                // params changed while it ran: requeue if still pulled
                if (key !== this.paramsKey && (this.pulledBy.get(s)?.size ?? 0) > 0 && !this.result(s)) {
                    this.queue.push(s);
                    this.setStatus(s, "queued");
                }
            }
        } finally {
            this.running = false;
        }
    }

    private compute(sample: string): SampleResult {
        const d = this.data;
        if (!d) throw new Error("not loaded");
        const code = this.regionCodes.get(sample);
        if (code === undefined) throw new Error(`no cells in ${sample}`);
        const { size, minCells, anchor, permutations } = this.params;
        const nF = this.features.length;
        const patches = new Map<string, { n: number; sums: Float64Array }>();
        let cells = 0;
        for (let i = 0; i < d.codes.length; i++) {
            if (d.codes[i] !== code) continue;
            cells++;
            const k = `${Math.floor(d.x[i] / size)},${Math.floor(d.y[i] / size)}`;
            let p = patches.get(k);
            if (!p) {
                p = { n: 0, sums: new Float64Array(nF) };
                patches.set(k, p);
            }
            p.n++;
            for (let f = 0; f < nF; f++) p.sums[f] += Number(this.featureData.get(this.features[f])![i]) || 0;
        }
        const kept = [...patches.values()].filter((p) => p.n >= minCells);
        const col = (f: number) => Float64Array.from(kept, (p) => p.sums[f] / p.n);
        const a = this.features.indexOf(anchor);
        const ra = ranks(col(a));
        const rng = mulberry32(hash(sample));
        const rho = new Float64Array(nF);
        const p = new Float64Array(nF);
        const n = new Float64Array(nF).fill(kept.length);
        const shuffled = Float64Array.from(ra);
        for (let f = 0; f < nF; f++) {
            const rf = ranks(col(f));
            rho[f] = pearson(ra, rf);
            let extreme = 0;
            for (let k = 0; k < permutations; k++) {
                for (let i = shuffled.length - 1; i > 0; i--) {
                    const j = Math.floor(rng() * (i + 1));
                    [shuffled[i], shuffled[j]] = [shuffled[j], shuffled[i]];
                }
                if (Math.abs(pearson(shuffled, rf)) >= Math.abs(rho[f])) extreme++;
            }
            p[f] = (extreme + 1) / (permutations + 1);
        }
        return { patches: kept.length, cells, rho, p, n, ms: 0 };
    }
}
