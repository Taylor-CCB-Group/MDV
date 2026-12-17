import { action, comparer, makeObservable, observable, reaction } from "mobx";
import type { ProjectComputed } from "./derivedDataSources";
import { specKey } from "./executor";

/** Above this much estimated time for the samples in view, a view asks before pulling them. */
export const DEFAULT_PULL_LIMIT_MS = 10_000;

/**
 * Samples a view computes at once. Each CPU run has a worker of its own, so more at once would
 * contend for cores (and make each run's time, which the estimate is made from, say less).
 */
export const DEFAULT_CONCURRENT_PULLS = 4;

/** A partitioned table and the samples a view shows of it, in the order they are shown. */
export type WantedSamples = { table: string; samples: readonly string[] };

/** What a view would pull if the user says so. */
export type PullAsk = {
    /** Samples in view not computed for the tables' current params. */
    samples: number;
    /** Estimated time for them, ms, at the view's concurrency, from the samples computed so far. */
    estimateMs: number;
    tables: string[];
    /** The user said "not now": the ask stays, quietly, until the params change. */
    declined: boolean;
};

type Plan = {
    pull: string[];
    /** Samples newly granted: pulled until they leave the view, whatever later estimates say. */
    grant: [string, string][];
    ask: PullAsk | undefined;
    /** The approval keys of the tables the ask is about: what a go-ahead or "not now" answers. */
    askKeys: string[];
};

const pullKey = (table: string, sample: string) => `${table}\0${sample}`;

/**
 * What one view pulls of partitioned tables: the samples it shows, within a budget
 * (docs/design/analyses-across-regions.md, decision 4: nothing pulls beyond what is on screen
 * without asking, and the budget counts per view).
 *
 * - A sample already computed for the current params is pulled at once: it costs nothing.
 * - Otherwise its cost is estimated from the table's samples computed so far. Until one has
 *   been, the first sample in view is pulled alone, to measure.
 * - Above `limitMs` in all (at `concurrency` samples at a time), the view asks (`ask`). A
 *   go-ahead (`confirm`) covers the tables the ask names, and holds for this view and these params
 *   while it scrolls; an edit to the params or to the samples in scope asks again, and so does
 *   another view (`resetApprovals`). Samples on screen are released while an edit asks, so their old rows
 *   stay, marked out of date, rather than every sample recomputing unasked.
 * - A sample granted for some params stays granted while it is in view and they are unchanged,
 *   even if the estimate rises as samples come in: a run is never withdrawn half way.
 * - At most `concurrency` samples compute at once, in the order the view gives them.
 * - Until the view knows what is in it (`visibilityKnown`), it grants nothing new.
 */
export class SamplePulls {
    ask: PullAsk | undefined = undefined;
    private wanted: readonly WantedSamples[] = [];
    private visibilityKnown = true;
    /** Approved tables at their params: `table\0specKey…`. */
    private readonly approved = observable.set<string>();
    private readonly declined = observable.set<string>();
    /** Each granted sample's approval key when it was granted: a grant is for those params. */
    private readonly granted = observable.map<string, string>();
    private readonly pulls = new Map<string, () => void>();
    private askKeys: string[] = [];
    private readonly stop: () => void;

    constructor(
        private readonly computed: ProjectComputed,
        readonly limitMs = DEFAULT_PULL_LIMIT_MS,
        readonly concurrency = DEFAULT_CONCURRENT_PULLS,
    ) {
        makeObservable<SamplePulls, "wanted" | "visibilityKnown" | "setAsk" | "grant">(this, {
            ask: observable.ref,
            wanted: observable.ref,
            visibilityKnown: observable,
            set: action,
            confirm: action,
            dismiss: action,
            resetApprovals: action,
            setAsk: action,
            grant: action,
        });
        this.stop = reaction(
            () => this.plan(),
            (plan) => this.apply(plan),
            { fireImmediately: true, equals: comparer.structural },
        );
    }

    /** The samples the view shows now, by table; `visibilityKnown` false while it can't yet tell. */
    set(wanted: readonly WantedSamples[], visibilityKnown = true) {
        if (!comparer.structural(wanted, this.wanted)) this.wanted = wanted;
        this.visibilityKnown = visibilityKnown;
    }

    /**
     * Go ahead: pull the samples in view of the tables the ask names, for these params, now and as
     * the view scrolls. A table still measuring its first sample is not covered: it asks once known.
     */
    confirm() {
        for (const k of this.askKeys) this.approved.add(k);
    }

    /** Not now: keep what is pulled, and ask quietly until the params change. */
    dismiss() {
        for (const k of this.askKeys) this.declined.add(k);
    }

    /**
     * Another view: forget the go-aheads and "not now"s given so far, so it asks for itself, and the
     * grants of samples no longer pulled. Samples being pulled keep their grant: a run is not
     * withdrawn half way, and the next view keeps it if it shows the sample too.
     */
    resetApprovals() {
        this.approved.clear();
        this.declined.clear();
        for (const k of [...this.granted.keys()]) if (!this.pulls.has(k)) this.granted.delete(k);
    }

    private setAsk(ask: PullAsk | undefined) {
        this.ask = ask;
    }

    private grant(grants: [string, string][]) {
        for (const [k, approval] of grants) this.granted.set(k, approval);
    }

    /**
     * What pulling a sample of a table runs: its partitioned writers and the partitioned nodes
     * upstream of them, each with what it computes now and which samples it covers. A sample is
     * free only if all of them are current for it, and its cost is all of theirs.
     */
    private writers(table: string) {
        const runtime = this.computed.runtime;
        const seen = new Set<string>();
        const out: { id: string; at: string; only: readonly string[] | undefined }[] = [];
        const visit = (id: string) => {
            if (seen.has(id)) return;
            seen.add(id);
            const spec = runtime.spec(id);
            if (!spec?.partition) return;
            out.push({ id, at: specKey(spec), only: spec.partition.only });
            for (const input of Object.values(spec.inputs)) if (input.kind === "node") visit(input.node);
        };
        for (const id of runtime.derived.get(table)?.nodes ?? []) visit(id);
        return out;
    }

    private plan(): Plan {
        const runtime = this.computed.runtime;
        const free: string[] = [];
        /** Samples that cost, granted, in the view's order: computed `concurrency` at a time. */
        const queue: { key: string; computing: boolean }[] = [];
        const grant: [string, string][] = [];
        const askKeys: string[] = [];
        let pending = 0;
        let estimateMs = 0;
        const asking: string[] = [];
        let declinedAll = true;
        /** Time for `n` samples of `perSample` each, at the view's concurrency. */
        const batchMs = (perSample: number, n: number) => (perSample * n) / Math.max(1, Math.min(this.concurrency, n));
        // first, what each table has: free, granted and still to compute, or not yet granted
        const tables: {
            table: string;
            approval: string;
            ungranted: string[];
            /** A sample's cost, every writer's: undefined until each has computed a sample. */
            perSample: number | undefined;
        }[] = [];
        // the budget is the view's, across its tables, and counts what it granted unasked and is
        // still to finish (a go-ahead's samples were asked for)
        let admittedMs = 0;
        for (const { table, samples } of this.wanted) {
            const writers = this.writers(table);
            if (writers.length === 0) continue;
            // the samples in scope are part of what was approved: widening them asks again
            const approval = `${table}\0${writers.map((w) => `${w.at}\0${w.only?.join("\0") ?? ""}`).join("\0")}`;
            const estimates = writers.map((w) => runtime.estimateMs(w.id));
            const perSample = estimates.some((e) => e === undefined)
                ? undefined
                : estimates.reduce<number>((a, e) => a + (e ?? 0), 0);
            const ungranted: string[] = [];
            let outstanding = 0;
            for (const sample of samples) {
                const ws = writers.filter((w) => !w.only || w.only.includes(sample));
                if (ws.length === 0) continue;
                const key = pullKey(table, sample);
                const runs = ws.map((w) => runtime.run(w.id, sample));
                if (ws.every((w, i) => runs[i]?.resultSpec === w.at)) {
                    free.push(key);
                    continue;
                }
                if (this.granted.get(key) === approval) {
                    const computing = runs.some((r) => r?.status === "running");
                    // failed for these params: still pulled, so its error shows, but no longer in
                    // the way of the others (a failed measurement leaves another to measure)
                    if (!computing && runs.some((r) => r?.status === "error")) free.push(key);
                    else {
                        queue.push({ key, computing });
                        outstanding++;
                    }
                    continue;
                }
                ungranted.push(sample);
            }
            if (perSample !== undefined && outstanding > 0 && !this.approved.has(approval)) {
                admittedMs += batchMs(perSample, outstanding);
            }
            tables.push({ table, approval, ungranted, perSample });
        }
        // then, in the view's order, what more fits
        for (const { table, approval, ungranted, perSample } of tables) {
            if (ungranted.length === 0 || !this.visibilityKnown) continue;
            const grantAll = () => {
                for (const sample of ungranted) {
                    const key = pullKey(table, sample);
                    grant.push([key, approval]);
                    queue.push({ key, computing: false });
                }
            };
            if (this.approved.has(approval)) {
                grantAll();
                continue;
            }
            if (perSample === undefined) {
                // measure on one sample first, unasked: one sample is the least a view can show
                if (!queue.some((q) => q.key.startsWith(`${table}\0`))) {
                    const key = pullKey(table, ungranted[0]);
                    grant.push([key, approval]);
                    queue.push({ key, computing: false });
                }
                continue;
            }
            const total = batchMs(perSample, ungranted.length);
            if (admittedMs + total <= this.limitMs) {
                admittedMs += total;
                grantAll();
                continue;
            }
            pending += ungranted.length;
            estimateMs += total;
            asking.push(table);
            askKeys.push(approval);
            declinedAll &&= this.declined.has(approval);
        }
        // what is computing goes on; the next in the view's order start as they finish
        let slots = this.concurrency - queue.filter((q) => q.computing).length;
        const pull = [...free];
        for (const q of queue) {
            if (q.computing) pull.push(q.key);
            else if (this.pulls.has(q.key) || slots > 0) {
                pull.push(q.key);
                if (!this.pulls.has(q.key)) slots--;
            }
        }
        const ask =
            asking.length > 0 ? { samples: pending, estimateMs, tables: asking, declined: declinedAll } : undefined;
        return { pull: [...new Set(pull)].sort(), grant, ask, askKeys };
    }

    private apply({ pull, grant, ask, askKeys }: Plan) {
        this.askKeys = askKeys;
        const keep = new Set(pull);
        for (const k of pull) {
            if (this.pulls.has(k)) continue;
            const [table, sample] = k.split("\0");
            try {
                this.pulls.set(k, this.computed.pull(table, sample));
            } catch (e) {
                console.error(`Pulling sample "${sample}" of "${table}":`, e);
            }
        }
        for (const [k, release] of this.pulls) {
            if (keep.has(k)) continue;
            release();
            this.pulls.delete(k);
        }
        this.setAsk(ask);
        // last: granting re-plans, and the plan above already counts these as granted
        if (grant.length) this.grant(grant);
    }

    /** Release every pull. */
    dispose() {
        this.stop();
        for (const release of this.pulls.values()) release();
        this.pulls.clear();
    }
}
