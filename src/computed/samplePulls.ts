import { action, comparer, computed, makeObservable, observable, reaction } from "mobx";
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

/** Something that shows the view's ask and answers it: the view's pulls, or one puller's share. */
export type PullAsker = {
    readonly ask: PullAsk | undefined;
    confirm(): void;
    dismiss(): void;
};

type Plan = {
    pull: string[];
    /** Samples newly granted: pulled until they leave the view, whatever later estimates say. */
    grant: [string, string][];
    ask: PullAsk | undefined;
    /**
     * The approval keys of the tables the ask is about: what a go-ahead or "not now" answers, and
     * what goes on being asked about until then, while something wants their samples.
     */
    askKeys: string[];
};

const pullKey = (table: string, sample: string) => `${table}\0${sample}`;

/**
 * What one view pulls of partitioned tables: the samples its pullers show, within one budget and
 * one limit on what computes at once (docs/design/analyses-across-regions.md, decision 4: nothing
 * pulls beyond what is on screen without asking, and the budget counts everything a view pulls).
 *
 * Each puller (`puller()`: a spatial chart, a grid, the view's tables) says what it shows; one plan
 * over all of them decides what is free, what is measured, what fits and what is asked.
 *
 * - A sample already computed for the current params is pulled at once: it costs nothing.
 * - Otherwise its cost is estimated from the table's samples computed so far. Until one has
 *   been, the first sample in view is pulled alone, to measure, whichever puller shows it.
 * - Each puller's new samples of a table are admitted together, in the pullers' order, while
 *   they and what the view was granted unasked and hasn't computed yet fit `limitMs` (each batch
 *   at `concurrency` samples at a time); the rest, the view asks for (`ask`). So two charts that
 *   each fit alone ask when together they don't, whichever came first. A table asked about
 *   stays asked about until the ask is answered or nothing wants its new samples, rather than
 *   going ahead unasked once what is running is done.
 * - A go-ahead (`confirm`) covers the tables the ask names, for every puller, and holds for this
 *   view and these params while it scrolls; an edit to the params or to the samples in scope asks
 *   again, and so does another view (`resetApprovals`). Samples on screen are released while an
 *   edit asks, so their old rows stay, marked out of date, rather than every sample recomputing
 *   unasked.
 * - A sample granted for some params stays granted while it is in view and they are unchanged,
 *   even if the estimate rises as samples come in: a run is never withdrawn half way.
 * - At most `concurrency` samples compute at once across the view, in the pullers' order.
 * - A puller that doesn't yet know what is in it (`visibilityKnown` false) gets nothing new.
 */
export class ViewPulls implements PullAsker {
    ask: PullAsk | undefined = undefined;
    /** Ordered by rank, then by when they came: the order samples are admitted and computed in. */
    private pullers: readonly SamplePuller[] = [];
    /** Surfaces that show the ask for the whole view (`showAsk`): pullers then don't show it. */
    private surfaces = 0;
    /** Approved tables at their params: `table\0specKey…`. */
    private readonly approved = observable.set<string>();
    private readonly declined = observable.set<string>();
    /** Each granted sample's approval key when it was granted: a grant is for those params. */
    private readonly granted = observable.map<string, string>();
    private readonly pulls = new Map<string, () => void>();
    private askKeys: string[] = [];
    private readonly stop: () => void;

    constructor(
        private readonly project: ProjectComputed,
        readonly limitMs = DEFAULT_PULL_LIMIT_MS,
        readonly concurrency = DEFAULT_CONCURRENT_PULLS,
    ) {
        makeObservable<ViewPulls, "pullers" | "surfaces" | "setAsk" | "grant" | "remove">(this, {
            ask: observable.ref,
            pullers: observable.ref,
            surfaces: observable,
            askShown: computed,
            puller: action,
            remove: action,
            showAsk: action,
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

    /**
     * Something in the view that pulls samples: it says what it shows (`set`) until it goes
     * (`dispose`). Lower `rank` comes first; the view's own tables, every sample in scope, come
     * after what charts show on screen.
     */
    puller(rank = 0): SamplePuller {
        const p: SamplePuller = new SamplePuller(this, rank, () => this.remove(p));
        this.pullers = [...this.pullers, p].sort((a, b) => a.rank - b.rank);
        return p;
    }

    private remove(p: SamplePuller) {
        this.pullers = this.pullers.filter((q) => q !== p);
    }

    /**
     * A surface shows the view's ask for the whole view (the workspace's banner) while it is
     * mounted: pullers stop showing it themselves. Returns its removal.
     */
    showAsk(): () => void {
        this.surfaces++;
        let shown = true;
        return action(() => {
            if (shown) this.surfaces--;
            shown = false;
        });
    }

    /** Whether a surface shows the ask for the whole view. */
    get askShown() {
        return this.surfaces > 0;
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
        this.askKeys = [];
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
        const runtime = this.project.runtime;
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
        const runtime = this.project.runtime;
        type Table = {
            writers: ReturnType<ViewPulls["writers"]>;
            approval: string;
            /** A sample's estimated cost: every writer's, from its samples so far; unknown until each has one. */
            cost: number | undefined;
        };
        const tables = new Map<string, Table>();
        const tableOf = (table: string) => {
            let t = tables.get(table);
            if (!t) {
                const writers = this.writers(table);
                // the samples in scope are part of what was approved: widening them asks again
                const approval = `${table}\0${writers.map((w) => `${w.at}\0${w.only?.join("\0") ?? ""}`).join("\0")}`;
                const estimates = writers.map((w) => runtime.estimateMs(w.id));
                const cost = estimates.some((e) => e === undefined)
                    ? undefined
                    : estimates.reduce<number>((a, e) => a + (e ?? 0), 0);
                t = { writers, approval, cost };
                tables.set(table, t);
            }
            return t;
        };
        /** Time for `n` samples of `cost` each, at the view's concurrency. */
        const batchMs = (cost: number, n: number) => (cost * n) / Math.max(1, Math.min(this.concurrency, n));
        // the budget is the view's: what it has granted unasked and not yet computed, whichever
        // puller it was for, counts against what it would grant now; by table, as it was granted
        const unasked = new Map<string, number>();
        const free: string[] = [];
        /** Samples that cost, granted, in the pullers' order: computed `concurrency` at a time. */
        const queue: { key: string; computing: boolean }[] = [];
        /** Each puller's samples of a table not granted yet: admitted, or asked for, together. */
        const units: { table: string; samples: string[] }[] = [];
        const placed = new Set<string>();
        for (const puller of this.pullers) {
            for (const { table, samples } of puller.wanted) {
                const { writers, approval, cost } = tableOf(table);
                if (writers.length === 0) continue;
                const ungranted: string[] = [];
                for (const sample of samples) {
                    const key = pullKey(table, sample);
                    if (placed.has(key)) continue;
                    const ws = writers.filter((w) => !w.only || w.only.includes(sample));
                    if (ws.length === 0) continue;
                    const runs = ws.map((w) => runtime.run(w.id, sample));
                    if (ws.every((w, i) => runs[i]?.resultSpec === w.at)) {
                        free.push(key);
                        placed.add(key);
                        continue;
                    }
                    if (this.granted.get(key) === approval) {
                        const computing = runs.some((r) => r?.status === "running");
                        // failed for these params: still pulled, so its error shows, but no longer in
                        // the way of the others (a failed measurement leaves another to measure)
                        if (!computing && runs.some((r) => r?.status === "error")) free.push(key);
                        else {
                            queue.push({ key, computing });
                            // a go-ahead's samples are the user's call; a measurement has no estimate
                            if (!this.approved.has(approval) && cost !== undefined) {
                                unasked.set(table, (unasked.get(table) ?? 0) + 1);
                            }
                        }
                        placed.add(key);
                        continue;
                    }
                    // a puller that can't yet tell what it shows grants nothing new; another may
                    if (!puller.visibilityKnown) continue;
                    ungranted.push(sample);
                    placed.add(key);
                }
                if (ungranted.length) units.push({ table, samples: ungranted });
            }
        }

        const grant: [string, string][] = [];
        const grantAll = (table: string, samples: readonly string[], approval: string) => {
            for (const sample of samples) {
                const key = pullKey(table, sample);
                grant.push([key, approval]);
                queue.push({ key, computing: false });
            }
        };
        let admittedMs = 0;
        for (const [table, n] of unasked) admittedMs += batchMs(tableOf(table).cost ?? 0, n);
        let askedMs = 0;
        let asked = 0;
        const asking: string[] = [];
        const askKeys: string[] = [];
        let declinedAll = true;
        for (const { table, samples } of units) {
            const { approval, cost } = tableOf(table);
            if (this.approved.has(approval)) {
                grantAll(table, samples, approval);
                continue;
            }
            if (cost === undefined) {
                // measure on one sample first, unasked: one sample is the least a view can show
                if (!queue.some((q) => q.key.startsWith(`${table}\0`))) grantAll(table, samples.slice(0, 1), approval);
                continue;
            }
            const ms = batchMs(cost, samples.length);
            // a table asked about waits for its answer, though it would fit once what is running
            // is done: an ask doesn't answer itself
            if (!this.askKeys.includes(approval) && admittedMs + ms <= this.limitMs) {
                admittedMs += ms;
                grantAll(table, samples, approval);
                continue;
            }
            askedMs += ms;
            asked += samples.length;
            if (!asking.includes(table)) asking.push(table);
            if (!askKeys.includes(approval)) askKeys.push(approval);
            declinedAll &&= this.declined.has(approval);
        }
        // what is computing, or pulled to compute, goes on; the next in the pullers' order start
        // as they finish (a sample just pulled may not be running yet: it still takes a slot)
        const started = (q: { key: string; computing: boolean }) => q.computing || this.pulls.has(q.key);
        let slots = this.concurrency - queue.filter(started).length;
        const pull = [...free];
        for (const q of queue) {
            if (started(q)) pull.push(q.key);
            else if (slots > 0) {
                pull.push(q.key);
                slots--;
            }
        }
        const ask =
            asked > 0
                ? {
                      samples: asked,
                      estimateMs: askedMs,
                      tables: asking,
                      declined: declinedAll,
                  }
                : undefined;
        return { pull: [...new Set(pull)].sort(), grant, ask, askKeys };
    }

    private apply({ pull, grant, ask, askKeys }: Plan) {
        this.askKeys = askKeys;
        const keep = new Set(pull);
        for (const k of pull) {
            if (this.pulls.has(k)) continue;
            const [table, sample] = k.split("\0");
            try {
                this.pulls.set(k, this.project.pull(table, sample));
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

/**
 * One thing in a view that pulls samples (`ViewPulls.puller`): a spatial chart, a grid, the
 * view's tables. It says what it shows; the view decides what is pulled.
 */
export class SamplePuller implements PullAsker {
    wanted: readonly WantedSamples[] = [];
    visibilityKnown = true;
    private disposed = false;

    constructor(
        private readonly view: ViewPulls,
        readonly rank: number,
        private readonly leave: () => void,
    ) {
        makeObservable<SamplePuller>(this, {
            wanted: observable.ref,
            visibilityKnown: observable,
            ask: computed,
            set: action,
        });
    }

    /** The samples it shows now, by table; `visibilityKnown` false while it can't yet tell. */
    set(wanted: readonly WantedSamples[], visibilityKnown = true) {
        if (this.disposed) return;
        if (!comparer.structural(wanted, this.wanted)) this.wanted = wanted;
        this.visibilityKnown = visibilityKnown;
    }

    /**
     * The view's ask, for this puller to show: when it names a table this puller shows, and no
     * surface shows it for the whole view. Answering it answers the view's ask.
     */
    get ask(): PullAsk | undefined {
        const ask = this.view.ask;
        if (!ask || this.view.askShown) return undefined;
        return this.wanted.some((w) => ask.tables.includes(w.table)) ? ask : undefined;
    }

    confirm() {
        this.view.confirm();
    }

    dismiss() {
        this.view.dismiss();
    }

    /** It is gone: what only it showed is released. */
    dispose() {
        if (this.disposed) return;
        this.disposed = true;
        this.leave();
    }
}
