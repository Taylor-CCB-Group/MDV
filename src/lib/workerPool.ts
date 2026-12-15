/** What a {@link WorkerPool} posts to a worker. */
export type WorkerQuery<Request> = { id: number; request: Request };
/** What a worker posts back: the result for query `id`, or why it failed. */
export type WorkerAnswer<Result> = { id: number; result: Result } | { id: number; error: string };

/**
 * The part of a `Worker` a {@link WorkerPool} uses: a `Worker` is one, and so is a stand-in in
 * tests.
 */
export type PoolWorker = {
    postMessage(message: unknown, transfer: Transferable[]): void;
    terminate(): void;
    onmessage: ((event: MessageEvent) => void) | null;
    onerror: ((event: ErrorEvent) => void) | null;
};

export type WorkerPoolOptions<Request, Result> = {
    /** Names the pool in messages and errors, e.g. "Density". */
    name: string;
    /** Starts one worker; its script answers queries with {@link serveWorkerQueries}. */
    createWorker: () => PoolWorker;
    /** The most workers to run at once. */
    size: number;
    /**
     * Computes a query on the calling thread instead. Used for a query that can't be posted, and
     * for every query once a worker has failed. Without it, those queries reject.
     */
    fallback?: (request: Request) => Result;
};

export type WorkerQueryOptions = {
    /** Aborts the query: see {@link WorkerPool} and `finishIfRunning`. */
    signal?: AbortSignal;
    /**
     * Buffers moved to the worker rather than copied when the query is sent. A query dropped
     * before then keeps them.
     */
    transfer?: Transferable[];
    /**
     * Once a query is running, let `signal` no longer abort it: it resolves with its answer as if
     * not aborted. For a caller that asks again whenever its inputs change and draws whichever
     * answer is newest, so it keeps drawing while asked faster than it is answered (see
     * `useNewestAnswer`). A query aborted while waiting is dropped either way.
     */
    finishIfRunning?: boolean;
};

type Job<Request, Result> = {
    request: Request;
    transfer: Transferable[];
    finishIfRunning: boolean;
    signal?: AbortSignal;
    resolve: (result: Result) => void;
    reject: (error: unknown) => void;
};

type Slot<Request, Result> = { worker: PoolWorker; job: (Job<Request, Result> & { id: number }) | null };

/**
 * Runs queries on a few long-lived workers, which every caller of the pool shares.
 *
 * Workers are kept rather than started per query: starting one fetches its script, and where
 * assets must be revalidated on each request (as on Netlify) that is a network round trip. A
 * caller asking again on every mousemove with a worker per query can then get no answers at all.
 *
 * Queries wait in order for a free worker. One aborted while waiting is dropped without being
 * sent and rejects at once with an `AbortError`, so a caller that aborts its last query whenever
 * it asks again only ever has its newest one waiting. One aborted while running still runs to
 * the end (a worker can't be interrupted without being restarted): by default it rejects at once
 * and its answer is discarded, and with `finishIfRunning` it resolves with that answer.
 *
 * If a worker fails to load or crashes, every worker is stopped and the pool uses no workers
 * again: queries waiting or running then, and all later ones, go to `fallback`, or reject
 * without one. A query the worker answers with an error rejects alone, and the worker is kept.
 */
export class WorkerPool<Request, Result> {
    private readonly slots: Slot<Request, Result>[] = [];
    private readonly queue: Job<Request, Result>[] = [];
    private nextId = 0;
    private failure: Error | null = null;

    constructor(private readonly options: WorkerPoolOptions<Request, Result>) {}

    /** Resolves to the worker's result for `request`. */
    query(request: Request, { signal, transfer = [], finishIfRunning = false }: WorkerQueryOptions = {}) {
        return new Promise<Result>((resolve, reject) => {
            if (signal?.aborted) {
                reject(this.abortError());
                return;
            }
            const job: Job<Request, Result> = { request, transfer, finishIfRunning, signal, resolve, reject };
            signal?.addEventListener(
                "abort",
                () => {
                    const waiting = this.queue.indexOf(job);
                    if (waiting !== -1) this.queue.splice(waiting, 1);
                    else if (finishIfRunning) return;
                    reject(this.abortError());
                },
                { once: true },
            );
            if (this.failure) {
                this.runFallback(job, this.failure);
                return;
            }
            this.queue.push(job);
            this.dispatch();
        });
    }

    /** Stops every worker; queries still waiting or running reject. */
    terminate() {
        const error = new Error(`${this.options.name} workers terminated`);
        for (const slot of this.slots) {
            slot.worker.terminate();
            slot.job?.reject(error);
        }
        this.slots.length = 0;
        for (const job of this.queue.splice(0)) job.reject(error);
    }

    private dispatch() {
        while (!this.failure) {
            const job = this.queue[0];
            if (!job) return;
            const slot = this.freeSlot();
            if (!slot) return;
            this.queue.shift();
            const id = ++this.nextId;
            slot.job = { ...job, id };
            try {
                slot.worker.postMessage({ id, request: job.request } satisfies WorkerQuery<Request>, job.transfer);
            } catch (e) {
                // e.g. data that can't be cloned: nothing was sent, and the worker is still free
                slot.job = null;
                this.runFallback(job, e);
            }
        }
    }

    private freeSlot() {
        const idle = this.slots.find((slot) => slot.job === null);
        if (idle) return idle;
        if (this.slots.length >= this.options.size) return null;
        const slot: Slot<Request, Result> = { worker: this.options.createWorker(), job: null };
        slot.worker.onmessage = (event: MessageEvent<WorkerAnswer<Result>>) => this.onAnswer(slot, event.data);
        slot.worker.onerror = (event) => this.onWorkerError(event);
        this.slots.push(slot);
        return slot;
    }

    private onAnswer(slot: Slot<Request, Result>, answer: WorkerAnswer<Result>) {
        const job = slot.job;
        if (!job || answer.id !== job.id) return;
        slot.job = null;
        // a query aborted while running was rejected then, unless it was to finish
        if (!job.signal?.aborted || job.finishIfRunning) {
            if ("error" in answer) job.reject(new Error(answer.error));
            else job.resolve(answer.result);
        }
        this.dispatch();
    }

    private onWorkerError(event: ErrorEvent) {
        const { name, fallback } = this.options;
        const message = event.message || "failed to load or crashed";
        console.warn(`${name} worker failed${fallback ? "; using the main thread instead" : ""}:`, message);
        event.preventDefault();
        this.failure = new Error(`${name} worker failed: ${message}`);
        // every worker is dropped, so what the others are running is lost too
        const pending: Job<Request, Result>[] = [];
        for (const slot of this.slots) {
            slot.worker.terminate();
            if (slot.job) pending.push(slot.job);
        }
        this.slots.length = 0;
        pending.push(...this.queue.splice(0));
        for (const job of pending) {
            if (!job.signal?.aborted) this.runFallback(job, this.failure);
            // aborted, and left to finish: no answer is coming, so settle it as aborted
            else if (job.finishIfRunning) job.reject(this.abortError());
        }
    }

    private runFallback(job: Job<Request, Result>, cause: unknown) {
        const { fallback } = this.options;
        if (!fallback) {
            job.reject(cause);
            return;
        }
        try {
            job.resolve(fallback(job.request));
        } catch (e) {
            job.reject(e);
        }
    }

    private abortError() {
        return new DOMException(`${this.options.name} query aborted`, "AbortError");
    }
}

/**
 * A pool size that lets several callers make progress together while leaving cores for the rest
 * of the app: one less than the cores, from 1 to `max`.
 */
export function defaultWorkerPoolSize(max = 4) {
    const cores = typeof navigator === "undefined" ? undefined : navigator.hardwareConcurrency;
    return Math.max(1, Math.min(max, (cores ?? max + 1) - 1));
}

/** The part of a worker's global scope that {@link serveWorkerQueries} uses. */
export type WorkerScope = {
    onmessage: ((event: MessageEvent) => void) | null;
    postMessage(message: unknown): void;
};

/**
 * The worker side of a {@link WorkerPool}: answers each query with `handle(request)`. A query that
 * throws is answered with the error rather than crashing the worker, so it stays usable.
 * `scope` is the worker's own global scope unless a test passes a stand-in.
 */
export function serveWorkerQueries<Request, Result>(handle: (request: Request) => Result, scope: WorkerScope = self) {
    scope.onmessage = ({ data: { id, request } }: MessageEvent<WorkerQuery<Request>>) => {
        let answer: WorkerAnswer<Result>;
        try {
            answer = { id, result: handle(request) };
        } catch (e) {
            answer = { id, error: e instanceof Error ? e.message : String(e) };
        }
        scope.postMessage(answer);
    };
}
