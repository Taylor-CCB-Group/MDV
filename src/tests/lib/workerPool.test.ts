import { afterEach, describe, expect, it, vi } from "vitest";
import {
    type PoolWorker,
    serveWorkerQueries,
    type WorkerAnswer,
    WorkerPool,
    type WorkerQuery,
    type WorkerScope,
} from "@/lib/workerPool";

/** The query each test sends: a number, which the worker (and the fallback) doubles. */
const double = (n: number) => n * 2;

/** A worker that answers only when told to, so a test can hold queries in flight. */
class FakeWorker implements PoolWorker {
    onmessage: ((event: MessageEvent) => void) | null = null;
    onerror: ((event: ErrorEvent) => void) | null = null;
    received: WorkerQuery<number>[] = [];
    transferred: Transferable[][] = [];
    terminated = false;

    postMessage(message: WorkerQuery<number>, transfer: Transferable[]) {
        this.received.push(message);
        this.transferred.push(transfer);
    }

    terminate() {
        this.terminated = true;
    }

    /** Answers the oldest unanswered query. */
    reply() {
        const { id, request } = this.next();
        this.answer({ id, result: double(request) });
    }

    replyError(error: string) {
        this.answer({ id: this.next().id, error });
    }

    fail() {
        this.onerror?.(new ErrorEvent("error", { message: "failed to load", cancelable: true }));
    }

    private next() {
        const message = this.received.shift();
        if (!message) throw new Error("nothing to reply to");
        return message;
    }

    private answer(data: WorkerAnswer<number>) {
        this.onmessage?.(new MessageEvent("message", { data }));
    }
}

function makePool(size: number, fallback: ((n: number) => number) | null = double) {
    const workers: FakeWorker[] = [];
    const createWorker = vi.fn(() => {
        const worker = new FakeWorker();
        workers.push(worker);
        return worker;
    });
    return {
        pool: new WorkerPool({ name: "Test", createWorker, size, fallback: fallback ?? undefined }),
        workers,
        createWorker,
    };
}

const flush = () => new Promise((resolve) => setTimeout(resolve, 0));
const sent = (worker: FakeWorker) => worker.received.map((m) => m.request);

afterEach(() => {
    vi.restoreAllMocks();
});

describe("WorkerPool", () => {
    it("reuses its workers rather than starting one per query", async () => {
        const { pool, workers, createWorker } = makePool(2);
        for (let i = 1; i <= 5; i++) {
            const result = pool.query(i);
            workers[0].reply();
            expect(await result).toBe(double(i));
        }
        expect(createWorker).toHaveBeenCalledTimes(1);
    });

    it("runs at most `size` queries at once and starts the rest as workers free up", async () => {
        const { pool, workers, createWorker } = makePool(2);
        const results = [1, 2, 3].map((n) => pool.query(n));
        expect(createWorker).toHaveBeenCalledTimes(2);
        expect(workers.map(sent)).toEqual([[1], [2]]);

        workers[0].reply();
        expect(sent(workers[0])).toEqual([3]);
        workers[1].reply();
        workers[0].reply();
        expect(await Promise.all(results)).toEqual([2, 4, 6]);
        expect(createWorker).toHaveBeenCalledTimes(2);
    });

    it("drops a waiting query that is aborted without sending it", async () => {
        const { pool, workers } = makePool(1);
        const first = pool.query(1);
        const controller = new AbortController();
        const stale = pool.query(2, { signal: controller.signal });
        const latest = pool.query(3);
        controller.abort();
        await expect(stale).rejects.toMatchObject({ name: "AbortError" });

        workers[0].reply();
        await first;
        expect(sent(workers[0])).toEqual([3]);
        workers[0].reply();
        expect(await latest).toBe(6);
    });

    it("rejects a running query at once when aborted, and discards its late answer", async () => {
        const { pool, workers } = makePool(1);
        const controller = new AbortController();
        const running = pool.query(1, { signal: controller.signal });
        const next = pool.query(2);
        controller.abort();
        await expect(running).rejects.toMatchObject({ name: "AbortError" });

        workers[0].reply();
        await flush();
        workers[0].reply();
        expect(await next).toBe(4);
    });

    it("rejects an already aborted query without starting a worker", async () => {
        const { pool, createWorker } = makePool(1);
        const controller = new AbortController();
        controller.abort();
        await expect(pool.query(1, { signal: controller.signal })).rejects.toMatchObject({ name: "AbortError" });
        expect(createWorker).not.toHaveBeenCalled();
    });

    it("rejects only the query a worker answers with an error, and keeps the worker", async () => {
        const { pool, workers, createWorker } = makePool(1);
        const bad = pool.query(1);
        const good = pool.query(2);
        workers[0].replyError("boom");
        await expect(bad).rejects.toThrow("boom");
        workers[0].reply();
        expect(await good).toBe(4);
        expect(createWorker).toHaveBeenCalledTimes(1);
    });

    it("uses the fallback once a worker fails, for queries in flight, waiting and later", async () => {
        vi.spyOn(console, "warn").mockImplementation(() => {});
        const { pool, workers, createWorker } = makePool(2);
        const results = [1, 2, 3].map((n) => pool.query(n));
        workers[1].fail();
        expect(workers.every((w) => w.terminated)).toBe(true);
        expect(await Promise.all(results)).toEqual([2, 4, 6]);

        expect(await pool.query(4)).toBe(8);
        expect(createWorker).toHaveBeenCalledTimes(2);
    });

    it("rejects once a worker fails if there is no fallback", async () => {
        vi.spyOn(console, "warn").mockImplementation(() => {});
        const { pool, workers } = makePool(1, null);
        const running = pool.query(1);
        workers[0].fail();
        await expect(running).rejects.toThrow("Test worker failed: failed to load");
        await expect(pool.query(2)).rejects.toThrow("Test worker failed");
    });

    it("uses the fallback for a query that can't be posted, and keeps the worker", async () => {
        const { pool, workers } = makePool(1);
        const first = pool.query(1);
        workers[0].reply();
        await first;

        vi.spyOn(workers[0], "postMessage").mockImplementationOnce(() => {
            throw new DOMException("could not be cloned", "DataCloneError");
        });
        expect(await pool.query(5)).toBe(10);
        const next = pool.query(6);
        workers[0].reply();
        expect(await next).toBe(12);
    });

    it("with finishIfRunning, resolves a query aborted while running with its answer", async () => {
        const { pool, workers } = makePool(1);
        const controller = new AbortController();
        const running = pool.query(1, { signal: controller.signal, finishIfRunning: true });
        controller.abort();
        workers[0].reply();
        expect(await running).toBe(2);
    });

    it("with finishIfRunning, still drops a query aborted while waiting", async () => {
        const { pool, workers } = makePool(1);
        const first = pool.query(1);
        const controller = new AbortController();
        const waiting = pool.query(2, { signal: controller.signal, finishIfRunning: true });
        controller.abort();
        await expect(waiting).rejects.toMatchObject({ name: "AbortError" });
        workers[0].reply();
        await first;
        expect(sent(workers[0])).toEqual([]);
    });

    it("with finishIfRunning, rejects an aborted running query as aborted if its worker fails", async () => {
        vi.spyOn(console, "warn").mockImplementation(() => {});
        const fallback = vi.fn(double);
        const { pool, workers } = makePool(1, fallback);
        const controller = new AbortController();
        const running = pool.query(1, { signal: controller.signal, finishIfRunning: true });
        controller.abort();
        workers[0].fail();
        await expect(running).rejects.toMatchObject({ name: "AbortError" });
        expect(fallback).not.toHaveBeenCalled();
    });

    it("transfers the given buffers with the query", () => {
        const { pool, workers } = makePool(1);
        const buffer = new ArrayBuffer(8);
        pool.query(1, { transfer: [buffer] });
        expect(workers[0].transferred).toEqual([[buffer]]);
    });
});

describe("serveWorkerQueries", () => {
    it("answers each query with its id, and an error rather than throwing", () => {
        const posted: unknown[] = [];
        const scope: WorkerScope = { onmessage: null, postMessage: (answer) => posted.push(answer) };
        serveWorkerQueries((n: number) => {
            if (n < 0) throw new Error("negative");
            return double(n);
        }, scope);
        const send = (data: WorkerQuery<number>) => scope.onmessage?.(new MessageEvent("message", { data }));
        send({ id: 7, request: 3 });
        send({ id: 8, request: -1 });
        expect(posted).toEqual([
            { id: 7, result: 6 },
            { id: 8, error: "negative" },
        ]);
    });
});
