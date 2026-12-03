import type { WorkerOpId, WorkerOps, WorkerRequestOf } from "./workerOps";

export type WorkerOpResultOf<K extends WorkerOpId> = ReturnType<WorkerOps[K]>["result"];

/**
 * Run a CPU op in a worker of its own. Abort terminates the worker, and the promise rejects with
 * the signal's reason. A worker per run keeps abort simple and exact; startup is a few ms beside
 * the ops this is for.
 */
export function runInWorker<K extends WorkerOpId>(
    op: K,
    payload: Parameters<WorkerOps[K]>[0],
    signal?: AbortSignal,
): Promise<WorkerOpResultOf<K>> {
    signal?.throwIfAborted();
    const worker = new Worker(new URL("./computeWorker.ts", import.meta.url), { type: "module" });
    const request: WorkerRequestOf<K> = { op, payload };
    return new Promise<WorkerOpResultOf<K>>((resolve, reject) => {
        signal?.addEventListener("abort", () => reject(signal.reason), { once: true });
        // the worker answers `op`'s result (see computeWorker.ts)
        worker.onmessage = (e: MessageEvent<{ result: WorkerOpResultOf<K> } | { error: string }>) => {
            if ("error" in e.data) reject(new Error(e.data.error));
            else resolve(e.data.result);
        };
        worker.onerror = (e) => reject(new Error(e.message));
        worker.postMessage(request);
    }).finally(() => worker.terminate());
}
