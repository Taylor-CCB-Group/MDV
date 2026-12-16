import type { RepositoryAccess } from "@/computed/analysisStore";
import { repositoryExists } from "./proxyStorage";
import type { RepositoryDocumentsApi } from "./repositoryDocuments";

type Api = RepositoryDocumentsApi;

/** A call to the repository Worker. */
export type RepositoryCall =
    | { method: "open"; baseUrl: string; create: boolean }
    | { method: "read"; args: Parameters<Api["read"]> }
    | { method: "history" }
    | { method: "readAt"; args: Parameters<Api["readAt"]> }
    | { method: "commit"; args: Parameters<Api["commit"]> };

type Results = {
    open: boolean;
    read: Awaited<ReturnType<Api["read"]>>;
    history: Awaited<ReturnType<Api["history"]>>;
    readAt: Awaited<ReturnType<Api["readAt"]>>;
    commit: Awaited<ReturnType<Api["commit"]>>;
};

/** The Worker's answer to a call: its method's result, or an error. */
export type RepositoryAnswer = { [M in keyof Results]: { method: M; result: Results[M] } }[keyof Results];

export type RepositoryRequest = { id: number } & RepositoryCall;
export type RepositoryResponse = { id: number } & (RepositoryAnswer | { error: string });

/**
 * The project's repository through its Worker. The Worker, and Icechunk's WASM with it, only
 * starts when the project has a repository or a save creates one: a project without one costs a
 * single `repo` request.
 */
export function repositoryAccess(repositoryUrl: string): RepositoryAccess {
    const baseUrl = new URL(repositoryUrl, location.href).href;
    let worker: Worker | undefined;
    /** Whether the repository was opened, so a replacement Worker opens it too. */
    let opened = false;
    let nextId = 0;
    const pending = new Map<number, { settle: (answer: RepositoryAnswer) => void; reject: (e: Error) => void }>();

    function start(): Worker {
        const w = new Worker(new URL("./repositoryWorker.ts", import.meta.url), { type: "module" });
        w.onmessage = (e: MessageEvent<RepositoryResponse>) => {
            const p = pending.get(e.data.id);
            pending.delete(e.data.id);
            if (!p) return;
            if ("error" in e.data) p.reject(new Error(e.data.error));
            else p.settle(e.data);
        };
        w.onerror = (e) => {
            // a Worker that failed (its script didn't load) never answers: the next call starts another
            if (worker === w) worker = undefined;
            for (const p of pending.values()) p.reject(new Error(e.message || "The repository Worker failed"));
            pending.clear();
        };
        // a replacement for a failed Worker opens the repository again before any other call
        if (opened) w.postMessage({ method: "open", baseUrl, create: false, id: ++nextId } satisfies RepositoryRequest);
        return w;
    }

    /** Send `call`; `pick` takes the result out of the answer, or returns undefined if it is for another method. */
    function send<T>(call: RepositoryCall, pick: (answer: RepositoryAnswer) => { value: T } | undefined): Promise<T> {
        worker ??= start();
        const w = worker;
        const id = ++nextId;
        return new Promise<T>((resolve, reject) => {
            pending.set(id, {
                settle: (answer) => {
                    const picked = pick(answer);
                    if (picked) resolve(picked.value);
                    else reject(new Error(`The repository Worker answered ${answer.method} to ${call.method}`));
                },
                reject,
            });
            w.postMessage({ ...call, id } satisfies RepositoryRequest);
        });
    }

    const api: Api = {
        read: (...args) =>
            send({ method: "read", args }, (a) => (a.method === "read" ? { value: a.result } : undefined)),
        history: () => send({ method: "history" }, (a) => (a.method === "history" ? { value: a.result } : undefined)),
        readAt: (...args) =>
            send({ method: "readAt", args }, (a) => (a.method === "readAt" ? { value: a.result } : undefined)),
        commit: (...args) =>
            send({ method: "commit", args }, (a) => (a.method === "commit" ? { value: a.result } : undefined)),
    };

    return {
        open: async (create) => {
            if (!create && !(await repositoryExists(baseUrl))) return undefined;
            const exists = await send({ method: "open", baseUrl, create }, (a) =>
                a.method === "open" ? { value: a.result } : undefined,
            );
            if (exists) opened = true;
            return exists ? api : undefined;
        },
    };
}
