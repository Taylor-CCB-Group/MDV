import wasmUrl from "@earthmover/icechunk/web/icechunk_js_bg.wasm?url";
import { init } from "@earthmover/icechunk/web/init";
import type { RepositoryAnswer, RepositoryRequest, RepositoryResponse } from "./repositoryClient";
import { openRepositoryDocuments, type RepositoryDocuments } from "./repositoryDocuments";

/**
 * The project's repository Worker: it holds the open Icechunk repository and relays calls to it.
 * The logic is in `repositoryDocuments.ts`, which tests call directly.
 */

let ready: Promise<unknown> | undefined;
/** The repository once opened; while an open is in progress, calls wait for it. */
let opening: Promise<RepositoryDocuments | undefined> | undefined;

/** Load the WASM once; a failed load (a lost request) is tried again by the next call. */
function loadWasm(): Promise<unknown> {
    ready ??= init({ module_or_path: wasmUrl }).catch((e) => {
        ready = undefined;
        throw e;
    });
    return ready;
}

async function open(baseUrl: string, create: boolean): Promise<RepositoryDocuments | undefined> {
    const previous = await opening?.catch(() => undefined);
    if (previous) return previous;
    await loadWasm();
    return openRepositoryDocuments(baseUrl, { create });
}

async function handle(req: RepositoryRequest): Promise<RepositoryAnswer> {
    if (req.method === "open") {
        const attempt = open(req.baseUrl, req.create);
        opening = attempt;
        return { method: "open", result: (await attempt) !== undefined };
    }
    const documents = await opening?.catch(() => undefined);
    if (!documents) throw new Error("The project repository is not open");
    switch (req.method) {
        case "read":
            return { method: "read", result: await documents.read(...req.args) };
        case "history":
            return { method: "history", result: await documents.history() };
        case "readAt":
            return { method: "readAt", result: await documents.readAt(...req.args) };
        case "commit":
            return { method: "commit", result: await documents.commit(...req.args) };
    }
}

self.onmessage = async (e: MessageEvent<RepositoryRequest>) => {
    const { id } = e.data;
    try {
        const answer = await handle(e.data);
        self.postMessage({ id, ...answer } satisfies RepositoryResponse);
    } catch (error) {
        self.postMessage({
            id,
            error: error instanceof Error ? error.message : String(error),
        } satisfies RepositoryResponse);
    }
};
