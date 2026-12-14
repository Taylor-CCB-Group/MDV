import wasmUrl from "@earthmover/icechunk/web/icechunk_js_bg.wasm?url";
import { init } from "@earthmover/icechunk/web/init";
import type { RepositoryAnswer, RepositoryRequest, RepositoryResponse } from "./repositoryClient";
import { openRepositoryDocuments, type RepositoryDocuments } from "./repositoryDocuments";

/**
 * The project's repository Worker: it holds the open Icechunk repository and relays calls to it.
 * The logic is in `repositoryDocuments.ts`, which tests call directly.
 */

let ready: Promise<unknown> | undefined;
let documents: RepositoryDocuments | undefined;

async function handle(req: RepositoryRequest): Promise<RepositoryAnswer> {
    if (req.method === "open") {
        ready ??= init({ module_or_path: wasmUrl });
        await ready;
        documents ??= await openRepositoryDocuments(req.baseUrl, { create: req.create });
        return { method: "open", result: documents !== undefined };
    }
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
