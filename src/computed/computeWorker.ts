import { type WorkerRequest, type WorkerResponse, workerOps } from "./workerOps";

/** The compute worker: one module for every CPU op, dispatching on `op`. */
self.onmessage = (e: MessageEvent<WorkerRequest>) => {
    try {
        const { result, transfer } = run(e.data);
        self.postMessage({ result } satisfies WorkerResponse, { transfer });
    } catch (error) {
        self.postMessage({ error: error instanceof Error ? error.message : String(error) } satisfies WorkerResponse);
    }
};

function run(req: WorkerRequest) {
    switch (req.op) {
        case "crossPcf":
            return workerOps.crossPcf(req.payload);
        case "patchGrid":
            return workerOps.patchGrid(req.payload);
        case "anchorScreen":
            return workerOps.anchorScreen(req.payload);
    }
}
