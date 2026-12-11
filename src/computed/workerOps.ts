import { type CrossPcfRequest, crossPcfInDomain } from "@/spatial_stats/crossPcfCompute";
import { type AnchorScreenRequest, anchorScreenCompute } from "./ops/anchorScreenCompute";
import { type PatchGridRequest, patchGridCompute } from "./ops/patchGridCompute";

/** What a worker op returns: its result, and the buffers to transfer rather than copy back. */
export type WorkerOpResult<R> = { result: R; transfer?: Transferable[] };

/**
 * The CPU ops the compute worker runs, by id: plain data in, typed arrays out. One worker module
 * dispatches on these, so an op needs an entry here rather than a worker file of its own.
 *
 * Only `computeWorker.ts` imports this at runtime; the main thread imports its type, for
 * `runInWorker`'s payload and result types.
 */
export const workerOps = {
    crossPcf(req: CrossPcfRequest) {
        const result = crossPcfInDomain(req);
        return { result, transfer: [result.g.buffer, result.pairs.buffer] };
    },
    patchGrid(req: PatchGridRequest) {
        const result = patchGridCompute(req);
        const { x0, y0, x1, y1, cx, cy, edge, n_cells } = result.columns;
        return {
            result,
            transfer: [result.geometry, result.tiles, x0, y0, x1, y1, cx, cy, edge, n_cells].map((a) => a.buffer),
        };
    },
    anchorScreen(req: AnchorScreenRequest) {
        const result = anchorScreenCompute(req);
        const { rho, abs_rho, p, n_finite } = result.columns;
        return { result, transfer: [rho, abs_rho, p, n_finite].map((a) => a.buffer) };
    },
} satisfies Record<string, (payload: never) => WorkerOpResult<unknown>>;

export type WorkerOps = typeof workerOps;
export type WorkerOpId = keyof WorkerOps;

export type WorkerRequestOf<K extends WorkerOpId> = { op: K; payload: Parameters<WorkerOps[K]>[0] };
export type WorkerRequest = { [K in WorkerOpId]: WorkerRequestOf<K> }[WorkerOpId];
export type WorkerResponse = { result: unknown } | { error: string };
