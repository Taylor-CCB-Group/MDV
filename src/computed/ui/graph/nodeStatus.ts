import type { NodeStatus } from "../../executor";
import type { RunProgress } from "../../ops";

export type StatusTone = "idle" | "running" | "done" | "error";

/** What a node card says about its run: one line, and a tone for its dot. */
export function describeRun(
    run: { status: NodeStatus; stale: boolean; error?: string; progress?: RunProgress } | undefined,
    observed: boolean,
): { tone: StatusTone; text: string; fraction?: number } {
    if (!run || (run.status === "idle" && !observed)) {
        return { tone: "idle", text: "Not used by this view" };
    }
    switch (run.status) {
        case "running": {
            const p = run.progress;
            if (!p) return { tone: "running", text: run.stale ? "Running · showing the last result" : "Running" };
            const what = p.phase ? `${p.phase} pass, ` : "";
            return {
                tone: "running",
                text: `Running · ${what}${p.done} of ${p.total}`,
                fraction: p.total > 0 ? p.done / p.total : undefined,
            };
        }
        case "error":
            return { tone: "error", text: `Error: ${run.error ?? "unknown"}` };
        case "done":
            return { tone: "done", text: "Done" };
        default:
            return { tone: "idle", text: "Waiting" };
    }
}
