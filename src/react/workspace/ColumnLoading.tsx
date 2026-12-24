/**
 * PROTOTYPE — the columns the view's charts are loading, counted as the old runtime counts them
 * in its "Loading columns" alert, shown over the canvas's corner until a moment after they are in.
 */
import { LoaderCircleIcon, TriangleAlertIcon } from "lucide-react";
import { useEffect, useState } from "react";
import type { ColumnProgressState } from "./runtime/columnProgress";
import type { WorkspaceRuntime } from "./types";

/** How long the last count stays once the columns are in, as the old alert's does. */
const LINGER_MS = 2000;

export default function ColumnLoading({ runtime }: { runtime: Pick<WorkspaceRuntime, "subscribe"> }) {
    const [progress, setProgress] = useState<ColumnProgressState>();
    useEffect(() => {
        let timer = 0;
        const unsubscribe = runtime.subscribe((event) => {
            if (event.type !== "columns-progress") return;
            window.clearTimeout(timer);
            setProgress(event.progress);
            if (event.progress.done) timer = window.setTimeout(() => setProgress(undefined), LINGER_MS);
        });
        return () => {
            window.clearTimeout(timer);
            unsubscribe();
        };
    }, [runtime]);
    if (!progress || !progress.total) return null;
    const { loaded, total, failed, done } = progress;
    if (failed) {
        return (
            <div className="workspace-column-loading" data-failed role="alert">
                <TriangleAlertIcon aria-hidden />
                <span>
                    Could not load {failed} of {total} column{total === 1 ? "" : "s"}
                </span>
            </div>
        );
    }
    return (
        <div className="workspace-column-loading" role="status">
            {!done && <LoaderCircleIcon className="workspace-card-spinner" aria-hidden />}
            <span>
                {done ? `Loaded ${total} column${total === 1 ? "" : "s"}` : `Loading columns ${loaded}/${total}`}
            </span>
        </div>
    );
}
