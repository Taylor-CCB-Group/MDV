/** Shown in a card while its chart is built, as its view opens or again on a replaced store, or when that failed. */
import { LoaderCircleIcon, RotateCcwIcon, Trash2Icon, TriangleAlertIcon } from "lucide-react";
import type { CardBuild } from "./types";

type Props = {
    state: CardBuild;
    onRetry: () => void;
    onRemove: () => void;
};

const MESSAGES: Record<CardBuild, string> = {
    building: "Loading the chart…",
    rebuilding: "Rebuilding on the new data…",
    "build-failed": "This chart could not be built. Its settings are kept.",
    failed: "This chart could not be rebuilt on the new data. Its settings are kept.",
};

export default function RebuildPlaceholder({ state, onRetry, onRemove }: Props) {
    if (state === "building" || state === "rebuilding") {
        return (
            <div className="lab-slot workspace-card-placeholder" role="status">
                <LoaderCircleIcon className="workspace-card-spinner" aria-hidden />
                <span>{MESSAGES[state]}</span>
            </div>
        );
    }
    return (
        <div className="lab-slot workspace-card-placeholder" role="alert">
            <TriangleAlertIcon aria-hidden />
            <span>{MESSAGES[state]}</span>
            <div className="workspace-card-placeholder-actions">
                <button type="button" onClick={onRetry}>
                    <RotateCcwIcon aria-hidden />
                    Retry
                </button>
                <button type="button" onClick={onRemove}>
                    <Trash2Icon aria-hidden />
                    Remove
                </button>
            </div>
        </div>
    );
}
