/** Shown in a card while its chart is built again on a replaced store, or when that failed. */
import { LoaderCircleIcon, RotateCcwIcon, Trash2Icon, TriangleAlertIcon } from "lucide-react";

type Props = {
    failed: boolean;
    onRetry: () => void;
    onRemove: () => void;
};

export default function RebuildPlaceholder({ failed, onRetry, onRemove }: Props) {
    if (!failed) {
        return (
            <div className="lab-slot workspace-card-placeholder" role="status">
                <LoaderCircleIcon className="workspace-card-spinner" aria-hidden />
                <span>Rebuilding on the new data…</span>
            </div>
        );
    }
    return (
        <div className="lab-slot workspace-card-placeholder" role="alert">
            <TriangleAlertIcon aria-hidden />
            <span>This chart could not be rebuilt on the new data. Its settings are kept.</span>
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
