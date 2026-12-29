/** The workspace's notices, top right over the canvas: what was saved, and what went wrong, and why. */
import { CircleAlertIcon, CircleCheckIcon, TriangleAlertIcon, XIcon } from "lucide-react";
import { useSyncExternalStore } from "react";
import type { NoticeTone, WorkspaceNotices } from "../notices";

const ICONS: Record<NoticeTone, typeof CircleCheckIcon> = {
    info: CircleCheckIcon,
    warning: TriangleAlertIcon,
    danger: CircleAlertIcon,
};

export default function Notices({ notices }: { notices: WorkspaceNotices }) {
    const shown = useSyncExternalStore(notices.subscribe, notices.getSnapshot);
    return (
        <div className="workspace-notices" aria-live="polite">
            {shown.map(({ id, message, tone }) => {
                const Icon = ICONS[tone];
                return (
                    <div
                        key={id}
                        className={`workspace-notice is-${tone}`}
                        role={tone === "danger" ? "alert" : "status"}
                    >
                        <Icon className="workspace-notice-icon" aria-hidden="true" />
                        <span className="workspace-notice-message">{message}</span>
                        <button
                            type="button"
                            className="workspace-notice-close"
                            aria-label="Dismiss"
                            onClick={() => notices.dismiss(id)}
                        >
                            <XIcon aria-hidden="true" />
                        </button>
                    </div>
                );
            })}
        </div>
    );
}
