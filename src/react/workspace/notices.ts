/**
 * The workspace's own notices: whether a view was saved, and if not why, and what went wrong
 * building it. The old runtime's alerts are drawn under the workspace, which covers them, so the
 * workspace shows these itself, above everything.
 */
export type NoticeTone = "info" | "warning" | "danger";
export type Notice = { id: number; message: string; tone: NoticeTone };

/** How long a notice shows. One that says something failed stays until it is dismissed, so it can be read. */
const DURATION: Record<NoticeTone, number | undefined> = { info: 5000, warning: 10000, danger: undefined };

export class WorkspaceNotices {
    private notices: readonly Notice[] = [];
    private readonly listeners = new Set<() => void>();
    private nextId = 0;

    add(message: string, tone: NoticeTone) {
        const id = this.nextId++;
        // the same message again replaces the one showing, rather than stacking up
        this.notices = [...this.notices.filter((n) => n.message !== message), { id, message, tone }];
        this.emit();
        const duration = DURATION[tone];
        if (duration !== undefined) setTimeout(() => this.dismiss(id), duration);
    }

    dismiss(id: number) {
        if (!this.notices.some((n) => n.id === id)) return;
        this.notices = this.notices.filter((n) => n.id !== id);
        this.emit();
    }

    getSnapshot = (): readonly Notice[] => this.notices;

    subscribe = (listener: () => void): (() => void) => {
        this.listeners.add(listener);
        return () => this.listeners.delete(listener);
    };

    private emit() {
        for (const listener of this.listeners) listener();
    }
}
