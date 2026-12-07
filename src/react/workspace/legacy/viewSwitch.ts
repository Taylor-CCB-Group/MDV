import type { RuntimeEvent } from "../types";

/** What switching views needs from the legacy runtime. */
export type LegacyViews = {
    /** The view asked for last. ViewManager sets it before the view loads, and keeps it if loading fails. */
    current(): string;
    /** Clears the shown view and loads another; resolves to whether it loaded. A rejection counts as not loaded. */
    change(viewId: string): Promise<boolean>;
};

/**
 * Opens views, telling the workspace when one starts loading, is ready, or fails. A switch is decided by how it
 * ends, not by the runtime's `view_loaded`: that can arrive while the view is still being built, before it fails.
 */
export class ViewSwitch {
    /** The view whose charts are shown; none while a switch runs or after one failed. */
    private loaded: string | undefined;
    /** The switch running now; one that ends after another started is ignored. */
    private pending: object | undefined;

    constructor(
        private readonly views: LegacyViews,
        private readonly emit: (event: RuntimeEvent) => void,
    ) {
        this.loaded = views.current();
    }

    /** Call when the runtime reports a view has loaded. Outside a switch (a view added, say), that view is ready. */
    viewLoaded() {
        if (this.pending) return;
        this.loaded = this.views.current();
        this.emit({ type: "view-ready" });
    }

    /** Call when a view is renamed, so that the view shown keeps being known by its new name. */
    renamed(oldName: string, newName: string) {
        if (this.loaded === oldName) this.loaded = newName;
    }

    open(viewId: string) {
        if (!this.pending && viewId === this.loaded && viewId === this.views.current()) return;
        const pending = {};
        this.pending = pending;
        this.loaded = undefined;
        this.emit({ type: "view-loading" });
        void this.views
            .change(viewId)
            .catch(() => false)
            .then((ok) => {
                if (this.pending !== pending) return;
                this.pending = undefined;
                if (ok) {
                    // the view's name now, which a rename while it loaded has changed
                    this.loaded = this.views.current();
                    this.emit({ type: "view-ready" });
                } else this.emit({ type: "view-failed", viewId });
            });
    }
}
