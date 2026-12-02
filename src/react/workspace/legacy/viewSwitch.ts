import type { RuntimeEvent } from "../types";

/** What switching views needs from the legacy runtime. */
export type LegacyViews = {
    /** The view asked for last. ViewManager sets it before the view loads, and keeps it if loading fails. */
    current(): string;
    /** Clears the shown view and loads another; resolves to whether it loaded. A rejection counts as not loaded. */
    change(viewId: string): Promise<boolean>;
};

/** Opens views, telling the workspace when one starts loading and when one fails to. */
export class ViewSwitch {
    /** The view whose charts are shown. */
    private loaded: string;

    constructor(
        private readonly views: LegacyViews,
        private readonly emit: (event: RuntimeEvent) => void,
    ) {
        this.loaded = views.current();
    }

    /** Call when the runtime reports a view has loaded, by whatever route. */
    viewLoaded() {
        this.loaded = this.views.current();
    }

    open(viewId: string) {
        // a view that failed to load is current but not shown, so it can be asked for again
        if (viewId === this.loaded && viewId === this.views.current()) return;
        this.emit({ type: "view-loading" });
        void this.views
            .change(viewId)
            .catch(() => false)
            .then((loaded) => {
                if (!loaded) this.emit({ type: "view-failed", viewId });
            });
    }
}
