import CloseIcon from "@mui/icons-material/Close";
import { Dialog, DialogTitle, IconButton } from "@mui/material";
import { ErrorBoundary } from "react-error-boundary";
import DebugErrorComponent from "@/charts/dialogs/DebugErrorComponent";
import { PreviewChip } from "@/react/components/BrowserSettingsSection";
import { createMdvPortal } from "@/react/react_utils";
import { BaseDialog } from "@/utilities/Dialog";
import type { ProjectComputed } from "../../derivedDataSources";
import { GraphEditorRoot } from "./GraphEditor";

function GraphEditorDialogComponent({
    computed,
    initialSelection,
    onClose,
}: {
    computed: ProjectComputed;
    initialSelection?: string;
    onClose(): void;
}) {
    return (
        <Dialog
            open
            onClose={onClose}
            hideBackdrop
            disableEnforceFocus
            disableScrollLock
            maxWidth={false}
            // the charts behind stay usable: edits show in them as they recompute
            sx={{ pointerEvents: "none" }}
            PaperProps={{
                sx: { pointerEvents: "auto", width: "min(1320px, 96vw)", height: "min(820px, 90vh)", m: 1 },
            }}
        >
            <DialogTitle sx={{ display: "flex", alignItems: "center", gap: 1, py: 1 }}>
                Computed graph
                <PreviewChip />
                <span style={{ flex: 1 }} />
                <IconButton aria-label="Close" size="small" onClick={onClose}>
                    <CloseIcon fontSize="small" />
                </IconButton>
            </DialogTitle>
            <div style={{ flex: 1, minHeight: 0, borderTop: "1px solid var(--border_menu_bar_color, #ccc)" }}>
                <GraphEditorRoot computed={computed} initialSelection={initialSelection} />
            </div>
        </Dialog>
    );
}

/**
 * Opens the computed-graph editor over the project's graph, optionally with an item selected
 * (an `itemId`, such as `itemId.node(id)`).
 */
export class GraphEditorDialog extends BaseDialog {
    root: ReturnType<typeof createMdvPortal>;
    constructor(initialSelection?: string) {
        super({}, null);
        const computed: ProjectComputed = window.mdv.chartManager.computed;
        this.root = createMdvPortal(
            <ErrorBoundary
                FallbackComponent={({ error }) => (
                    <DebugErrorComponent error={error} title="Unexpected Error: please report to developers." />
                )}
            >
                <GraphEditorDialogComponent
                    computed={computed}
                    initialSelection={initialSelection}
                    onClose={() => this.close()}
                />
            </ErrorBoundary>,
            this.dialog,
            this,
        );
        this.outer.style.display = "none";
    }
    close(): void {
        super.close();
        this.root.unmount();
    }
}
