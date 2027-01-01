import type { WorkspaceLayout } from "@/charts/schemas/WorkspaceViewSchema";
import type { ProjectComputed } from "@/computed/derivedDataSources";
/** PROTOTYPE — what the workspace needs from the runtime that owns its charts and data. */
import type { CardRuntime, ChartSummary } from "@/react/chartCard/types";
import type { DataSourceSummary, InspectorRuntime } from "@/react/inspector/types";
import type { Layout12 } from "@/react/layout/engine";
import type { Pane } from "@/react/layout/tiling";
import type { ColumnProgressState } from "./runtime/columnProgress";
import type { Arrangement } from "./runtime/workspaceView";

export type ViewSnapshot = {
    /** the view is still being read, so its charts have no cards yet: the workspace shows it loading */
    loading?: boolean;
    viewId: string;
    availableViews: readonly string[];
    dataSources: readonly DataSourceSummary[];
    charts: readonly ChartSummary[];
    layout: Layout12;
    /** the view's charts where its old panes had them, from which its first tiling is made */
    panes: readonly Pane[];
    /**
     * charts of the view still being built: each has its card, which shows it building until a
     * "chart-built" event says it is ready or could not be built
     */
    building?: readonly string[];
    /** charts of the view that could not be built: each has its card, which says so */
    failed?: readonly string[];
    /** the view could not be read: the workspace says so, and offers to try again */
    viewFailed?: boolean;
    /** how the view was arranged when it was saved; a view converted from panes has none, and opens on the grid */
    arrangement?: Arrangement;
};

export type RuntimeEvent =
    | { type: "view-loading" | "view-ready" | "data-changed" }
    /** the view shown was saved as it is now */
    /** the view shown was saved; `layout` is the one read for the save, so edits made since stay unsaved */
    | { type: "view-saved"; layout: WorkspaceLayout }
    | { type: "chart-added"; chart: ChartSummary; copyOf?: string }
    /** a chart of the view being opened was built (`chart`), or could not be (no `chart`) */
    | { type: "chart-built"; chartId: string; chart?: ChartSummary }
    /** the columns charts are loading, as the old runtime counts them for its "Loading columns" alert */
    | { type: "columns-progress"; progress: ColumnProgressState }
    | { type: "chart-changed"; chart: ChartSummary }
    | { type: "chart-removed"; chartId: string }
    /** a data source's store was replaced, and its charts are being built again on the new one */
    | { type: "data-source-rebuilding"; dataSource: string }
    /** a data source's charts were rebuilt: `chartIds` are those on it now; any other it had failed */
    | { type: "data-source-rebuilt"; dataSource: string; chartIds: readonly string[] }
    /** the chart asked to show one of its panels (see `chartPanels`), which it would otherwise open as a dialog */
    | { type: "panel-requested"; chartId: string; panel: string }
    /** a view asked for with `openView` did not load; the view it replaced is already gone */
    | { type: "view-failed"; viewId: string }
    /** the project's views, or the current one's name, changed without a view loading: a rename, say */
    | { type: "views-changed"; viewId: string; availableViews: readonly string[] };

/** The parts of the saved-view candidate (ADR 0026) that the runtime owns. */
export type ExportedView = {
    dataSources: Record<string, Record<string, never>>;
    charts: { id: string; dataSource: string; config: unknown }[];
    links: unknown[];
};

export interface WorkspaceRuntime extends CardRuntime, InspectorRuntime {
    readonly editable: boolean;
    snapshot(): ViewSnapshot;
    subscribe(listener: (event: RuntimeEvent) => void): () => void;
    dataSourceSummaries(): DataSourceSummary[];
    exportView(): ExportedView;
    /** The element a hosted chart puts its selection tools in; empty if it has none. */
    toolHost(chartId: string): HTMLElement;
    canHide(chartId: string): boolean;
    /** Builds a chart that failed to rebuild again; announced by a "data-source-rebuilt" event. */
    retryChart(chartId: string): Promise<void>;
    canFullscreen(chartId: string): boolean;
    /** The data sources a chart can be added from. */
    chartSources(): { name: string; label: string }[];
    openAddChart(dataSource: string): void;
    openUpload(): Promise<void>;
    /** Whether the project has views to save, add and delete. */
    readonly hasViews: boolean;
    /**
     * Where the runtime reads the view's layout when it saves it, as the workspace has it. Returns
     * how to stop.
     */
    setLayoutSource(source: () => WorkspaceLayout): () => void;
    /**
     * Where the runtime takes a thumbnail of the workspace when it saves the view, if it saves one.
     * Returns how to stop.
     */
    setImageSource?(source: () => Promise<string | undefined>): () => void;
    /** What the Save items say saving writes, if it is not the workspace's own view. */
    readonly saveNote?: string;
    /** Saves the view; a "view-saved" event says when it has been. */
    saveView(): Promise<void>;
    saveViewAs(): void;
    deleteView(): void;
    openView(viewId: string): void;
    /** Shows every view with its thumbnail, to search, open, rename and reorder. */
    openGallery(): void;
    addView(): void;
    getTheme(): "dark" | "light";
    toggleTheme(): "dark" | "light";
    /** The project's computed graph, for the graph view over the canvas; none when the host has no graph. */
    readonly computed: ProjectComputed | undefined;
}
