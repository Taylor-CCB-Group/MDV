import type { DataSource } from "@/charts/charts";
import { type AnalysisLoad, AnalysisStore } from "@/computed/analysisStore";
import { COMPUTED_GRAPH_SCHEMA_VERSION } from "@/computed/computedSpec";
import { fetchJsonConfig, getDataLoader, setProjectRoot } from "@/dataloaders/DataLoaderUtil";
import { repositoryAccess } from "@/repository/repositoryClient";
import { getApiRootFromDir, getProjectDirFromLocation } from "@/utils/mdvRouting";

export type ProjectBootstrapContext = {
    urlParams: URLSearchParams;
    isPopout: boolean;
    dir: string;
    root: string;
    staticFolder: boolean;
    projectId: string;
    apiRoot: string;
};

export type LoadedProjectRuntime = {
    datasources: DataSource[];
    config: any;
    views: any;
    dataLoader: ReturnType<typeof getDataLoader>;
    permission: boolean;
    staticFolder: boolean;
    root: string;
    dir: string;
    analyses: ProjectAnalyses;
};

/** The project's analyses as they loaded, and where saves go (none in a static build). */
export type ProjectAnalyses = { store?: AnalysisStore; load: AnalysisLoad; error?: string };

/** Whether a project file exists, without reading it. */
async function fileExists(url: string): Promise<boolean> {
    try {
        return (await fetch(url, { method: "HEAD" })).ok;
    } catch {
        return false;
    }
}

const noAnalyses = (legacyNotice: boolean): AnalysisLoad => ({
    graph: { schemaVersion: COMPUTED_GRAPH_SCHEMA_VERSION, nodes: [] },
    analyses: [],
    legacyNotice,
});

/**
 * Load the analyses from the project's repository at `root`. `computed_graph.json`, from before
 * analyses, is never read: if it exists and there are no analyses, a notice says its nodes aren't
 * loaded. A static build reads a copied repository but can't save to it, so it gets no store.
 */
export async function loadProjectAnalyses(root: string, isStatic: boolean): Promise<ProjectAnalyses> {
    const legacyGraphExists = () => fileExists(`${root}/computed_graph.json`);
    const store = new AnalysisStore(repositoryAccess(`${root}/repository`), {
        legacyGraphExists,
        // the ops, without the rest of the app, so saved settings are checked however the load races
        opsReady: () => import("@/computed/registerMdvOps"),
    });
    try {
        const load = await store.load();
        return isStatic ? { load } : { store, load };
    } catch (e) {
        const error = `The project's analyses could not be loaded: ${e instanceof Error ? e.message : String(e)}`;
        console.warn(error);
        return { load: noAnalyses(false), error };
    }
}

function normalizeRoot(dir: string) {
    return dir.endsWith("/") ? dir.slice(0, -1) : dir;
}

export function getProjectBootstrapContext(): ProjectBootstrapContext {
    const urlParams = new URLSearchParams(window.location.search);
    const isPopout = urlParams.get("popout") === "true";
    const dir = isPopout ? "" : getProjectDirFromLocation();
    const root = normalizeRoot(dir);
    const staticFolder = urlParams.get("static") !== null;
    const projectId = dir.split("/").pop() ?? "";
    const apiRoot = getApiRootFromDir(root);

    return { urlParams, isPopout, dir, root, staticFolder, projectId, apiRoot };
}

export async function loadProjectRuntime(context: ProjectBootstrapContext): Promise<LoadedProjectRuntime> {
    const { root, dir, staticFolder, urlParams } = context;
    setProjectRoot(root);

    // started with the rest; a project whose state says it is static drops the store below
    const repositoryAnalyses = loadProjectAnalyses(root, staticFolder);
    const [datasources, config, views] = await Promise.all([
        fetchJsonConfig<DataSource[]>(`${root}/datasources.json`, root, false),
        fetchJsonConfig(`${root}/state.json`, root, false),
        fetchJsonConfig(`${root}/views.json`, root, false),
    ]);

    config.popouturl = undefined;
    const permission = config?.permission === "edit";
    const view = urlParams.get("view");
    if (config.all_views && view && config.all_views.indexOf(view) !== -1) {
        config.initial_view = view;
    }

    const isStatic = staticFolder || config.static || false;
    const loaded = await repositoryAnalyses;
    const analyses: ProjectAnalyses = isStatic ? { load: loaded.load, error: loaded.error } : loaded;
    // the valid analyses, as one graph: ChartManager reads it from here
    config.computed_graph = analyses.load.graph;
    const dataLoader = getDataLoader(isStatic, datasources, views, dir);

    return {
        datasources,
        config,
        views,
        dataLoader,
        permission,
        staticFolder: isStatic,
        root,
        dir,
        analyses,
    };
}
