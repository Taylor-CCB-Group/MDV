import { appInputEnv } from "./appInputEnv";
import { type DerivedDataSourceHost, ProjectComputed } from "./derivedDataSources";
import { ComputedGraphRuntime } from "./graphRuntime";
import { registerOps } from "./opRegistry";
import { anchorScreenOp } from "./ops/anchorScreen";
import { crossPcfOp } from "./ops/crossPcf";
import { patchGridOp } from "./ops/patchGrid";
import { zonalStatsOp } from "./ops/zonalStats";

registerOps(crossPcfOp, patchGridOp, zonalStatsOp, anchorScreenOp);

/**
 * The running app's computed graph: the valid analyses from the project's repository, which
 * `projectRuntime.ts` loads and puts in the config. A graph that cannot be used is reported, not
 * thrown: the project opens without it, views that use its datasources leave them out, and it is
 * not saved over. The bootstrap then attaches the analysis store, so saves go to the repository.
 */
export function createProjectComputed(host: DerivedDataSourceHost, graph?: unknown): ProjectComputed {
    const runtime = new ComputedGraphRuntime(appInputEnv);
    if (graph !== undefined) {
        runtime.load(graph);
        if (runtime.loadError) console.warn(runtime.loadError);
    }
    return new ProjectComputed(runtime, host);
}
