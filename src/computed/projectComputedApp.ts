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
 * The running app's computed graph, loaded from the project's `computed_graph.json` (beside the
 * datasources list; `projectRuntime.ts` puts it in the config, as null when the file could not
 * be read). A graph that cannot be used is reported, not thrown: the project opens without it,
 * views that use its datasources leave them out, and it is not saved over.
 */
export function createProjectComputed(host: DerivedDataSourceHost, stored?: unknown): ProjectComputed {
    const runtime = new ComputedGraphRuntime(appInputEnv);
    if (stored !== undefined) {
        runtime.load(stored);
        if (runtime.loadError) console.warn(runtime.loadError);
    }
    return new ProjectComputed(runtime, host, stored !== undefined);
}
