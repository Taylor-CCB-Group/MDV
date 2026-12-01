import { appInputEnv } from "./appInputEnv";
import { type DerivedDataSourceHost, ProjectComputed } from "./derivedDataSources";
import { ComputedGraphRuntime } from "./graphRuntime";
import { registerOps } from "./opRegistry";
import { crossPcfOp } from "./ops/crossPcf";
import { patchGridOp } from "./ops/patchGrid";

registerOps(crossPcfOp, patchGridOp);

/**
 * The running app's computed graph, loaded from the project's state (`computed_graph`, beside the
 * datasources list) when it has one. A graph that cannot be used is reported, not thrown: the
 * project opens without it, and views that use its datasources leave them out.
 */
export function createProjectComputed(host: DerivedDataSourceHost, stored?: unknown): ProjectComputed {
    const runtime = new ComputedGraphRuntime(appInputEnv);
    if (stored !== undefined) {
        runtime.load(stored);
        if (runtime.loadError) console.warn(runtime.loadError);
    }
    return new ProjectComputed(runtime, host);
}
