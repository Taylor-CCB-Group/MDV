/**
 * Where workspace views are kept (ADR 0028): `views_v2.json`, through the project's
 * `*_workspace_view` routes, which check each view against the committed schema. A view saved
 * here is never written back into `views.json`.
 */
import type { WorkspaceView } from "@/charts/schemas/WorkspaceViewSchema";
import type { ComputedGraph } from "@/computed/computedSpec";

/** Said when the server has no workspace view routes: its MDV is older than this one. */
export const TOO_OLD = "This server's MDV is too old to save workspace views: its Python needs updating";

export interface WorkspaceViewStore {
    /** The view's workspace copy, unchecked, or null if it has none (it is then a pane view to convert). */
    load(viewId: string): Promise<unknown>;
    /**
     * Saves the view's workspace copy, and `graph`, the project's computed graph, if given: the
     * computed layers its charts use (copies of them, for a view saved as a copy) are saved with it.
     */
    save(viewId: string, view: WorkspaceView, graph?: ComputedGraph): Promise<void>;
    /** Renames the view wherever it is, workspace copy and pane view alike. */
    rename(oldName: string, newName: string): Promise<void>;
    /** Deletes the view wherever it is, so a pane view left behind does not open in its place. */
    remove(viewId: string): Promise<void>;
}

/** The project server's store. A server without the routes (a static folder) has no workspace copies. */
export function serverViewStore(root: string): WorkspaceViewStore {
    const post = async (route: string, body: object): Promise<unknown> => {
        const response = await fetch(`${root}/${route}`, {
            method: "POST",
            body: JSON.stringify(body),
            headers: { Accept: "application/json", "Content-Type": "application/json" },
        });
        const json: unknown = await response.json().catch(() => undefined);
        if (response.status === 404 || response.status === 405) throw new ViewStoreError(response.status, TOO_OLD);
        if (!response.ok) throw new ViewStoreError(response.status, errorOf(json) ?? response.statusText);
        return json;
    };
    return {
        async load(viewId) {
            try {
                const json = await post("get_workspace_view", { view: viewId });
                return typeof json === "object" && json !== null && "view" in json ? json.view : null;
            } catch (error) {
                if (error instanceof ViewStoreError && (error.status === 404 || error.status === 405)) return null;
                throw error;
            }
        },
        save: async (viewId, view, graph) =>
            void (await post("save_workspace_view", {
                name: viewId,
                view,
                ...(graph ? { computed_graph: graph } : {}),
            })),
        rename: async (oldName, newName) =>
            void (await post("rename_workspace_view", { old_name: oldName, new_name: newName })),
        remove: async (viewId) => void (await post("delete_workspace_view", { name: viewId })),
    };
}

/** A static folder's: it has no server to keep workspace copies, so its views are only its pane views. */
export const noWorkspaceCopies: WorkspaceViewStore = {
    load: async () => null,
    save: refuse,
    rename: refuse,
    remove: refuse,
};

async function refuse(): Promise<never> {
    throw new Error("This project is a static folder, which keeps no workspace views");
}

export class ViewStoreError extends Error {
    constructor(
        readonly status: number,
        message: string,
    ) {
        super(message);
    }
}

function errorOf(json: unknown): string | undefined {
    if (typeof json !== "object" || json === null || !("error" in json)) return undefined;
    return typeof json.error === "string" ? json.error : undefined;
}
