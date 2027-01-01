"""The routes the workspace reads and saves its views through (ADR 0028), for both servers.

Workspace views are kept in ``views_v2.json``, beside the pane views in ``views.json``. Each view is
checked against the schema generated from the workspace's zod one when it is saved, and when it is
served, so neither side ever misreads one.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Optional

from flask import jsonify, request

from mdvtools.logging_config import get_logger

from mdvtools.workspace_views import WorkspaceViewError

if TYPE_CHECKING:
    from mdvtools.mdvproject import MDVProject
    from mdvtools.project_router import ProjectBlueprintProtocol

logger = get_logger(__name__)

# what the workspace is told when the project's files could not be written: no paths
WRITE_FAILED = "The project's files could not be written"


def register_workspace_view_routes(
    project: "MDVProject",
    project_bp: "ProjectBlueprintProtocol",
    on_open: Optional[Callable[[str], object]] = None,
) -> None:
    """Serve and save the project's workspace views.

    ``on_open`` is told the name of each workspace view served, as ``/get_view`` records the pane
    views it serves.
    """

    def error(message: str, status: int):
        return jsonify({"success": False, "error": message}), status

    def read_only() -> bool:
        # access_level is only enforced by the catalog's auth hook; in single-project mode
        # state.json is the only thing saying whether the project is editable (as rename_datasource)
        return project.state.get("permission") != "edit"

    @project_bp.route("/get_workspace_view", methods=["POST"])
    def get_workspace_view():
        data = request.get_json(silent=True)
        if not isinstance(data, dict) or not isinstance(data.get("view"), str):
            return error("Request must contain JSON with 'view'", 400)
        try:
            view = project.get_workspace_view(data["view"])
        except WorkspaceViewError as e:
            # saved by a newer MDV, or not valid: the workspace says so rather than misreading it
            return error(str(e), 422)
        if view is not None and on_open is not None:
            on_open(data["view"])
        # null when the view has no workspace copy: the workspace then converts its pane view
        return jsonify({"view": view})

    @project_bp.route("/save_workspace_view", access_level="editable", methods=["POST"])
    def save_workspace_view():
        if read_only():
            return error("Project is read-only", 403)
        data = request.get_json(silent=True)
        if not isinstance(data, dict) or not isinstance(data.get("name"), str) or "view" not in data:
            return error("Request must contain JSON with 'name' and 'view'", 400)
        # the computed graph, when the view's charts use computed layers it must hold (a view saved
        # as a copy has copies of them): saved with the view, which the old /save_state would do
        graph = data.get("computed_graph")
        if graph is not None and not isinstance(graph, dict):
            return error("'computed_graph' must be an object", 400)
        try:
            project.save_workspace_view(data["name"], data["view"], graph)
        except (WorkspaceViewError, ValueError) as e:
            return error(str(e), 400)
        except OSError:
            # after any recovery the project makes; the path stays in the log, not the response
            logger.exception("Could not save workspace view")
            return error(WRITE_FAILED, 500)
        return jsonify({"success": True})

    @project_bp.route("/rename_workspace_view", access_level="editable", methods=["POST"])
    def rename_workspace_view():
        if read_only():
            return error("Project is read-only", 403)
        data = request.get_json(silent=True)
        if not isinstance(data, dict) or not isinstance(data.get("old_name"), str) or not isinstance(
            data.get("new_name"), str
        ):
            return error("Request must contain JSON with 'old_name' and 'new_name'", 400)
        try:
            project.rename_workspace_view(data["old_name"], data["new_name"])
        except ValueError as e:
            return error(str(e), 400)
        except OSError:
            # after any recovery the project makes; the path stays in the log, not the response
            logger.exception("Could not rename workspace view")
            return error(WRITE_FAILED, 500)
        return jsonify({"success": True})

    @project_bp.route("/delete_workspace_view", access_level="editable", methods=["POST"])
    def delete_workspace_view():
        if read_only():
            return error("Project is read-only", 403)
        data = request.get_json(silent=True)
        if not isinstance(data, dict) or not isinstance(data.get("name"), str):
            return error("Request must contain JSON with 'name'", 400)
        try:
            project.delete_workspace_view(data["name"])
        except ValueError as e:
            return error(str(e), 400)
        except OSError:
            # after any recovery the project makes; the path stays in the log, not the response
            logger.exception("Could not delete workspace view")
            return error(WRITE_FAILED, 500)
        return jsonify({"success": True})
