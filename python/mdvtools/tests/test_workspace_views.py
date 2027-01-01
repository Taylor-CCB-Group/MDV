"""Workspace views are checked against the JSON Schema generated from the zod one (ADR 0028)."""

import copy

import pytest

from mdvtools.workspace_views import (
    WorkspaceViewError,
    check_workspace_view,
    workspace_view_version,
)

VIEW = {
    "version": 2,
    "charts": [
        {"id": "a1", "data": {"dataSource": "cells"}, "config": {"type": "scatter_plot", "param": ["x", "y"]}},
        {"id": "b2", "data": {"dataSource": "genes"}, "config": {"type": "row_chart"}},
    ],
    "layout": {
        "mode": "tiling",
        "grid": {"a1": {"x": 0, "y": 0, "w": 8, "h": 6}},
        "tiling": {"root": {"split": "row", "sizes": [60, 40], "children": ["a1", {"tabs": ["b2"], "active": "b2"}]}, "height": 600},
        "hidden": {"b2": {"x": 8, "y": 0, "w": 4, "h": 6}},
        "locked": ["a1"],
    },
    "highlights": [
        {"data": {"dataSource": "cells"}, "keys": ["c_0012", 40]},
        {"data": {"dataSource": "spots"}, "keys": [["region_1", 7]]},
    ],
    "links": [{"type": "chart_columnval_link", "source_chart": "a1", "target_charts": ["b2"]}],
    "viewImage": "data:image/png;base64,",
}


def changed(change) -> dict:
    view = copy.deepcopy(VIEW)
    change(view)
    return view


def test_a_view_as_the_workspace_saves_it_is_valid():
    assert check_workspace_view(VIEW) is VIEW


def test_the_version_is_the_schemas():
    assert workspace_view_version() == 2


def test_a_chart_config_keeps_what_its_chart_saves():
    # only the type is checked here; each chart type's own schema is checked in the browser
    view = changed(lambda v: v["charts"][0]["config"].update({"anything": {"nested": [1]}}))
    assert check_workspace_view(view) is view


@pytest.mark.parametrize(
    "change, where",
    [
        (lambda v: v.pop("layout"), "the view"),
        (lambda v: v["charts"][0].pop("data"), "charts/0"),
        (lambda v: v["charts"][1]["config"].pop("type"), "charts/1/config"),
        (lambda v: v["layout"]["grid"]["a1"].update({"w": 0}), "layout/grid/a1/w"),
        (lambda v: v["layout"].update({"mode": "free"}), "layout/mode"),
        (lambda v: v["highlights"][0]["keys"].append([]), "highlights/0/keys/2"),
        (lambda v: v.update({"dataSources": {}}), "the view"),
    ],
)
def test_an_invalid_view_is_refused_saying_where(change, where):
    with pytest.raises(WorkspaceViewError, match=f"Not a valid workspace view: {where}"):
        check_workspace_view(changed(change))


def test_a_view_from_a_newer_mdv_is_refused_as_newer():
    with pytest.raises(WorkspaceViewError, match="saved by a newer MDV"):
        check_workspace_view(changed(lambda v: v.update({"version": 3, "somethingNew": True})))


def test_an_older_version_is_not_valid():
    with pytest.raises(WorkspaceViewError, match="Not a valid workspace view: version"):
        check_workspace_view(changed(lambda v: v.update({"version": 1})))


def test_not_an_object_is_refused():
    with pytest.raises(WorkspaceViewError, match="must be a JSON object"):
        check_workspace_view([VIEW])


# --- stored in views_v2.json, beside the pane views ------------------------------------------------

import json  # noqa: E402
import os  # noqa: E402

from flask import Flask  # noqa: E402

from mdvtools.mdvproject import MDVProject  # noqa: E402
from mdvtools.project_router import ProjectBlueprint  # noqa: E402
from mdvtools.server import create_app  # noqa: E402
from mdvtools.server_extension import MDVServerOptions  # noqa: E402
from mdvtools.websocket import mdv_socketio  # noqa: E402

PANE_VIEW = {"dataSources": {"cells": {}}, "initialCharts": {"cells": [{"id": "p1", "type": "table_chart", "param": ["gene"]}]}}


def project_with_a_pane_view(tmp_path) -> MDVProject:
    project = MDVProject(str(tmp_path / "p"))
    project.set_view("panes", copy.deepcopy(PANE_VIEW), make_default=True)
    return project


def test_a_project_has_no_views_v2_json_until_a_workspace_view_is_saved(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    assert project.workspace_views == {}
    assert project.get_workspace_view("panes") is None
    assert not os.path.exists(project.workspaceviewsfile)


def test_saving_writes_views_v2_json_lists_the_view_and_leaves_views_json(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    project.save_workspace_view("fresh", VIEW)
    with open(project.workspaceviewsfile) as f:
        assert set(json.load(f)) == {"panes", "fresh"}
    assert project.get_workspace_view("fresh") == VIEW
    # the pane view is left as it was: migration is one-way
    assert project.views == {"panes": PANE_VIEW}
    assert project.state["all_views"] == ["panes", "fresh"]


def test_an_invalid_view_is_refused_before_anything_is_written(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    with pytest.raises(WorkspaceViewError):
        project.save_workspace_view("bad", changed(lambda v: v.pop("charts")))
    with pytest.raises(ValueError, match="cannot be empty"):
        project.save_workspace_view("  ", VIEW)
    assert not os.path.exists(project.workspaceviewsfile)
    assert project.state["all_views"] == ["panes"]


def test_a_stored_view_this_mdv_cannot_read_is_refused_when_served(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.workspace_views = {"future": changed(lambda v: v.update({"version": 3}))}
    with pytest.raises(WorkspaceViewError, match="newer MDV"):
        project.get_workspace_view("future")


def test_rename_renames_the_view_in_both_files_and_the_list(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    project.rename_workspace_view("panes", "renamed")
    assert set(project.workspace_views) == {"renamed"}
    assert set(project.views) == {"renamed"}
    assert project.views["renamed"]["name"] == "renamed"
    assert project.state["all_views"] == ["renamed"]
    assert project.state["initial_view"] == "renamed"


def test_rename_refuses_a_name_taken_in_either_file(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("fresh", VIEW)
    with pytest.raises(ValueError, match="already exists"):
        project.rename_workspace_view("fresh", "panes")
    with pytest.raises(ValueError, match="does not exist"):
        project.rename_workspace_view("missing", "other")


def test_delete_removes_the_view_from_both_files_so_it_does_not_come_back_converted(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    project.save_workspace_view("fresh", VIEW)
    project.delete_workspace_view("panes")
    assert set(project.workspace_views) == {"fresh"}
    assert project.views == {}
    assert project.state["all_views"] == ["fresh"]
    assert project.state["initial_view"] == "fresh"
    with pytest.raises(ValueError, match="does not exist"):
        project.delete_workspace_view("panes")


def test_views_can_be_reordered_with_workspace_only_views_among_them(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("fresh", VIEW)
    project.reorder_views(["fresh", "panes"])
    assert project.state["all_views"] == ["fresh", "panes"]


def test_a_column_a_workspace_view_uses_cannot_be_deleted(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.add_datasource("cells", __import__("pandas").DataFrame({"gene": ["a", "b"], "x": [1.0, 2.0]}), add_to_view=None)
    view = changed(lambda v: v["charts"][0].update({"data": {"dataSource": "cells"}, "config": {"type": "table_chart", "param": ["gene"]}}))
    project.save_workspace_view("ws", view)
    with pytest.raises(ValueError, match="ws"):
        project.soft_delete_column("cells", "gene")
    # a column no view uses still can be
    assert project.soft_delete_column("cells", "x") is True


# --- through the server: what the workspace does ---------------------------------------------------


@pytest.fixture
def client_and_project(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.set_editable(True)
    app = Flask(__name__)
    mdv_socketio(app)
    ProjectBlueprint.register_app(app)
    create_app(project, MDVServerOptions(app=app, open_browser=False, websocket=False))
    yield app.test_client(), project
    ProjectBlueprint.blueprints.pop(project.id, None)


def test_the_workspace_saves_reads_renames_and_deletes_its_views(client_and_project):
    client, project = client_and_project
    base = f"/project/{project.id}"

    def post(route, body):
        return client.post(f"{base}/{route}", json=body, follow_redirects=True)

    # no workspace copy yet: the workspace converts the pane view
    assert post("get_workspace_view", {"view": "panes"}).json == {"view": None}
    assert post("save_workspace_view", {"name": "panes", "view": VIEW}).json == {"success": True}
    assert post("get_workspace_view", {"view": "panes"}).json == {"view": VIEW}

    refused = post("save_workspace_view", {"name": "bad", "view": changed(lambda v: v.pop("layout"))})
    assert refused.status_code == 400
    assert "Not a valid workspace view" in refused.json["error"]

    assert post("rename_workspace_view", {"old_name": "panes", "new_name": "renamed"}).json == {"success": True}
    assert post("get_workspace_view", {"view": "renamed"}).json == {"view": VIEW}
    assert post("delete_workspace_view", {"name": "renamed"}).json == {"success": True}
    assert post("get_workspace_view", {"view": "renamed"}).json == {"view": None}
    assert project.views == {}


def test_a_view_from_a_newer_mdv_is_not_served(client_and_project):
    client, project = client_and_project
    project.workspace_views = {"future": changed(lambda v: v.update({"version": 3}))}
    served = client.post(f"/project/{project.id}/get_workspace_view", json={"view": "future"}, follow_redirects=True)
    assert served.status_code == 422
    assert "newer MDV" in served.json["error"]


def test_a_request_without_its_fields_is_refused(client_and_project):
    client, project = client_and_project
    base = f"/project/{project.id}"
    assert client.post(f"{base}/get_workspace_view", json={}, follow_redirects=True).status_code == 400
    assert client.post(f"{base}/save_workspace_view", json={"name": "x"}, follow_redirects=True).status_code == 400


# --- found in review --------------------------------------------------------------------------------


@pytest.mark.parametrize("number", [float("nan"), float("inf"), float("-inf")])
def test_a_number_json_has_no_way_to_write_is_refused(number, tmp_path):
    # JSON Schema has no NaN or infinity, and the workspace reads only JSON
    with pytest.raises(WorkspaceViewError, match="Not a valid workspace view"):
        check_workspace_view(changed(lambda v: v["layout"]["tiling"].update({"height": number})))
    project = project_with_a_pane_view(tmp_path)
    with pytest.raises(WorkspaceViewError):
        project.save_workspace_view("bad", changed(lambda v: v["layout"]["grid"]["a1"].update({"x": number})))
    assert not os.path.exists(project.workspaceviewsfile)


def test_a_views_workspace_copy_is_saved_under_its_own_name_untrimmed(tmp_path):
    # as set_view keeps a pane view's name: the workspace opens the copy by the name the view has
    project = project_with_a_pane_view(tmp_path)
    project.set_view(" spaced ", copy.deepcopy(PANE_VIEW))
    project.save_workspace_view(" spaced ", VIEW)
    assert project.get_workspace_view(" spaced ") == VIEW
    assert project.get_workspace_view("spaced") is None


def test_the_computed_graph_is_saved_with_the_view_and_checked_first(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    graph = {"schemaVersion": 1, "nodes": [{"id": "n1"}], "edges": []}
    project.save_workspace_view("fresh", VIEW, graph)
    assert project.computed_graph == graph
    with pytest.raises(ValueError, match="not unique"):
        project.save_workspace_view("other", VIEW, {"schemaVersion": 1, "nodes": [{"id": "n"}, {"id": "n"}]})
    # neither the graph nor the view was written
    assert project.computed_graph == graph
    assert project.get_workspace_view("other") is None


def failing_writes_to(monkeypatch, path):
    """Make writing the file at `path` fail, as a full disk would."""
    import mdvtools.mdvproject as mdvproject_module

    real = mdvproject_module.save_json

    def save_json(target, value, *args, **kwargs):
        if target == path:
            raise OSError("disk full")
        return real(target, value, *args, **kwargs)

    monkeypatch.setattr(mdvproject_module, "save_json", save_json)


def assert_renamed(project, old, new):
    assert old not in project.workspace_views and new in project.workspace_views
    assert old not in project.views and new in project.views
    assert project.state["all_views"] == [new]
    assert project.state["initial_view"] == new


def test_a_rename_that_failed_after_the_workspace_file_is_finished_by_asking_again(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    failing_writes_to(monkeypatch, project.viewsfile)
    with pytest.raises(OSError):
        project.rename_workspace_view("panes", "renamed")
    # part done: the workspace copy has the new name, the pane view and the list the old one
    assert "renamed" in project.workspace_views and "panes" in project.views
    monkeypatch.undo()
    project.rename_workspace_view("panes", "renamed")
    assert_renamed(project, "panes", "renamed")


def test_a_rename_that_failed_writing_the_list_is_finished_by_asking_again(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    failing_writes_to(monkeypatch, project.statefile)
    with pytest.raises(OSError):
        project.rename_workspace_view("panes", "renamed")
    monkeypatch.undo()
    project.rename_workspace_view("panes", "renamed")
    assert_renamed(project, "panes", "renamed")


def test_a_rename_onto_a_listed_view_is_still_refused(tmp_path):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("fresh", VIEW)
    # "fresh" is only in views_v2.json, and "panes" only in views.json: listed, so taken
    with pytest.raises(ValueError, match="already exists"):
        project.rename_workspace_view("panes", "fresh")


def test_a_delete_that_failed_writing_the_list_is_finished_by_asking_again(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    project.save_workspace_view("fresh", VIEW)
    failing_writes_to(monkeypatch, project.statefile)
    with pytest.raises(OSError):
        project.delete_workspace_view("panes")
    # both copies are gone, but the list and the default still name it
    assert "panes" not in project.workspace_views and "panes" not in project.views
    assert "panes" in project.state["all_views"]
    monkeypatch.undo()
    project.delete_workspace_view("panes")
    assert project.state["all_views"] == ["fresh"]
    assert project.state["initial_view"] == "fresh"


def test_the_route_saves_the_computed_graph_given_with_the_view(client_and_project):
    client, project = client_and_project
    base = f"/project/{project.id}"
    graph = {"schemaVersion": 1, "nodes": [{"id": "fork"}], "edges": []}
    saved = client.post(
        f"{base}/save_workspace_view", json={"name": "copy", "view": VIEW, "computed_graph": graph}, follow_redirects=True
    )
    assert saved.json == {"success": True}
    assert project.computed_graph == graph
    refused = client.post(
        f"{base}/save_workspace_view", json={"name": "x", "view": VIEW, "computed_graph": []}, follow_redirects=True
    )
    assert refused.status_code == 400


def test_a_save_that_could_not_list_its_view_leaves_no_workspace_copy(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    failing_writes_to(monkeypatch, project.statefile)
    with pytest.raises(OSError):
        project.save_workspace_view("fresh", VIEW)
    monkeypatch.undo()
    # an unlisted copy would be opened in place of a view later renamed "fresh"
    assert "fresh" not in project.workspace_views
    assert "fresh" not in project.state["all_views"]


def test_a_save_that_could_not_list_its_view_puts_back_the_copy_it_replaced(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    project.save_workspace_view("panes", VIEW)
    state = project.state
    state["all_views"].remove("panes")
    project.state = state
    failing_writes_to(monkeypatch, project.statefile)
    with pytest.raises(OSError):
        project.save_workspace_view("panes", changed(lambda v: v.update({"viewImage": "new"})))
    monkeypatch.undo()
    assert project.workspace_views["panes"] == VIEW


def test_a_read_only_project_refuses_workspace_writes(client_and_project):
    client, project = client_and_project
    project.workspace_views = {"panes": VIEW}
    project.set_editable(False)
    base = f"/project/{project.id}"
    for route, body in [
        ("save_workspace_view", {"name": "x", "view": VIEW}),
        ("rename_workspace_view", {"old_name": "panes", "new_name": "y"}),
        ("delete_workspace_view", {"name": "panes"}),
    ]:
        refused = client.post(f"{base}/{route}", json=body, follow_redirects=True)
        assert refused.status_code == 403, route
        assert refused.json["error"] == "Project is read-only"
    assert project.workspace_views == {"panes": VIEW}
    # reading is still allowed
    assert client.post(f"{base}/get_workspace_view", json={"view": "panes"}, follow_redirects=True).json == {"view": VIEW}


def test_a_rolled_back_save_keeps_a_copy_another_save_wrote_meanwhile(tmp_path, monkeypatch):
    project = project_with_a_pane_view(tmp_path)
    real_state = type(project).state

    def state_write_fails_after_another_save(self, value):
        # another save lands between this save's view write and its listing
        views = self.workspace_views
        views["other"] = VIEW
        self.workspace_views = views
        raise OSError("disk full")

    monkeypatch.setattr(type(project), "state", property(real_state.fget, state_write_fails_after_another_save))
    with pytest.raises(OSError):
        project.save_workspace_view("fresh", VIEW)
    monkeypatch.undo()
    assert "fresh" not in project.workspace_views
    assert project.workspace_views["other"] == VIEW


def test_a_write_failure_is_answered_with_a_message_and_no_path(client_and_project, monkeypatch):
    client, project = client_and_project
    project.workspace_views = {"panes": VIEW}
    failing_writes_to(monkeypatch, project.workspaceviewsfile)
    base = f"/project/{project.id}"
    for route, body in [
        ("save_workspace_view", {"name": "x", "view": VIEW}),
        ("rename_workspace_view", {"old_name": "panes", "new_name": "y"}),
        ("delete_workspace_view", {"name": "panes"}),
    ]:
        failed = client.post(f"{base}/{route}", json=body, follow_redirects=True)
        assert failed.status_code == 500, route
        assert failed.json == {"success": False, "error": "The project's files could not be written"}


def test_workspace_writes_in_one_process_wait_for_one_another(tmp_path):
    import threading

    project = project_with_a_pane_view(tmp_path)
    # another thread's write is under way
    project._workspace_writes.acquire()
    saving = threading.Thread(target=project.save_workspace_view, args=("fresh", VIEW))
    saving.start()
    saving.join(0.3)
    assert saving.is_alive() and "fresh" not in project.workspace_views
    project._workspace_writes.release()
    saving.join(5)
    assert "fresh" in project.workspace_views
