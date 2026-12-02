"""The project's computed graph: stored in computed_graph.json, saved through save_state."""

import json
import os

import pytest
from flask import Flask

from mdvtools.mdvproject import MDVProject
from mdvtools.project_router import ProjectBlueprint
from mdvtools.server import create_app
from mdvtools.server_extension import MDVServerOptions
from mdvtools.websocket import mdv_socketio


def graph(*ids: str, version: int = 1) -> dict:
    return {
        "schemaVersion": version,
        "nodes": [
            {
                "id": i,
                "op": "patchGrid",
                "opVersion": 1,
                "inputs": {},
                "params": {"size": 300},
                "output": {"kind": "value", "type": "x"},
            }
            for i in ids
        ],
    }


def test_a_new_project_has_no_computed_graph(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    assert project.computed_graph is None
    assert not os.path.exists(project.computedgraphfile)


def test_save_state_writes_the_graph_beside_the_datasources(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.save_state({"computed_graph": graph("patches")})
    assert project.computed_graph == graph("patches")
    with open(project.computedgraphfile) as f:
        assert json.load(f)["nodes"][0]["id"] == "patches"
    # the datasources list and state are not where it lives
    assert "computed_graph" not in project.state
    assert project.datasources == []


def test_a_state_without_the_graph_leaves_it_alone(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.save_state({"computed_graph": graph("patches")})
    project.save_state({"updatedColumns": {}})
    assert project.computed_graph == graph("patches")


def test_an_emptied_graph_is_saved_empty(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.save_state({"computed_graph": graph("patches")})
    project.save_state({"computed_graph": graph()})
    assert project.computed_graph == graph()


@pytest.mark.parametrize(
    "bad",
    [
        [],
        {"nodes": []},
        {"schemaVersion": 0, "nodes": []},
        {"schemaVersion": True, "nodes": []},
        {"schemaVersion": 1, "nodes": {}},
        {"schemaVersion": 1, "nodes": [{"op": "x"}]},
        {"schemaVersion": 1, "nodes": [{"id": "a"}, {"id": "a"}]},
    ],
)
def test_an_invalid_graph_is_refused_before_anything_is_written(tmp_path, bad):
    project = MDVProject(str(tmp_path / "p"))
    view = {"dataSources": {}, "initialCharts": {}}
    with pytest.raises(ValueError):
        project.save_state({"currentView": "v", "view": view, "computed_graph": bad})
    assert project.computed_graph is None
    assert "v" not in project.views


def test_a_graph_from_a_newer_mdv_is_not_replaced_by_an_older_one(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.computed_graph = graph("future", version=2)
    with pytest.raises(ValueError, match="newer MDV"):
        project.computed_graph = graph("past", version=1)
    assert project.computed_graph == graph("future", version=2)


def test_a_save_with_an_older_graph_writes_nothing(tmp_path):
    project = MDVProject(str(tmp_path / "p"))
    project.computed_graph = graph("future", version=2)
    view = {"dataSources": {}, "initialCharts": {}}
    with pytest.raises(ValueError, match="newer MDV"):
        project.save_state({"currentView": "v", "view": view, "computed_graph": graph("past", version=1)})
    assert "v" not in project.views
    assert project.computed_graph == graph("future", version=2)
    # the same version, or no graph at all, saves as before
    project.save_state({"currentView": "v", "view": view, "computed_graph": graph("next", version=2)})
    assert "v" in project.views
    assert project.computed_graph == graph("next", version=2)


# --- through the server: what the frontend does ------------------------------------------------

@pytest.fixture
def client_and_project(tmp_path):
    project = MDVProject(str(tmp_path / "project"))
    project.set_editable(True)
    app = Flask(__name__)
    mdv_socketio(app)
    ProjectBlueprint.register_app(app)
    create_app(project, MDVServerOptions(app=app, open_browser=False, websocket=False))
    yield app.test_client(), project
    ProjectBlueprint.blueprints.pop(project.id, None)


def test_the_frontend_saves_and_reloads_the_graph(client_and_project):
    client, project = client_and_project
    base = f"/project/{project.id}"
    # a project without one: the frontend's optional fetch gets a 404 and opens without it
    assert client.get(f"{base}/computed_graph.json", follow_redirects=True).status_code == 404

    saved = client.post(f"{base}/save_state", json={"computed_graph": graph("patches")}, follow_redirects=True)
    # says so, so the frontend can tell this server from one that drops the graph
    assert saved.json == {"success": True, "computed_graph_saved": True}
    loaded = client.get(f"{base}/computed_graph.json", follow_redirects=True)
    assert loaded.status_code == 200
    assert loaded.json == graph("patches")


def test_a_save_without_a_graph_says_nothing_about_one(client_and_project):
    client, project = client_and_project
    saved = client.post(f"/project/{project.id}/save_state", json={"updatedColumns": {}}, follow_redirects=True)
    assert saved.json == {"success": True}


def test_an_invalid_graph_fails_the_save(client_and_project):
    client, project = client_and_project
    base = f"/project/{project.id}"
    saved = client.post(f"{base}/save_state", json={"computed_graph": {"nodes": []}}, follow_redirects=True)
    assert saved.json == {"success": False}
    assert project.computed_graph is None
