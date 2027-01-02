import json
import os

from mdvtools import mdvproject as mp


def test_pick_thumbnail_follows_all_views_order_not_views_json_order():
    # views.json key order differs from the order the project lists its views
    views = {"second": {"viewImage": "img2"}, "first": {"viewImage": "img1"}}
    state = {"all_views": ["first", "second"]}
    assert mp.pick_thumbnail(state, views) == "img1"


def test_pick_thumbnail_skips_views_without_an_image():
    views = {"first": {"viewImage": ""}, "second": {}, "third": {"viewImage": "img3"}}
    state = {"all_views": ["first", "second", "third"]}
    assert mp.pick_thumbnail(state, views) == "img3"


def test_pick_thumbnail_falls_back_to_unlisted_views():
    views = {"listed": {}, "unlisted": {"viewImage": "img"}}
    assert mp.pick_thumbnail({"all_views": ["listed"]}, views) == "img"
    assert mp.pick_thumbnail({}, {}) is None


def _write(path, data, mtime):
    with open(path, "w") as f:
        json.dump(data, f)
    os.utime(path, (mtime, mtime))


def test_get_project_thumbnail_rereads_after_views_change(tmp_path):
    project_dir = str(tmp_path)
    statefile = os.path.join(project_dir, "state.json")
    viewsfile = os.path.join(project_dir, "views.json")
    _write(statefile, {"all_views": ["a", "b"]}, 1000)
    _write(viewsfile, {"b": {"viewImage": "img-b"}}, 1000)
    assert mp.get_project_thumbnail(project_dir) == "img-b"

    # the first view gets an image later
    _write(viewsfile, {"b": {"viewImage": "img-b"}, "a": {"viewImage": "img-a"}}, 2000)
    assert mp.get_project_thumbnail(project_dir) == "img-a"


def test_get_project_thumbnail_rereads_when_size_changes_within_one_mtime(tmp_path):
    project_dir = str(tmp_path)
    statefile = os.path.join(project_dir, "state.json")
    viewsfile = os.path.join(project_dir, "views.json")
    _write(statefile, {"all_views": ["a"]}, 1000)
    _write(viewsfile, {"a": {}}, 1000)
    assert mp.get_project_thumbnail(project_dir) is None

    # same mtime, as on a filesystem with coarse timestamps
    _write(viewsfile, {"a": {"viewImage": "img-a"}}, 1000)
    assert mp.get_project_thumbnail(project_dir) == "img-a"


def test_get_project_thumbnail_returns_none_for_missing_project(tmp_path):
    assert mp.get_project_thumbnail(str(tmp_path / "missing")) is None


def test_pick_thumbnail_prefers_a_views_workspace_copy():
    views = {"a": {"viewImage": "pane-a"}, "b": {"viewImage": "pane-b"}}
    workspace_views = {"a": {"viewImage": "workspace-a"}}
    state = {"all_views": ["a", "b"]}
    assert mp.pick_thumbnail(state, views, workspace_views) == "workspace-a"
    # a workspace copy without an image falls back to the pane view's
    assert mp.pick_thumbnail(state, views, {"a": {}}) == "pane-a"
    # a view saved only in the workspace
    assert mp.pick_thumbnail({"all_views": ["new"]}, {}, {"new": {"viewImage": "workspace-new"}}) == "workspace-new"


def test_get_project_thumbnail_rereads_after_a_workspace_save(tmp_path):
    project_dir = str(tmp_path)
    statefile = os.path.join(project_dir, "state.json")
    viewsfile = os.path.join(project_dir, "views.json")
    workspacefile = os.path.join(project_dir, "views_v2.json")
    _write(statefile, {"all_views": ["a"]}, 1000)
    _write(viewsfile, {"a": {"viewImage": "pane-a"}}, 1000)
    assert mp.get_project_thumbnail(project_dir) == "pane-a"

    # the view is saved in the workspace, which writes only views_v2.json
    _write(workspacefile, {"a": {"viewImage": "workspace-a"}}, 2000)
    assert mp.get_project_thumbnail(project_dir) == "workspace-a"


def test_get_project_thumbnail_ignores_a_broken_workspace_file(tmp_path):
    project_dir = str(tmp_path)
    _write(os.path.join(project_dir, "state.json"), {"all_views": ["a"]}, 1000)
    _write(os.path.join(project_dir, "views.json"), {"a": {"viewImage": "pane-a"}}, 1000)
    workspacefile = os.path.join(project_dir, "views_v2.json")
    with open(workspacefile, "w") as f:
        f.write("{not json")
    assert mp.get_project_thumbnail(project_dir) == "pane-a"
