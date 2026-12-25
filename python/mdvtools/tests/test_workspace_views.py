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
