"""The object proxy over a project's Icechunk repository (ADR-0033), driven over HTTP."""

import hashlib
import os
import threading

import pytest
from flask import Flask

from mdvtools import repository_proxy
from mdvtools.mdvproject import MDVProject
from mdvtools.project_router import ProjectBlueprint
from mdvtools.repository_proxy import RepositoryPaths
from mdvtools.server import create_app
from mdvtools.server_extension import MDVServerOptions
from mdvtools.serverlite import create_app as create_lite_app
from mdvtools.websocket import mdv_socketio

SNAPSHOT = "snapshots/1CECHNKREP0F1RSTCMT0"
CHUNK = "chunks/0123456789ABCDEFGHJK"


def sha_etag(data: bytes) -> str:
    return f'"sha256-{hashlib.sha256(data).hexdigest()}"'


@pytest.fixture(params=["server", "serverlite"])
def proxy(request, tmp_path):
    """The proxy as the full server mounts it (under /project/<id>/) and as serverlite does."""
    project = MDVProject(str(tmp_path / "project"))
    project.set_editable(True)
    if request.param == "serverlite":
        app = create_lite_app(project)
        yield app.test_client(), "/repository", project
        return
    app = Flask(__name__)
    mdv_socketio(app)
    ProjectBlueprint.register_app(app)
    create_app(project, MDVServerOptions(app=app, open_browser=False, websocket=False))
    client = app.test_client()
    base = f"/project/{project.id}/repository"
    yield client, base, project
    ProjectBlueprint.blueprints.pop(project.id, None)


def files_under(path):
    return sorted(
        os.path.relpath(os.path.join(d, f), path) for d, _, fs in os.walk(path) for f in fs
    )


# --- keys ----------------------------------------------------------------------


@pytest.mark.parametrize("key", ["config.yaml", "refs/branch.main/ref.json"])
def test_spec1_probes_read_as_missing(proxy, key):
    client, base, _ = proxy
    assert client.get(f"{base}/{key}").status_code == 404


@pytest.mark.parametrize(
    "key",
    ["../state.json", "repo/../../state.json", "chunks/../repo", "notes.txt", "chunks/a/b", "snapshots/"],
)
def test_keys_outside_the_icechunk_layout_are_refused(proxy, key):
    client, base, project = proxy
    assert client.get(f"{base}/{key}").status_code in (400, 404)
    assert client.put(f"{base}/{key}", data=b"x").status_code in (400, 404)
    assert not os.path.exists(os.path.join(project.dir, "notes.txt"))


# --- reads ---------------------------------------------------------------------


def test_missing_object_is_404(proxy):
    client, base, _ = proxy
    assert client.get(f"{base}/{SNAPSHOT}").status_code == 404
    assert client.get(f"{base}/repo").status_code == 404


def test_objects_round_trip_with_ranged_reads(proxy):
    client, base, _ = proxy
    assert client.put(f"{base}/{CHUNK}", data=b"0123456789").status_code == 200

    whole = client.get(f"{base}/{CHUNK}")
    assert whole.data == b"0123456789"
    part = client.get(f"{base}/{CHUNK}", headers={"Range": "bytes=2-5"})
    assert part.status_code == 206
    assert part.data == b"2345"
    head = client.head(f"{base}/{CHUNK}")
    assert head.status_code == 200
    assert head.headers["Last-Modified"]


def test_repo_is_served_with_its_content_hash_and_no_store(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"repo v1", headers={"If-None-Match": "*"})

    response = client.get(f"{base}/repo")
    assert response.data == b"repo v1"
    assert response.headers["ETag"] == sha_etag(b"repo v1")
    assert response.headers["Cache-Control"] == "no-store"
    assert response.headers["Last-Modified"]
    again = client.get(f"{base}/repo", headers={"If-None-Match": sha_etag(b"repo v1")})
    assert again.status_code == 304
    stale = client.get(f"{base}/repo", headers={"If-None-Match": sha_etag(b"older")})
    assert stale.status_code == 200


def test_repo_honours_range_requests(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"repo v1", headers={"If-None-Match": "*"})

    part = client.get(f"{base}/repo", headers={"Range": "bytes=0-3"})
    assert part.status_code == 206
    assert part.data == b"repo"
    assert part.headers["Content-Range"] == "bytes 0-3/7"
    beyond = client.get(f"{base}/repo", headers={"Range": "bytes=100-"})
    assert beyond.status_code == 416
    assert beyond.headers["Content-Range"] == "bytes */7"


# --- conditional writes ----------------------------------------------------------


def test_create_if_absent(proxy):
    client, base, _ = proxy
    first = client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})
    assert first.status_code == 200
    assert first.headers["ETag"] == sha_etag(b"a")
    second = client.put(f"{base}/repo", data=b"b", headers={"If-None-Match": "*"})
    assert second.status_code == 412
    assert client.get(f"{base}/repo").data == b"a"


def test_replace_only_if_the_etag_matches(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})

    ok = client.put(f"{base}/repo", data=b"b", headers={"If-Match": sha_etag(b"a")})
    assert ok.status_code == 200
    assert ok.headers["ETag"] == sha_etag(b"b")
    stale = client.put(f"{base}/repo", data=b"c", headers={"If-Match": sha_etag(b"a")})
    assert stale.status_code == 412
    assert client.get(f"{base}/repo").data == b"b"


def test_if_match_on_a_missing_object_fails(proxy):
    client, base, _ = proxy
    response = client.put(f"{base}/repo", data=b"a", headers={"If-Match": sha_etag(b"x")})
    assert response.status_code == 412


def test_unconditional_put_to_repo_is_refused(proxy):
    client, base, _ = proxy
    assert client.put(f"{base}/repo", data=b"a").status_code == 428


def test_conditional_copy_backs_up_repo_only_if_unchanged(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})
    backup = "overwritten/repo.9999999999.0123456789ABCDEFGHJK"

    ok = client.put(
        f"{base}/{backup}",
        headers={"X-Copy-Source": "repo", "X-Copy-Source-If-Match": sha_etag(b"a")},
    )
    assert ok.status_code == 201
    assert client.get(f"{base}/{backup}").data == b"a"

    client.put(f"{base}/repo", data=b"b", headers={"If-Match": sha_etag(b"a")})
    stale = client.put(
        f"{base}/overwritten/repo.9999999998.0123456789ABCDEFGHJK",
        headers={"X-Copy-Source": "repo", "X-Copy-Source-If-Match": sha_etag(b"a")},
    )
    assert stale.status_code == 412
    again = client.put(
        f"{base}/{backup}",
        headers={"X-Copy-Source": "repo", "X-Copy-Source-If-Match": sha_etag(b"b")},
    )
    assert again.status_code == 412, "a copy never overwrites its destination"


def test_racing_conditional_puts_have_exactly_one_winner(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"base", headers={"If-None-Match": "*"})
    app = client.application
    statuses: list[int] = []
    barrier = threading.Barrier(16)

    def write(i: int):
        local = app.test_client()
        barrier.wait()
        response = local.put(
            f"{base}/repo", data=f"writer {i}".encode(), headers={"If-Match": sha_etag(b"base")}
        )
        statuses.append(response.status_code)

    threads = [threading.Thread(target=write, args=(i,)) for i in range(16)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert sorted(statuses) == [200] + [412] * 15


# --- delete and list --------------------------------------------------------------


def test_delete_removes_objects_but_never_repo(proxy):
    client, base, _ = proxy
    client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})
    client.put(f"{base}/{CHUNK}", data=b"c")

    assert client.delete(f"{base}/{CHUNK}").status_code == 204
    assert client.get(f"{base}/{CHUNK}").status_code == 404
    assert client.delete(f"{base}/repo").status_code == 403
    assert client.get(f"{base}/repo").data == b"a"


def test_list_gives_ids_relative_to_the_prefix(proxy):
    client, base, _ = proxy
    assert client.get(base).json == {"objects": []}
    client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})
    client.put(f"{base}/{CHUNK}", data=b"chunk")

    everything = client.get(base).json["objects"]
    assert [o["id"] for o in everything] == [CHUNK, "repo"]
    chunks = client.get(f"{base}?prefix=chunks").json["objects"]
    assert [(o["id"], o["size"]) for o in chunks] == [(CHUNK.split("/")[1], 5)]
    assert chunks[0]["modified"] > 0
    assert client.get(f"{base}?prefix=../").status_code == 400


def test_only_objects_appear_under_the_root(proxy):
    client, base, project = proxy
    client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"})
    client.put(f"{base}/repo", data=b"b", headers={"If-None-Match": "*"})  # 412
    client.put(f"{base}/repo", data=b"c", headers={"If-Match": sha_etag(b"a")})
    client.put(f"{base}/{SNAPSHOT}", data=b"s")
    client.put(
        f"{base}/overwritten/repo.1.ABC",
        headers={"X-Copy-Source": "repo", "X-Copy-Source-If-Match": sha_etag(b"c")},
    )

    paths = RepositoryPaths.for_project(project.dir)
    assert files_under(paths.root) == sorted(["repo", SNAPSHOT, "overwritten/repo.1.ABC"])
    assert os.listdir(paths.tmp_dir) == [], "temporary files are cleaned up"


# --- permissions -----------------------------------------------------------------


@pytest.mark.skipif(os.name == "nt", reason="POSIX permission bits")
def test_objects_are_group_writable(proxy):
    client, base, project = proxy
    client.put(f"{base}/{SNAPSHOT}", data=b"snapshot")
    client.put(f"{base}/repo", data=b"repo v1", headers={"If-None-Match": "*"})
    root = RepositoryPaths.for_project(project.dir).root
    for key in (SNAPSHOT, "repo"):
        assert os.stat(os.path.join(root, *key.split("/"))).st_mode & 0o777 == 0o664


def test_new_folders_and_repo_are_synced_up_to_the_project_folder(proxy, monkeypatch):
    client, base, project = proxy
    synced = []
    real_fsync_dir = repository_proxy._fsync_dir

    def record(path):
        synced.append(os.path.realpath(path))
        real_fsync_dir(path)

    monkeypatch.setattr(repository_proxy, "_fsync_dir", record)
    root = os.path.realpath(RepositoryPaths.for_project(project.dir).root)
    project_dir = os.path.realpath(project.dir)

    client.put(f"{base}/{SNAPSHOT}", data=b"snapshot")
    assert synced == [os.path.join(root, "snapshots"), root, project_dir]

    synced.clear()
    client.put(f"{base}/{CHUNK}", data=b"chunk")
    client.put(f"{base}/repo", data=b"repo v1", headers={"If-None-Match": "*"})
    assert synced == [
        os.path.join(root, "chunks"), root, project_dir,  # a new folder
        root, project_dir,  # repo
    ]

    synced.clear()
    client.put(f"{base}/{SNAPSHOT[:-1]}1", data=b"another snapshot")
    assert synced == [os.path.join(root, "snapshots")]


def test_writes_need_an_editable_project(proxy):
    client, base, project = proxy
    client.put(f"{base}/{CHUNK}", data=b"c")
    project.set_editable(False)

    assert client.put(f"{base}/{SNAPSHOT}", data=b"s").status_code == 403
    assert client.put(f"{base}/repo", data=b"a", headers={"If-None-Match": "*"}).status_code == 403
    assert client.delete(f"{base}/{CHUNK}").status_code == 403
    assert client.get(f"{base}/{CHUNK}").data == b"c", "reads still work"


def test_writes_declare_editable_access_for_the_auth_hook(proxy):
    _, base, project = proxy
    if not base.startswith("/project/"):
        pytest.skip("serverlite has no auth hook")
    bp = ProjectBlueprint.blueprints[project.id]
    by_rule = {}
    for entry in bp.entries:
        if entry.rule.startswith("/repository"):
            by_rule[(entry.rule, frozenset(entry.methods or ()))] = entry.options.get("access_level")
    assert by_rule == {
        ("/repository", frozenset({"GET", "HEAD"})): None,
        ("/repository/<path:key>", frozenset({"GET", "HEAD"})): None,
        ("/repository/<path:key>", frozenset({"PUT", "DELETE"})): "editable",
    }
