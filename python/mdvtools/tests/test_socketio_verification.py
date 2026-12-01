"""Verification tests for Socket.IO auth, upload, chat permission, and gevent blocking findings."""

import json
import time
from pathlib import Path
from unittest.mock import patch

import gevent
import pytest
from flask import Flask

import mdvtools.socketio_upload as socketio_upload
import mdvtools.websocket as mdv_websocket
from mdvtools.auth.authutils import register_before_request_auth
from mdvtools.dbutils.dbmodels import Project, User, UserProject, db
from mdvtools.dbutils.server_options import get_server_options_for_db_projects
from mdvtools.mdvproject import MDVProject
from mdvtools.project_router import ProjectBlueprint
from mdvtools.server import create_app


VIEWER_SESSION = {
    "id": 10,
    "auth_id": "auth0|readonly-viewer",
    "email": "viewer@example.com",
    "is_admin": False,
}


@pytest.fixture(autouse=True)
def reset_socket_and_route_globals():
    """Clear module-level Socket.IO, upload, and ProjectBlueprint state around each test."""
    _reset_globals()
    yield
    _reset_globals()


def _reset_globals() -> None:
    ProjectBlueprint.blueprints.clear()
    mgr = socketio_upload._upload_manager
    if mgr is not None:
        mgr.cleanup_stop_event.set()
    socketio_upload._upload_manager = None
    socketio_upload._upload_projects_map.clear()
    socketio_upload._socketio_instance = None
    socketio_upload._project_creation_api = None
    mdv_websocket.socketio = None


def _write_minimal_project_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    (path / "datasources.json").write_text(json.dumps([]))
    (path / "views.json").write_text(json.dumps({}))
    (path / "state.json").write_text(json.dumps({"all_views": [], "permission": "edit"}))
    return path


def _build_app(
    tmp_path: Path,
    *,
    enable_auth: bool,
    extensions: list[str],
) -> tuple[Flask, Project, MDVProject]:
    app = Flask("test_socketio_verification")
    app.secret_key = "test-secret"
    app.url_map.strict_slashes = False
    app.config.update(
        TESTING=True,
        ENABLE_AUTH=enable_auth,
        DEFAULT_AUTH_METHOD="auth0",
        LOGIN_REDIRECT_URL="/login_dev",
        SQLALCHEMY_DATABASE_URI="sqlite:///:memory:",
        SQLALCHEMY_TRACK_MODIFICATIONS=False,
        projects_base_dir=str(tmp_path / "projects"),
        extensions=extensions,
    )
    (tmp_path / "projects").mkdir(exist_ok=True)

    mdv_websocket.mdv_socketio(app)
    socketio_upload.initialize_socketio_upload(app, base_temp_dir=str(tmp_path / "uploads"))
    db.init_app(app)
    register_before_request_auth(app)
    ProjectBlueprint.register_app(app)

    project_dir = _write_minimal_project_dir(tmp_path / "projects" / "proj_a")

    with app.app_context():
        db.create_all()
        project_row = Project(
            name="proj_a",
            path=str(project_dir),
            access_level="editable",
        )
        db.session.add(project_row)
        db.session.commit()
        project_id = str(project_row.id)

        mdv_project = MDVProject(str(project_dir), id=project_id, backend_db=True)
        create_app(mdv_project, options=get_server_options_for_db_projects(app))

    return app, project_row, mdv_project


def test_project_namespace_rejects_unauthenticated_connect_when_chat_disabled(tmp_path):
    """Finding 1: without the chat extension, /project/<id> has no connect auth handler."""
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    assert mdv_websocket.socketio is not None
    namespace = f"/project/{project_row.id}"

    with app.app_context():
        sio_client = mdv_websocket.socketio.test_client(app, namespace=namespace)
        connected = sio_client.is_connected(namespace)
        if connected:
            sio_client.disconnect(namespace=namespace)

    assert not connected, (
        f"Unauthenticated client connected to {namespace} while ENABLE_AUTH=True "
        "and chat extension is disabled."
    )


def test_root_namespace_rejects_unauthenticated_upload_start(tmp_path):
    """Finding 2: root namespace / accepts upload_start without a signed-in session."""
    app, _project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["chat"]
    )
    assert mdv_websocket.socketio is not None

    with app.app_context():
        sio_client = mdv_websocket.socketio.test_client(app, namespace="/")
        connected = sio_client.is_connected("/")
        received: list[dict] = []
        if connected:
            sio_client.emit(
                "upload_start",
                {
                    "file_id": "unauth-zip-1",
                    "filename": "unauth.zip",
                    "size": 64,
                    "content_type": "application/zip",
                    "project_name": "unauth_project",
                },
                namespace="/",
            )
            received = sio_client.get_received("/")
            sio_client.disconnect(namespace="/")

    ack_events = [evt for evt in received if evt.get("name") in ("upload_start_ack", "upload_resume_ack")]
    state_file = tmp_path / "uploads" / "unauth-zip-1" / "upload_state.json"

    assert not ack_events and not state_file.exists(), (
        f"Unauthenticated upload_start on '/' succeeded (ack_events={ack_events}, "
        f"state_file_exists={state_file.exists()})."
    )


def test_readonly_viewer_cannot_trigger_chat_request_view_write(tmp_path):
    """Finding 3: a Viewer is blocked on /chat_init, yet chat_request only checks read access."""
    app, project_row, mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["chat"]
    )
    assert mdv_websocket.socketio is not None
    namespace = f"/project/{project_row.id}"

    with app.app_context():
        viewer = User(
            id=VIEWER_SESSION["id"],
            auth_id=VIEWER_SESSION["auth_id"],
            email=VIEWER_SESSION["email"],
            is_admin=False,
            is_active=True,
            first_name="Read",
            last_name="Only",
            password="",
        )
        db.session.add(viewer)
        db.session.flush()
        db.session.add(
            UserProject(
                user_id=viewer.id,
                project_id=project_row.id,
                can_read=True,
                can_write=False,
                is_owner=False,
            )
        )
        db.session.commit()

        flask_client = app.test_client()
        with flask_client.session_transaction() as sess:
            sess["user"] = dict(VIEWER_SESSION)

        # Sanity check: HTTP chat_init enforces editable permission and rejects a Viewer.
        http_res = flask_client.post(f"/project/{project_row.id}/chat_init")
        assert http_res.status_code == 403

        bot_calls: list[str] = []

        class _FakeViewWritingBot:
            init_error = False
            error_message = None

            def __init__(self, project: MDVProject):
                self.project = project

            def ask_question(self, chat_request: dict) -> dict:
                bot_calls.append(chat_request["message"])
                self.project.set_view("viewer_created_view", {"initialCharts": {}})
                return {
                    "error": False,
                    "code": "# view written",
                    "view_name": "viewer_created_view",
                    "needs_refresh": False,
                }

        with patch("mdvtools.llm.chat_server_extension.ProjectChat", _FakeViewWritingBot):
            sio_client = mdv_websocket.socketio.test_client(
                app, namespace=namespace, flask_test_client=flask_client
            )
            assert sio_client.is_connected(namespace)
            sio_client.emit(
                "chat_request",
                {"message": "create a view", "id": "req-1", "conversation_id": "conv-1"},
                namespace=namespace,
            )
            sio_client.disconnect(namespace=namespace)

    assert not bot_calls and "viewer_created_view" not in mdv_project.views, (
        f"Read-only Viewer triggered chat_request (bot_calls={bot_calls}, "
        f"views={list(mdv_project.views.keys())})."
    )


def _measure_http_during_chat(
    tmp_path: Path,
    *,
    work_fn,
) -> float:
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=False, extensions=["chat"]
    )
    assert mdv_websocket.socketio is not None
    namespace = f"/project/{project_row.id}"

    @app.route("/health_probe")
    def health_probe():
        return "ok", 200

    class _FakeSlowBot:
        init_error = False
        error_message = None

        def __init__(self, project: MDVProject):
            self.project = project

        def ask_question(self, chat_request: dict) -> dict:
            work_fn()
            return {
                "error": False,
                "code": "# done",
                "view_name": None,
                "needs_refresh": False,
            }

    http_status = 0
    http_elapsed = 0.0

    with patch("mdvtools.llm.chat_server_extension.ProjectChat", _FakeSlowBot):
        sio_client = mdv_websocket.socketio.test_client(app, namespace=namespace)
        flask_client = app.test_client()
        assert sio_client.is_connected(namespace)

        t0 = time.monotonic()

        def run_chat() -> None:
            sio_client.emit(
                "chat_request",
                {"message": "slow task", "id": "req-slow", "conversation_id": "conv-slow"},
                namespace=namespace,
            )

        def run_http() -> None:
            nonlocal http_status, http_elapsed
            resp = flask_client.get("/health_probe")
            http_status = resp.status_code
            http_elapsed = time.monotonic() - t0

        g_chat = gevent.spawn(run_chat)
        g_http = gevent.spawn(run_http)
        gevent.joinall([g_chat, g_http], raise_error=True)
        sio_client.disconnect(namespace=namespace)

    assert http_status == 200
    return http_elapsed


def test_gevent_harness_allows_http_during_yielding_chat_request(tmp_path):
    """Control check: when ask_question yields to gevent, HTTP finishes immediately."""
    http_elapsed = _measure_http_during_chat(
        tmp_path, work_fn=lambda: gevent.sleep(0.35)
    )
    assert http_elapsed < 0.15, (
        f"Control failed: HTTP took {http_elapsed:.3f}s during yielding chat_request."
    )


def test_http_request_not_stalled_during_cpu_bound_chat_request(tmp_path):
    """Finding 4: synchronous CPU work inside chat_request stalls the single gevent worker."""
    cpu_work_s = 0.35

    def cpu_spin() -> None:
        deadline = time.monotonic() + cpu_work_s
        while time.monotonic() < deadline:
            pass

    http_elapsed = _measure_http_during_chat(tmp_path, work_fn=cpu_spin)
    assert http_elapsed < 0.15, (
        f"HTTP request stalled for {http_elapsed:.3f}s while {cpu_work_s:.2f}s "
        "CPU-bound chat_request ran synchronously on the gevent hub."
    )
