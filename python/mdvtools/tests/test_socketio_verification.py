"""Verification tests for Socket.IO auth, upload isolation, chat write role, and CORS."""

import base64
import json
import logging
import shutil
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest
from flask import Flask

import mdvtools.socketio_upload as socketio_upload
import mdvtools.websocket as mdv_websocket
from mdvtools.auth.authutils import register_before_request_auth
from mdvtools.dbutils.dbmodels import Project, User, UserProject, db
from mdvtools.dbutils.server_options import get_server_options_for_db_projects
from mdvtools.file_processing import mdv_project_processing
from mdvtools.mdvproject import MDVProject
from mdvtools.project_router import ProjectBlueprint
from mdvtools.server import create_app
from mdvtools.server_extension import MDVServerOptions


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


def _make(model, **fields):
    """Build a model row without kwargs, which the db.Model type hints reject."""
    row = model()
    for name, value in fields.items():
        setattr(row, name, value)
    return row


def _write_minimal_project_dir(path: Path, *, permission: str = "edit") -> Path:
    path.mkdir(parents=True, exist_ok=True)
    (path / "datasources.json").write_text(json.dumps([]))
    (path / "views.json").write_text(json.dumps({}))
    (path / "state.json").write_text(json.dumps({"all_views": [], "permission": permission}))
    return path


def _build_app(
    tmp_path: Path,
    *,
    enable_auth: bool,
    extensions: list[str],
    access_level: str = "editable",
    config: dict | None = None,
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
        **(config or {}),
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
        project_row = _make(
            Project,
            name="proj_a",
            path=str(project_dir),
            access_level=access_level,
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
        tmp_path, enable_auth=True, extensions=["chat", "project_manager"]
    )
    assert mdv_websocket.socketio is not None

    with app.app_context():
        sio_client = mdv_websocket.socketio.test_client(app, namespace="/")
        connected = sio_client.is_connected("/")
        received: list[Any] = []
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
        viewer = _make(
            User,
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


def _add_user(app: Flask, project_row: Project, user_id: int, **role) -> dict:
    """Add a user, with a role on the project unless `role` is None, and return their session."""
    session_user = {
        "id": user_id,
        "auth_id": f"auth0|user-{user_id}",
        "email": f"user{user_id}@example.com",
        "is_admin": False,
    }
    with app.app_context():
        db.session.add(
            _make(
                User,
                **session_user,
                is_active=True,
                first_name="Test",
                last_name="User",
                password="",
            )
        )
        db.session.flush()
        if role.get("can_write") is not None or role.get("is_owner") is not None:
            db.session.add(
                UserProject(
                    user_id=user_id,
                    project_id=project_row.id,
                    can_read=True,
                    can_write=bool(role.get("can_write")),
                    is_owner=bool(role.get("is_owner")),
                )
            )
        db.session.commit()
    return session_user


def _sio(app: Flask, namespace: str, session_user: dict | None = None):
    """A Socket.IO test client on one namespace, signed in as `session_user` if given."""
    assert mdv_websocket.socketio is not None
    flask_client = app.test_client()
    if session_user:
        with flask_client.session_transaction() as sess:
            sess["user"] = dict(session_user)
    return mdv_websocket.socketio.test_client(
        app, namespace=namespace, flask_test_client=flask_client
    )


def _emit(sio_client, namespace: str, event: str, data: dict) -> dict:
    """Emit one event and return what came back, as {event name: first argument}."""
    sio_client.emit(event, data, namespace=namespace)
    return {
        p["name"]: p["args"][0] if p.get("args") else None
        for p in sio_client.get_received(namespace)
    }


H5AD_FIELDS = {"filename": "data.h5ad", "size": 10, "content_type": "application/x-hdf"}
ZIP_FIELDS = {
    "filename": "project.zip",
    "size": 64,
    "content_type": "application/zip",
    "project_name": "new_project",
}


def _fake_chat_bot(calls: list[str]):
    class _Bot:
        init_error = False
        error_message = None

        def __init__(self, project: MDVProject):
            self.project = project

        def ask_question(self, chat_request: dict) -> dict:
            calls.append(chat_request["message"])
            return {"error": False, "code": "# ok", "view_name": None, "needs_refresh": False}

    return _Bot


def _state_file(tmp_path: Path, file_id: str) -> Path:
    return tmp_path / "uploads" / file_id / "upload_state.json"


@pytest.mark.parametrize("role", [{"can_write": True}, {"is_owner": True}])
def test_writer_allowed_on_project_namespace(tmp_path, role):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["chat"]
    )
    user = _add_user(app, project_row, 20, **role)
    namespace = f"/project/{project_row.id}"
    bot_calls: list[str] = []

    with patch("mdvtools.llm.chat_server_extension.ProjectChat", _fake_chat_bot(bot_calls)):
        sio_client = _sio(app, namespace, user)
        assert sio_client.is_connected(namespace)
        upload = _emit(sio_client, namespace, "upload_start", {"file_id": "w-1", **H5AD_FIELDS})
        chat = _emit(sio_client, namespace, "chat_request", {"message": "hi", "id": "r1"})

    assert "upload_start_ack" in upload
    assert "chat_response" in chat
    assert bot_calls == ["hi"]


def test_viewer_refused_on_project_upload_and_chat(tmp_path):
    app, project_row, mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["chat"]
    )
    viewer = _add_user(app, project_row, 21, can_write=False)
    namespace = f"/project/{project_row.id}"
    bot_calls: list[str] = []

    with patch("mdvtools.llm.chat_server_extension.ProjectChat", _fake_chat_bot(bot_calls)):
        sio_client = _sio(app, namespace, viewer)
        assert sio_client.is_connected(namespace)  # a viewer may open the project
        upload = _emit(sio_client, namespace, "upload_start", {"file_id": "v-1", **H5AD_FIELDS})
        chat = _emit(sio_client, namespace, "chat_request", {"message": "hi", "id": "r1"})

    assert "upload_error" in upload and "upload_start_ack" not in upload
    assert not _state_file(tmp_path, "v-1").exists()
    assert chat["chat_error"]["id"] == "r1"
    assert not bot_calls
    assert not list(Path(mdv_project.dir).glob("chat_log*")), "denied chat must not write the chat log"


def test_user_without_project_role_cannot_connect(tmp_path):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    stranger = _add_user(app, project_row, 22)
    namespace = f"/project/{project_row.id}"

    assert not _sio(app, namespace, stranger).is_connected(namespace)


def test_read_only_project_refuses_upload_and_chat_without_auth(tmp_path):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=False, extensions=["chat"], access_level="read-only"
    )
    namespace = f"/project/{project_row.id}"
    bot_calls: list[str] = []

    with patch("mdvtools.llm.chat_server_extension.ProjectChat", _fake_chat_bot(bot_calls)):
        sio_client = _sio(app, namespace)
        assert sio_client.is_connected(namespace)
        upload = _emit(sio_client, namespace, "upload_start", {"file_id": "ro-1", **H5AD_FIELDS})
        chat = _emit(sio_client, namespace, "chat_request", {"message": "hi", "id": "r1"})

    assert "upload_error" in upload and "upload_start_ack" not in upload
    assert "chat_error" in chat
    assert not bot_calls
    assert not _state_file(tmp_path, "ro-1").exists()


@pytest.mark.parametrize(
    ("extensions", "allowed"), [(["project_manager"], True), (["chat"], False)]
)
def test_root_upload_start_needs_signed_in_user_and_project_manager(tmp_path, extensions, allowed):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=extensions
    )
    user = _add_user(app, project_row, 30)

    sio_client = _sio(app, "/", user)
    assert sio_client.is_connected("/")
    received = _emit(sio_client, "/", "upload_start", {"file_id": "root-1", **ZIP_FIELDS})

    assert ("upload_start_ack" in received) == allowed
    assert _state_file(tmp_path, "root-1").exists() == allowed


@pytest.mark.parametrize("victim_is_root", [True, False])
@pytest.mark.parametrize("event", ["upload_query", "upload_chunk", "upload_end", "upload_cancel", "upload_start"])
def test_upload_cannot_be_driven_from_another_namespace(tmp_path, event, victim_is_root):
    """Upload state is keyed by file_id only: another namespace must not touch it."""
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=False, extensions=["project_manager"]
    )
    project_namespace = f"/project/{project_row.id}"
    victim_ns, attacker_ns = ("/", project_namespace) if victim_is_root else (project_namespace, "/")
    victim_fields, attacker_fields = (ZIP_FIELDS, H5AD_FIELDS) if victim_is_root else (H5AD_FIELDS, ZIP_FIELDS)
    owner_project_id = "project_creation" if victim_is_root else str(project_row.id)

    victim = _sio(app, victim_ns)
    assert "upload_start_ack" in _emit(victim, victim_ns, "upload_start", {"file_id": "x-1", **victim_fields})

    payloads = {
        "upload_query": {},
        "upload_chunk": {"chunk_num": 0, "data": base64.b64encode(b"abc").decode()},
        "upload_end": {},
        "upload_cancel": {},
        "upload_start": attacker_fields,
    }
    attacker = _sio(app, attacker_ns)
    received = _emit(attacker, attacker_ns, event, {"file_id": "x-1", **payloads[event]})

    assert "upload_error" in received
    state = json.loads(_state_file(tmp_path, "x-1").read_text())
    assert state["project_id"] == owner_project_id
    assert state["status"] == "uploading" and state["received_bytes"] == 0


@pytest.mark.parametrize("event", ["upload_query", "upload_chunk", "upload_end", "upload_cancel", "upload_start"])
def test_upload_cannot_be_driven_from_another_project(tmp_path, event):
    """A writer on /project/A must not drive or overwrite an upload started in /project/B."""
    app, project_a, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    project_b_dir = _write_minimal_project_dir(tmp_path / "projects" / "proj_b")
    with app.app_context():
        project_b = _make(
            Project, name="proj_b", path=str(project_b_dir), access_level="editable"
        )
        db.session.add(project_b)
        db.session.commit()
        project_b_id = str(project_b.id)
        mdv_b = MDVProject(str(project_b_dir), id=project_b_id, backend_db=True)
        create_app(mdv_b, options=get_server_options_for_db_projects(app))

    writer_a = _add_user(app, project_a, 42, can_write=True)
    writer_b = _add_user(app, project_b, 43, can_write=True)
    ns_a = f"/project/{project_a.id}"
    ns_b = f"/project/{project_b_id}"

    victim = _sio(app, ns_b, writer_b)
    assert "upload_start_ack" in _emit(victim, ns_b, "upload_start", {"file_id": "ab-1", **H5AD_FIELDS})

    payloads = {
        "upload_query": {},
        "upload_chunk": {"chunk_num": 0, "data": base64.b64encode(b"abc").decode()},
        "upload_end": {},
        "upload_cancel": {},
        "upload_start": H5AD_FIELDS,
    }
    attacker = _sio(app, ns_a, writer_a)
    received = _emit(attacker, ns_a, event, {"file_id": "ab-1", **payloads[event]})

    assert "upload_error" in received
    state = json.loads(_state_file(tmp_path, "ab-1").read_text())
    assert state["project_id"] == project_b_id
    assert state["status"] == "uploading" and state["received_bytes"] == 0


def test_upload_cannot_be_continued_by_another_user(tmp_path):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    owner = _add_user(app, project_row, 40, can_write=True)
    other = _add_user(app, project_row, 41, can_write=True)
    namespace = f"/project/{project_row.id}"
    chunk = {"file_id": "u-1", "chunk_num": 0, "data": base64.b64encode(b"abc").decode()}

    owner_client = _sio(app, namespace, owner)
    assert "upload_start_ack" in _emit(owner_client, namespace, "upload_start", {"file_id": "u-1", **H5AD_FIELDS})
    assert "upload_error" in _emit(_sio(app, namespace, other), namespace, "upload_chunk", chunk)
    assert "upload_error" not in _emit(owner_client, namespace, "upload_chunk", chunk)


def _polling_status(app: Flask, origin: str) -> int:
    response = app.test_client().get(
        "/socket.io/?EIO=4&transport=polling", headers={"Origin": origin}
    )
    return response.status_code


@pytest.mark.parametrize(
    ("configured", "origin", "status"),
    [
        (None, "http://localhost", 200),  # same origin as the test client's Host
        (None, "http://evil.example", 400),
        ("http://allowed.example", "http://allowed.example", 200),
        ("http://allowed.example", "http://evil.example", 400),
        (" http://a.example , http://b.example", "http://b.example", 200),
        (["http://a.example", "http://b.example"], "http://evil.example", 400),
        ("*", "http://evil.example", 200),  # explicit opt-in only
    ],
)
def test_socketio_cors_origins(monkeypatch, configured, origin, status):
    monkeypatch.delenv("SOCKETIO_CORS_ALLOWED_ORIGINS", raising=False)
    app = Flask("test_socketio_cors")
    if configured is not None:
        app.config["SOCKETIO_CORS_ALLOWED_ORIGINS"] = configured
    mdv_websocket.mdv_socketio(app)

    assert _polling_status(app, origin) == status


def test_socketio_cors_origins_from_environment(monkeypatch):
    monkeypatch.setenv("SOCKETIO_CORS_ALLOWED_ORIGINS", "http://allowed.example")
    app = Flask("test_socketio_cors_env")
    mdv_websocket.mdv_socketio(app)

    assert _polling_status(app, "http://allowed.example") == 200
    assert _polling_status(app, "http://evil.example") == 400


@pytest.mark.parametrize("configured", ["*", ["http://a.example", "*"]])
def test_socketio_cors_wildcard_logs_warning(monkeypatch, caplog, configured):
    monkeypatch.delenv("SOCKETIO_CORS_ALLOWED_ORIGINS", raising=False)
    app = Flask("test_socketio_cors_wildcard")
    app.config["SOCKETIO_CORS_ALLOWED_ORIGINS"] = configured
    with caplog.at_level(logging.WARNING, logger="mdvtools.websocket"):
        mdv_websocket.mdv_socketio(app)

    assert _polling_status(app, "http://evil.example") == 200
    assert any("SOCKETIO_CORS_ALLOWED_ORIGINS" in rec.message for rec in caplog.records)


@pytest.mark.parametrize("event", ["upload_query", "upload_start", "upload_chunk", "upload_end", "upload_cancel"])
def test_viewer_refused_on_all_project_upload_events(tmp_path, event):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    user = _add_user(app, project_row, 50, can_write=True)
    namespace = f"/project/{project_row.id}"

    # Seed an active upload by the user while an editor, then demote the same user
    # to Viewer so ownership remains valid and the write-role check is isolated.
    editor_client = _sio(app, namespace, user)
    assert "upload_start_ack" in _emit(
        editor_client, namespace, "upload_start", {"file_id": "vw-1", **H5AD_FIELDS}
    )
    editor_client.disconnect(namespace=namespace)

    with app.app_context():
        membership = UserProject.query.filter_by(
            user_id=user["id"], project_id=project_row.id
        ).first()
        assert membership is not None
        membership.can_write = False
        membership.is_owner = False
        db.session.commit()

    payloads = {
        "upload_query": {},
        "upload_start": H5AD_FIELDS,
        "upload_chunk": {"chunk_num": 0, "data": base64.b64encode(b"abc").decode()},
        "upload_end": {},
        "upload_cancel": {},
    }
    viewer_client = _sio(app, namespace, user)
    assert viewer_client.is_connected(namespace)
    received = _emit(viewer_client, namespace, event, {"file_id": "vw-1", **payloads[event]})

    assert "upload_error" in received
    state = json.loads(_state_file(tmp_path, "vw-1").read_text())
    assert state["status"] == "uploading" and state["received_bytes"] == 0


def test_same_user_can_reconnect_and_resume_upload(tmp_path):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    editor = _add_user(app, project_row, 52, can_write=True)
    namespace = f"/project/{project_row.id}"
    payload_meta = {"file_id": "res-1", "filename": "data.h5ad", "size": 6, "content_type": "application/x-hdf"}

    first = _sio(app, namespace, editor)
    assert "upload_start_ack" in _emit(first, namespace, "upload_start", payload_meta)
    assert "upload_error" not in _emit(
        first, namespace, "upload_chunk", {"file_id": "res-1", "chunk_num": 0, "data": base64.b64encode(b"abc").decode()}
    )
    first.disconnect(namespace=namespace)

    reconnected = _sio(app, namespace, editor)
    query_res = _emit(reconnected, namespace, "upload_query", {"file_id": "res-1"})
    assert query_res["upload_resume_info"]["received_bytes"] == 3

    resume_res = _emit(reconnected, namespace, "upload_start", payload_meta)
    assert resume_res["upload_resume_ack"]["received_bytes"] == 3

    assert "upload_error" not in _emit(
        reconnected,
        namespace,
        "upload_chunk",
        {"file_id": "res-1", "chunk_num": 1, "data": base64.b64encode(b"def").decode()},
    )
    assert socketio_upload._upload_manager is not None
    with patch.object(socketio_upload._upload_manager, "queue_file_for_processing"):
        end_res = _emit(reconnected, namespace, "upload_end", {"file_id": "res-1"})
    assert "upload_end_ack" in end_res


def test_single_project_server_registers_connect_auth(tmp_path):
    project_dir = _write_minimal_project_dir(tmp_path / "single_proj", permission="edit")
    mdv_project = MDVProject(str(project_dir), id="single_proj", backend_db=False)
    captured: dict[str, Flask] = {}

    class _FakeWSGIServer:
        def __init__(self, _addr, app: Flask):
            captured["app"] = app

        def serve_forever(self) -> None:
            return None

    with patch("gevent.pywsgi.WSGIServer", _FakeWSGIServer):
        create_app(
            mdv_project,
            options=MDVServerOptions(open_browser=False, websocket=True),
        )

    app = captured["app"]
    namespace = f"/project/{mdv_project.id}"
    assert mdv_websocket.socketio is not None

    app.config["ENABLE_AUTH"] = False
    assert _sio(app, namespace).is_connected(namespace)

    app.config["ENABLE_AUTH"] = True
    app.config["DEFAULT_AUTH_METHOD"] = "auth0"
    assert not _sio(app, namespace).is_connected(namespace)


@pytest.mark.parametrize(("permission", "allowed"), [("view", False), ("edit", True)])
def test_file_backed_project_permission_controls_socket_writes(tmp_path, permission, allowed):
    project_dir = _write_minimal_project_dir(tmp_path / "file_proj", permission=permission)
    mdv_project = MDVProject(str(project_dir), id="file_proj", backend_db=False)
    app = Flask("test_file_backed_socket")
    app.secret_key = "test-secret"
    app.config.update(TESTING=True, ENABLE_AUTH=False, extensions=["chat"])

    mdv_websocket.mdv_socketio(app)
    socketio_upload.initialize_socketio_upload(app, base_temp_dir=str(tmp_path / "uploads"))
    ProjectBlueprint.register_app(app)
    create_app(
        mdv_project,
        options=MDVServerOptions(
            app=app,
            open_browser=False,
            backend_db=False,
            extensions=get_server_options_for_db_projects(app).extensions,
            websocket=True,
        ),
    )

    namespace = f"/project/{mdv_project.id}"
    bot_calls: list[str] = []
    with patch("mdvtools.llm.chat_server_extension.ProjectChat", _fake_chat_bot(bot_calls)):
        sio_client = _sio(app, namespace)
        assert sio_client.is_connected(namespace)
        upload = _emit(sio_client, namespace, "upload_start", {"file_id": f"fb-{permission}", **H5AD_FIELDS})
        chat = _emit(sio_client, namespace, "chat_request", {"message": "hi", "id": "r1"})

    assert ("upload_start_ack" in upload) == allowed
    assert ("chat_response" in chat) == allowed
    assert (bot_calls == ["hi"]) == allowed


def test_initialize_upload_rejects_conflicting_owner_without_overwriting(tmp_path):
    app = Flask("test_upload_race")
    mdv_websocket.mdv_socketio(app)
    mgr = socketio_upload.initialize_socketio_upload(
        app, base_temp_dir=str(tmp_path / "uploads")
    )

    mgr.initialize_upload(
        "race-1",
        "a.h5ad",
        10,
        "1",
        "application/x-hdf",
        {"uploader_user_id": 20},
        expected_uploader_id=20,
    )

    with pytest.raises(PermissionError):
        mgr.initialize_upload(
            "race-1",
            "b.h5ad",
            10,
            "2",
            "application/x-hdf",
            {"uploader_user_id": 20},
            expected_uploader_id=20,
        )

    with pytest.raises(PermissionError):
        mgr.initialize_upload(
            "race-1",
            "b.h5ad",
            10,
            "1",
            "application/x-hdf",
            {"uploader_user_id": 21},
            expected_uploader_id=21,
        )

    state = json.loads(_state_file(tmp_path, "race-1").read_text())
    assert state["project_id"] == "1"
    assert state["uploader_user_id"] == 20


@pytest.mark.parametrize(
    "side_effect",
    [
        [RuntimeError("db down")],
        [{"can_read": True, "can_write": True, "is_owner": False}, RuntimeError("db down")],
    ],
)
def test_chat_request_fails_closed_on_role_lookup_error(tmp_path, side_effect):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["chat"]
    )
    user = _add_user(app, project_row, 53, can_write=True)
    namespace = f"/project/{project_row.id}"
    sio_client = _sio(app, namespace, user)
    assert sio_client.is_connected(namespace)

    bot_calls: list[str] = []
    with (
        patch("mdvtools.auth.permissions.project_role", side_effect=side_effect),
        patch("mdvtools.llm.chat_server_extension.ProjectChat", _fake_chat_bot(bot_calls)),
    ):
        res = _emit(sio_client, namespace, "chat_request", {"message": "hi", "id": "r-err"})

    assert "chat_error" in res
    assert "chat_response" not in res
    assert bot_calls == []


def test_project_connect_auth_uses_the_apps_own_socketio(tmp_path):
    """A later mdv_socketio call on another app must not take the connect guard with it."""
    app, _project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=[]
    )
    own_socketio = app.extensions["socketio"]
    mdv_websocket.mdv_socketio(Flask("other_app"))

    project_dir = _write_minimal_project_dir(tmp_path / "projects" / "proj_late")
    with app.app_context():
        row = _make(Project, name="proj_late", path=str(project_dir), access_level="editable")
        db.session.add(row)
        db.session.commit()
        project_id = str(row.id)
        late_project = MDVProject(str(project_dir), id=project_id, backend_db=True)
        create_app(late_project, options=get_server_options_for_db_projects(app))

    namespace = f"/project/{project_id}"
    sio_client = own_socketio.test_client(app, namespace=namespace)
    assert not sio_client.is_connected(namespace)


def test_cancel_refuses_upload_now_owned_by_someone_else(tmp_path):
    app = Flask("test_upload_cancel")
    mdv_websocket.mdv_socketio(app)
    mgr = socketio_upload.initialize_socketio_upload(
        app, base_temp_dir=str(tmp_path / "uploads")
    )
    mgr.initialize_upload(
        "c-1", "a.h5ad", 10, "1", "application/x-hdf",
        {"uploader_user_id": 20}, expected_uploader_id=20,
    )

    with pytest.raises(PermissionError):
        mgr.cancel_upload("c-1", "1", expected_uploader_id=21)
    with pytest.raises(PermissionError):
        mgr.cancel_upload("c-1", "2", expected_uploader_id=20)
    assert _state_file(tmp_path, "c-1").exists()

    mgr.cancel_upload("c-1", "1", expected_uploader_id=20)
    assert not (tmp_path / "uploads" / "c-1").exists()


def test_zip_import_makes_the_uploader_owner(tmp_path):
    app, project_row, _mdv_project = _build_app(
        tmp_path, enable_auth=True, extensions=["project_manager"]
    )
    importer = _add_user(app, project_row, 60)
    source = _write_minimal_project_dir(tmp_path / "zip_source")
    zip_path = shutil.make_archive(str(tmp_path / "import"), "zip", source)

    with app.app_context():
        result = mdv_project_processing(
            app,
            app.config["projects_base_dir"],
            zip_path,
            "import.zip",
            "imported",
            owner_user_id=importer["id"],
        )
        membership = UserProject.query.filter_by(
            user_id=importer["id"], project_id=int(result["project_id"])
        ).first()
        assert membership is not None
        assert membership.is_owner and membership.can_write
