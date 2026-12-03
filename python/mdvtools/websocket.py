import os
from flask import Flask, Request as FlaskRequest
from flask_socketio import SocketIO
from datetime import datetime
from typing import Any, Optional, Union

from mdvtools.auth.authutils import is_authenticated
from mdvtools.logging_config import get_logger

logger = get_logger(__name__)

def log(msg: str):
    now = datetime.now()
    date_str = now.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[[[ socket.io ]]] [{date_str}] - {msg}")

socketio: Optional[SocketIO] = None

# This is a map of chat request IDs to user IDs, used to track which user is associated with which chat session.
# something of a placeholder
# chat_sid_map: dict[str, str] = {}


class SocketIOContextRequest(FlaskRequest):
    """
    Represents the Flask request object when in a Flask-SocketIO event context.
    This protocol ensures the 'sid' (session ID) attribute is recognized by type checkers.
    """
    sid: str
    # namespace: Optional[str]
    # event: Optional[str]

def _cors_allowed_origins(app: Flask) -> Union[None, str, list[str]]:
    """Origins allowed to open Socket.IO connections, from SOCKETIO_CORS_ALLOWED_ORIGINS.

    Unset returns None, which allows same-origin requests only (the Host or
    X-Forwarded-Host header must match the Origin header). The value is a comma
    separated list of origins, or "*" to allow any origin (not for production).
    """
    raw = os.getenv("SOCKETIO_CORS_ALLOWED_ORIGINS") or app.config.get("SOCKETIO_CORS_ALLOWED_ORIGINS")
    if isinstance(raw, str):
        raw = raw.split(",")
    origins = [o.strip() for o in raw or [] if o and o.strip()]
    if not origins:
        return None
    if "*" in origins:
        logger.warning("SOCKETIO_CORS_ALLOWED_ORIGINS allows any origin; do not use this in production")
        return "*"
    return origins


def register_project_socket_auth(app: Flask, project_id: str):
    """Reject unauthenticated or unauthorised connections to /project/<id>.

    Independent of the chat extension: every project namespace needs it, as the
    upload events live there too. Uses the Socket.IO instance bound to `app`, the
    one its upload events are registered on, and does nothing when there is none.
    """
    sio: Optional[SocketIO] = app.extensions.get("socketio")
    if sio is None:
        return

    @sio.on("connect", namespace=f"/project/{project_id}")
    def project_connect():
        try:
            ok, reason = is_authenticated(project_id=project_id)
        except Exception as e:
            logger.warning("WebSocket connect rejected, auth check failed: %s", e)
            return False
        if not ok:
            if reason:
                logger.info("WebSocket connect rejected: %s", reason)
            return False


def mdv_socketio(app: Flask):
    """
    Experimental and not to be trusted pending design work etc.
    
    Do we have a SocketIO for the entire app and route messages internally,
    - yes probably.
    What `path` should it use? We'll need to make sure it is compatible with
    - the vite dev server proxy
    - the app not being at the root of the domain

    CORS is same-origin only unless SOCKETIO_CORS_ALLOWED_ORIGINS says otherwise.
    """
    global socketio
    cors_allowed_origins = _cors_allowed_origins(app)
    # None is the engineio default (same-origin), but its type hints only allow str or list.
    options: dict[str, Any] = {}
    if cors_allowed_origins is not None:
        options["cors_allowed_origins"] = cors_allowed_origins
    socketio = SocketIO(app, **options)
    log(f"socketio initialized with cors_allowed_origins={cors_allowed_origins!r}")

    # @socketio.on("message")
    # def message(data):
    #     # 'hello world'... if we have need for more logic here, we'll probably use a dictionary of functions for each message type.
    
    #     if data['type'] == "popout":
    #         log(f"popout: {data}")
    #     if data['type'] == "ping":
    #         log(f"ping: {data}")

    #         # socketio.emit("message", {"type": "ping", "message": "bleep bloop I'm a robot"})
    #         # how about getting it to respond only to the client that sent the message?
    #         # socketio.emit("message", {"type": "ping", "message": "bleep bloop I'm a robot"}, to=request.sid)
    #         # ... or maybe I should stick to REST for now.
    #         sid = request.args.get("sid")
    #         # error asyncio.run() cannot be called from a running event loop
    #         # asyncio.run(response(sid, data.get('message')))
    #         # response(sid, data.get('message'))
