"""
Lightweight Flask server for serving MDV project data and metadata.

This module provides a minimal Flask application that exposes endpoints
for serving project data, images, configurations, and handling file operations
with support for HTTP range requests and security headers.
"""
import argparse
import json
import logging
import os
import sys
import zlib
from flask import (
    Flask,
    render_template,
    request,
    make_response,
    jsonify,
)

from werkzeug.security import safe_join
from mdvtools.mdvproject import MDVProject, save_state_response
from mdvtools.ucsc_proxy_extension import UcscProxyServerExtension

from mdvtools.server_utils import (
    send_file,
    get_range,
    add_safe_headers,
)
from mdvtools.entry_assets import register_entry_assets
from mdvtools.project_router import SingleProjectShim
from mdvtools.repository_proxy import register_repository_routes
from mdvtools.workspace_view_routes import register_workspace_view_routes

logger = logging.getLogger(__name__)


def _resolve_track_file(path: str, track_directories: list[str]) -> str | None:
    for track_directory in track_directories:
        file_name = safe_join(track_directory, path)
        if file_name is not None and os.path.exists(file_name):
            real_file = os.path.realpath(file_name)
            real_dir = os.path.realpath(track_directory)
            if os.path.isfile(real_file) and real_file.startswith(real_dir + os.sep):
                return file_name
    return None


def create_app(
    project: MDVProject,
    compress_column_data: bool = False,
    track_directories: list[str] | None = None,
) -> Flask:
    """
    Create and configure a Flask application for serving MDV project data.

    Args:
        project (MDVProject): The MDV project instance to serve

    Returns:
        Flask: Configured Flask application
    """
    app = Flask(__name__)
    app.after_request(add_safe_headers)
    register_entry_assets(app)
    resolved_track_directories = [
        os.path.abspath(project.trackfolder),
        *[
            os.path.abspath(track_directory)
            for track_directory in (track_directories or [])
        ],
    ]

    @app.route("/")
    def project_index():
        return render_template("page.html")

    # gets the raw byte data and packages it in the correct response
    @app.route("/get_data", methods=["POST"])
    def get_data():
        try:
            data = request.json
            if not data or "columns" not in data or "data_source" not in data:
                raise ValueError(
                    "Request must contain JSON with 'columns' and 'data_source'"
                )
            bytes_ = project.get_byte_data(data["columns"], data["data_source"])
            if compress_column_data:
                bytes_ = zlib.compress(bytes_)
            response = make_response(bytes_)
            response.headers.set("Content-Type", "application/octet-stream")
            return response
        except Exception as e:
            print(e)
            return "Problem handling request", 400

    # images contained in the project
    @app.route("/images/<path:path>")
    def images(path):
        response = make_response(send_file(safe_join(project.imagefolder, path)))
        response.headers['Cache-Control'] = 'public, max-age=31536000'  # Cache for 1 year
        return response

    # All the project's metadata
    # this method is no longer used - configs are referenced quite directly
    @app.route("/get_configs", methods=["GET", "POST"])
    def get_configs():
        return jsonify(project.get_configs())
    
    # json files are obtained by url instead  of 
    @app.route("/<file>.json")
    def get_json_file(file: str):
        if project.dir is None:
            return "Project directory not found", 404
        path = safe_join(project.dir, file + ".json")
        if path is None or not os.path.exists(path):
            return "File not found", 404
        return send_file(path)


    # gets a particular view
    @app.route("/get_view", methods=["POST"])
    def get_view():
        data = request.json
        if not data or "view" not in data:
            return "Request must contain JSON with 'view'", 400
        return jsonify(project.get_view(data["view"]))

    # get any custom row data
    @app.route("/get_row_data", methods=["POST"])
    def get_row_data():
        req = request.json
        if req is None:
            return json.dumps({"data": None})
        path = safe_join(
            project.dir, "rowdata", req["datasource"], f"{req['index']}.json"
        )
        if path is None or not os.path.exists(path):
            return json.dumps({"data": None})
        with open(path, encoding='utf-8') as f:
            return f.read()

    # get arbitrary data
    @app.route("/get_binary_data", methods=["POST"])
    def get_binary_data():
        req = request.json
        try:
            if req is None or "datasource" not in req or "name" not in req:
                return "Request must contain JSON with 'datasource' and 'name'", 400
            if project.dir is None or not os.path.exists(project.dir):
                return "Project directory not found", 404
            path = safe_join(
                project.dir, "binarydata", req["datasource"], f"{req['name']}.gz"
            )
            if path is None or not os.path.exists(path):
                return "Binary data not found", 404
            with open(path, "rb") as f:
                data = f.read()
        except Exception:
            # data='' # satisfy type checker - was None, haven't tested if this is better or worse.
            # probably better to return an error.
            return "Problem getting binary data", 500
        return data

    # only the specified region of track files (bam,bigbed,tabix)
    # needs to be returned
    @app.route("/tracks/<path:path>")
    def send_track(path):
        file_name = _resolve_track_file(path, resolved_track_directories)
        if file_name is None:
            return "File not found", 404
        range_header = request.headers.get("Range", None)
        if not range_header:
            return send_file(file_name)
        return get_range(file_name, range_header)

    # spatial data files (zarr stores etc.)
    @app.route("/spatial/<path:path>")
    def get_spatialdata(path):
        file_path = safe_join(project.dir, "spatial", path)
        if file_path is None or not os.path.exists(file_path):
            return "File not found", 404
        return send_file(file_path)

    @app.route("/save_state", methods=["POST"])
    def save_data():
        success = True
        state = None
        try:
            state = request.json
            project.save_state(state)
        except Exception:
            success = False
        return jsonify(save_state_response(success, state))
        
    # The object proxy the browser's Icechunk storage talks to (ADR-0032).
    # The shim drops the routes' access_level, which plain Flask doesn't take.
    register_repository_routes(project, SingleProjectShim(app))
    # workspace views, in views_v2.json (ADR 0028)
    register_workspace_view_routes(project, SingleProjectShim(app))

    # Register app-wide `/ucsc_proxy` via the extension.
    UcscProxyServerExtension().register_global_routes(app, app.config)
    return app


def serve_project(
    project: MDVProject | str,
    port: int = 5050,
    open_browser: bool = True,
    compress_column_data: bool = False,
    track_directories: list[str] | None = None,
):
    """Serve an MDV project using a lightweight Flask server. 
    Args:
        project (MDVProject | str): The MDV project instance or path to the project directory.
        port (int): The port to run the server on. Defaults to 5050.
        open_browser (bool): Whether to open the browser automatically. Defaults to True.
        compress_column_data (bool): Whether to compress column data. Defaults to False.
        track_directories (list[str] | None): Extra directories searched by /tracks after the default track folder.
    """
    if isinstance(project, str):
        project = MDVProject(project)
    app = create_app(
        project,
        compress_column_data=compress_column_data,
        track_directories=track_directories,
    )
    if open_browser:
        import webbrowser
        webbrowser.open(f"http://localhost:{port}/")
    app.run(port=port)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Serve an MDV project.")
    parser.add_argument("path", help="Path to the MDV project directory.")
    parser.add_argument(
        "--track-dir",
        action="append",
        default=[],
        help="Extra track directory searched by /tracks after the default track folder. Repeat to add multiple directories.",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=5050,
        help="Port to serve on.",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="Do not open the browser automatically.",
    )
    parser.add_argument(
        "--compress-column-data",
        action="store_true",
        help="Compress column data responses.",
    )
    return parser


if __name__ == "__main__":
    try:
        args = _build_parser().parse_args()
        path = args.path
        if not os.path.exists(path):
            raise FileNotFoundError(f"{path} not found")
        ds_path = os.path.join(path, "datasources.json")
        if not os.path.exists(ds_path):
            raise FileNotFoundError(f"{path} does not contain a valid MDV project.")
        serve_project(
            MDVProject(path),
            port=args.port,
            open_browser=not args.no_browser,
            compress_column_data=args.compress_column_data,
            track_directories=args.track_dir,
        )

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)
