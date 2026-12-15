from flask import Flask, Response

from mdvtools.server_utils import add_safe_headers


def create_test_app():
    app = Flask(__name__)
    app.after_request(add_safe_headers)

    @app.route("/")
    @app.route("/project/<project_id>/")
    def page(project_id=None):
        return Response("<!doctype html><div id='holder'></div>", mimetype="text/html")

    @app.route("/static/js/<path:name>")
    @app.route("/flask/js/<path:name>")
    def js(name):
        response = Response("console.log('ok')", mimetype="text/javascript")
        response.headers["Cache-Control"] = "public, max-age=31536000"
        return response

    @app.route("/static/assets/<path:name>")
    def asset(name):
        response = Response("body {}", mimetype="text/css")
        response.headers["Cache-Control"] = "public, max-age=31536000"
        return response

    @app.route("/state.json")
    def state_json():
        return Response("{}", mimetype="application/json")

    @app.route("/images/<path:name>")
    def image(name):
        response = Response(b"image", mimetype="image/png")
        response.headers["Cache-Control"] = "public, max-age=31536000"
        return response

    return app


def test_html_shells_are_not_stored():
    client = create_test_app().test_client()

    assert client.get("/").headers["Cache-Control"] == "no-store"
    assert client.get("/project/abc/").headers["Cache-Control"] == "no-store"


def test_stable_vite_entry_assets_revalidate():
    client = create_test_app().test_client()

    for path in [
        "/static/js/mdv.js",
        "/static/js/catalog.js",
        "/static/js/login.js",
        "/static/assets/mdv.css",
        "/static/assets/catalog.css",
        "/flask/js/mdv.js",
    ]:
        assert (
            client.get(path).headers["Cache-Control"]
            == "no-cache, max-age=0, must-revalidate"
        )


def test_project_data_and_explicit_cache_headers_are_not_overridden():
    client = create_test_app().test_client()

    assert "Cache-Control" not in client.get("/state.json").headers
    assert (
        client.get("/static/assets/ChartManager-Abc123.js").headers["Cache-Control"]
        == "public, max-age=31536000"
    )
    assert (
        client.get("/images/example.png").headers["Cache-Control"]
        == "public, max-age=31536000"
    )


IMMUTABLE = "public, max-age=31536000, immutable"

# Names from real `build=desktop_pt` output: hashed by Vite, or fixed.
HASHED_FILES = [
    "js/mdv-B4coGEvZ.js",
    "assets/ChartManager-BndN7OT2.js",
    "assets/mdv-CVOPvuaJ.css",
    "assets/densityWorker-a-Bc_dEf.js",
    "assets/parquet_wasm_bg-Cz1x_9Qe.wasm",
    "img/codec-worker-Dk3mQ0aZ.js",
]
UNHASHED_FILES = [
    "assets/fa-solid-900.woff2",
    "assets/roboto-latin-ext-400-normal.woff2",
    "img/mdv_logo.png",
    "manifest.json",
    "load-networks.js",  # `-` + 8 characters, but lowercase: not taken for a hash
    "data/t1-head-imj.offsets.json",
]


def create_static_app(tmp_path, static_url_path="/static"):
    for name in HASHED_FILES + UNHASHED_FILES + ["js/mdv.js", "assets/mdv.css", "index.html"]:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("/* built */")
    app = Flask(__name__, static_folder=str(tmp_path), static_url_path=static_url_path)
    app.after_request(add_safe_headers)

    @app.route("/project/<project_id>/<path:name>")
    def project_file(project_id, name):
        return Response("{}", mimetype="application/json")

    return app


def test_content_hashed_static_files_are_immutable(tmp_path):
    for prefix in ["/static", "/flask"]:
        client = create_static_app(tmp_path, prefix).test_client()
        for name in HASHED_FILES:
            assert client.get(f"{prefix}/{name}").headers["Cache-Control"] == IMMUTABLE, name


def test_unhashed_static_files_keep_flask_revalidation(tmp_path):
    client = create_static_app(tmp_path).test_client()

    for name in UNHASHED_FILES:
        response = client.get(f"/static/{name}")
        assert response.status_code == 200
        assert response.headers["Cache-Control"] == "no-cache", name


def test_unhashed_entries_and_html_are_not_made_immutable(tmp_path):
    client = create_static_app(tmp_path).test_client()

    for name in ["js/mdv.js", "assets/mdv.css"]:
        assert (
            client.get(f"/static/{name}").headers["Cache-Control"]
            == "no-cache, max-age=0, must-revalidate"
        )
    assert client.get("/static/index.html").headers["Cache-Control"] == "no-store"


def test_hashed_looking_names_outside_the_static_folder_are_left_alone(tmp_path):
    client = create_static_app(tmp_path).test_client()

    # A project route, and a hashed name the build does not hold.
    assert "Cache-Control" not in client.get("/project/1/table-B4coGEvZ.json").headers
    missing = client.get("/static/js/mdv-Zz99Zz99.js")
    assert missing.status_code == 404
    assert missing.headers.get("Cache-Control") != IMMUTABLE
