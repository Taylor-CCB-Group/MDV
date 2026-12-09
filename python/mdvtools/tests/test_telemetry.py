import io
import logging
from collections import OrderedDict
from types import SimpleNamespace

import pytest
from flask import Flask, request
from werkzeug.routing import Rule

from mdvtools import telemetry
from mdvtools.logging_config import TRACE_ID_RECORD_ATTR, _Formatter


def _record(msg="hello", **extra) -> logging.LogRecord:
    record = logging.LogRecord("mdv", logging.INFO, __file__, 1, msg, None, None)
    record.__dict__.update(extra)
    return record


def test_init_does_nothing_without_an_endpoint(monkeypatch):
    monkeypatch.delenv("OTEL_EXPORTER_OTLP_ENDPOINT", raising=False)
    app = Flask(__name__)

    assert telemetry.init_telemetry(app) is False
    # Instrumenting replaces wsgi_app on the instance and adds an after_request hook.
    assert "wsgi_app" not in vars(app)
    assert not app.after_request_funcs


def test_log_lines_carry_the_trace_id_only_when_there_is_one():
    formatter = _Formatter(fmt="%(message)s")

    assert formatter.format(_record(**{TRACE_ID_RECORD_ATTR: "ab" * 16})) == f"hello trace_id={'ab' * 16}"
    assert formatter.format(_record(**{TRACE_ID_RECORD_ATTR: ""})) == "hello"
    assert formatter.format(_record()) == "hello"


def test_every_line_of_an_exception_log_carries_the_trace_id():
    formatter = _Formatter(fmt="%(message)s")
    try:
        raise ValueError("bad file")
    except ValueError:
        import sys

        record = _record(**{TRACE_ID_RECORD_ATTR: "ab" * 16}, exc_info=sys.exc_info())

    lines = formatter.format(record).splitlines()

    assert lines[0] == f"hello trace_id={'ab' * 16}"
    assert lines[-1] == f"ValueError: bad file trace_id={'ab' * 16}"
    assert all(line.endswith(f" trace_id={'ab' * 16}") for line in lines)


def test_formatter_strips_cr_from_crlf_lines_before_appending_trace_id():
    formatter = _Formatter(fmt="%(message)s")
    record = _record("first\r\nsecond", **{TRACE_ID_RECORD_ATTR: "ab" * 16})

    formatted = formatter.format(record)

    assert formatted == f"first trace_id={'ab' * 16}\nsecond trace_id={'ab' * 16}"
    assert "\r" not in formatted


def test_log_records_get_the_current_trace_id_without_colliding_with_extra():
    pytest.importorskip("opentelemetry.sdk")
    from opentelemetry.sdk.trace import TracerProvider

    tracer = TracerProvider().get_tracer(__name__)
    original_factory = logging.getLogRecordFactory()
    test_logger = logging.getLogger("mdvtools.tests.extra_trace_id")
    try:
        telemetry._add_trace_ids_to_log_records()
        make_record = logging.getLogRecordFactory()

        with tracer.start_as_current_span("request") as span:
            inside = make_record("mdv", logging.INFO, __file__, 1, "x", None, None)
            with_extra = test_logger.makeRecord(
                "mdv", logging.INFO, __file__, 1, "x", (), None, extra={"trace_id": "caller-value"}
            )
        outside = make_record("mdv", logging.INFO, __file__, 1, "x", None, None)
    finally:
        logging.setLogRecordFactory(original_factory)

    expected = format(span.get_span_context().trace_id, "032x")
    assert getattr(inside, TRACE_ID_RECORD_ATTR) == expected
    assert getattr(with_extra, TRACE_ID_RECORD_ATTR) == expected
    assert getattr(with_extra, "trace_id") == "caller-value"
    assert getattr(outside, TRACE_ID_RECORD_ATTR) == ""


SAME_SITE = {"Sec-Fetch-Site": "same-origin"}


@pytest.fixture
def browser_app(monkeypatch):
    """An app with browser telemetry on, recording what it forwards to Alloy."""
    requests = pytest.importorskip("requests")
    monkeypatch.setenv("FARO_COLLECTOR_URL", "http://alloy:12347/collect")
    monkeypatch.setenv("FARO_API_KEY", "secret")
    monkeypatch.setenv("OTEL_SERVICE_NAME", "mdv-test")
    forwarded = []

    class Upstream:
        status_code = 202

    def post(self, url, data, headers, timeout, allow_redirects):
        forwarded.append((url, data, headers, timeout, allow_redirects))
        return Upstream()

    monkeypatch.setattr(requests.Session, "post", post)
    app = Flask(__name__)
    telemetry.register_browser_telemetry(app)
    return app.test_client(), forwarded


def test_browser_config_is_off_without_a_collector(monkeypatch):
    monkeypatch.delenv("FARO_COLLECTOR_URL", raising=False)
    app = Flask(__name__)
    telemetry.register_browser_telemetry(app)
    client = app.test_client()

    assert client.get("/telemetry/config").json == {"enabled": False}
    assert client.post("/telemetry/faro", data="{}", headers=SAME_SITE).status_code == 404


def test_browser_config_names_the_deployment(browser_app):
    client, _ = browser_app

    assert client.get("/telemetry/config").json == {
        "enabled": True,
        "app_name": "mdv-test-browser",
        "sample_rate": 1.0,
    }


@pytest.mark.parametrize("raw_rate,expected", [("", 1.0), ("0.25", 0.25), ("not-a-number", 1.0), ("-0.1", 1.0), ("1.5", 1.0), ("nan", 1.0), ("inf", 1.0)])
def test_browser_config_handles_blank_and_invalid_env_values(browser_app, monkeypatch, raw_rate, expected):
    client, _ = browser_app
    monkeypatch.setenv("OTEL_SERVICE_NAME", "")
    monkeypatch.setenv("FARO_SAMPLE_RATE", raw_rate)

    response = client.get("/telemetry/config")

    assert response.status_code == 200
    assert response.json == {
        "enabled": True,
        "app_name": "mdv-browser",
        "sample_rate": expected,
    }


def test_posts_from_this_site_reach_alloy_with_the_api_key(browser_app):
    client, forwarded = browser_app

    response = client.post(
        "/telemetry/faro",
        data=b'{"meta":{}}',
        headers={**SAME_SITE, "Content-Encoding": "gzip"},
        content_type="application/json",
    )

    assert response.status_code == 202
    [(url, data, headers, timeout, allow_redirects)] = forwarded
    assert url == "http://alloy:12347/collect"
    assert data == b'{"meta":{}}'
    assert headers["X-API-Key"] == "secret"
    assert "Content-Encoding" not in headers
    assert timeout == (2, 5)
    assert allow_redirects is False


def test_upstream_failure_returns_502(monkeypatch):
    requests = pytest.importorskip("requests")
    monkeypatch.setenv("FARO_COLLECTOR_URL", "http://alloy:12347/collect")

    def fail_post(self, url, data, headers, timeout, allow_redirects):
        raise requests.ConnectionError("alloy down")

    monkeypatch.setattr(requests.Session, "post", fail_post)
    app = Flask(__name__)
    telemetry.register_browser_telemetry(app)

    response = app.test_client().post("/telemetry/faro", data="{}", headers=SAME_SITE)

    assert response.status_code == 502


@pytest.mark.parametrize(
    "headers",
    [
        {"Sec-Fetch-Site": "cross-site"},
        {"Origin": "https://elsewhere.example"},
        {"Origin": "https://"},
        {"Origin": "://"},
        {"Origin": "localhost"},
        {"Origin": "http://localhost/path"},
        {"Origin": "ftp://localhost"},
        {},
    ],
)
def test_posts_from_other_sites_are_refused(browser_app, headers):
    client, forwarded = browser_app

    assert client.post("/telemetry/faro", data="{}", headers=headers).status_code == 403
    assert forwarded == []


def test_older_browsers_pass_when_origin_matches_the_host(browser_app):
    client, forwarded = browser_app

    response = client.post("/telemetry/faro", data="{}", headers={"Origin": "http://localhost"})

    assert response.status_code == 202
    assert len(forwarded) == 1


def test_older_browsers_match_last_x_forwarded_host_entry(browser_app):
    client, forwarded = browser_app

    response = client.post(
        "/telemetry/faro",
        data="{}",
        headers={"Origin": "https://mdv.example.org", "X-Forwarded-Host": "spoofed.example, mdv.example.org"},
    )
    refused = client.post(
        "/telemetry/faro",
        data="{}",
        headers={"Origin": "https://spoofed.example", "X-Forwarded-Host": "spoofed.example, mdv.example.org"},
    )

    assert response.status_code == 202
    assert refused.status_code == 403
    assert len(forwarded) == 1


def test_large_posts_are_refused(browser_app):
    client, forwarded = browser_app

    response = client.post("/telemetry/faro", data=b"x" * (256 * 1024 + 1), headers=SAME_SITE)

    assert response.status_code == 413
    assert forwarded == []


def test_chunked_posts_are_allowed_within_limit_and_refused_when_oversized(browser_app):
    from werkzeug.test import EnvironBuilder

    client, forwarded = browser_app

    def chunked_environ(payload: bytes):
        env = EnvironBuilder(path="/telemetry/faro", method="POST", headers=list(SAME_SITE.items())).get_environ()
        env.pop("CONTENT_LENGTH", None)
        env["wsgi.input"] = io.BytesIO(payload)
        env["wsgi.input_terminated"] = True
        return env

    ok_resp = client.open(chunked_environ(b'{"ok":1}'))
    big_resp = client.open(chunked_environ(b"x" * (256 * 1024 + 1)))

    assert ok_resp.status_code == 202
    assert big_resp.status_code == 413
    assert len(forwarded) == 1
    assert forwarded[0][1] == b'{"ok":1}'


def test_one_address_cannot_post_beyond_its_burst(browser_app, monkeypatch):
    client, _ = browser_app
    # Stop the clock, so no tokens refill while the posts run.
    monkeypatch.setattr(telemetry, "time", SimpleNamespace(monotonic=lambda: 1000.0))
    headers = {**SAME_SITE, "X-Forwarded-For": "203.0.113.7"}

    statuses = [client.post("/telemetry/faro", data="{}", headers=headers).status_code for _ in range(101)]
    other = client.post("/telemetry/faro", data="{}", headers={**SAME_SITE, "X-Forwarded-For": "203.0.113.8"})

    assert statuses[:100] == [202] * 100
    assert statuses[100] == 429
    assert other.status_code == 202


def test_a_client_cannot_reset_its_limit_by_spoofing_forwarded_for(browser_app, monkeypatch):
    client, _ = browser_app
    monkeypatch.setattr(telemetry, "time", SimpleNamespace(monotonic=lambda: 1000.0))

    # The reverse proxy appends the address it saw, so only the last entry is trusted.
    statuses = [
        client.post(
            "/telemetry/faro",
            data="{}",
            headers={**SAME_SITE, "X-Forwarded-For": f"198.51.100.{i % 250}, 203.0.113.9"},
        ).status_code
        for i in range(101)
    ]

    assert statuses[100] == 429


def test_rate_limit_buckets_evict_lru_at_cap(monkeypatch):
    monkeypatch.setattr(telemetry, "time", SimpleNamespace(monotonic=lambda: 1000.0))
    buckets: OrderedDict[str, tuple[float, float]] = OrderedDict()

    assert telemetry._take_token(buckets, "a", max_buckets=2) is True
    assert telemetry._take_token(buckets, "b", max_buckets=2) is True
    # Touch "a" so "b" becomes least recently used.
    assert telemetry._take_token(buckets, "a", max_buckets=2) is True
    assert telemetry._take_token(buckets, "c", max_buckets=2) is True

    assert list(buckets.keys()) == ["a", "c"]


def test_global_rate_limit_caps_aggregate_traffic_across_distinct_addresses(browser_app, monkeypatch):
    client, _ = browser_app
    monkeypatch.setattr(telemetry, "time", SimpleNamespace(monotonic=lambda: 1000.0))
    monkeypatch.setattr(telemetry, "_BROWSER_GLOBAL_POST_BURST", 3.0)

    statuses = [
        client.post("/telemetry/faro", data="{}", headers={**SAME_SITE, "X-Forwarded-For": f"203.0.113.{i}"}).status_code
        for i in range(4)
    ]

    assert statuses == [202, 202, 202, 429]


def test_operations_run_untouched_while_telemetry_is_off(monkeypatch):
    monkeypatch.delenv("OTEL_EXPORTER_OTLP_ENDPOINT", raising=False)

    @telemetry.traced("mdv.test")
    def double(x):
        """Doubles x."""
        return x * 2

    with telemetry.operation("mdv.test", **{"mdv.columns": 1}) as note:
        note(**{"mdv.bytes": 3})

    assert double(4) == 8
    assert double.__doc__ == "Doubles x."


class _Histogram:
    def __init__(self):
        self.records = []

    def record(self, value, attributes):
        self.records.append((value, attributes))


@pytest.fixture
def recorded(monkeypatch):
    """Telemetry on, with spans and histogram records kept in memory."""
    pytest.importorskip("opentelemetry.sdk")
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.export import SimpleSpanProcessor
    from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter

    monkeypatch.setenv("OTEL_EXPORTER_OTLP_ENDPOINT", "http://alloy:4318")
    spans = InMemorySpanExporter()
    provider = TracerProvider()
    provider.add_span_processor(SimpleSpanProcessor(spans))
    monkeypatch.setattr(telemetry, "otel_trace", SimpleNamespace(get_tracer=provider.get_tracer))
    duration, memory_growth = _Histogram(), _Histogram()
    monkeypatch.setattr(telemetry, "_operation_histograms", lambda: (duration, memory_growth))
    return spans, duration, memory_growth


def test_an_operation_records_a_span_its_duration_and_memory_growth(recorded):
    spans, duration, memory_growth = recorded

    with telemetry.operation("mdv.get_byte_data", **{"mdv.columns": 2}) as note:
        note(**{"mdv.bytes": 16})

    [span] = spans.get_finished_spans()
    assert span.name == "mdv.get_byte_data"
    assert span.attributes is not None
    assert span.attributes["mdv.columns"] == 2
    assert span.attributes["mdv.bytes"] == 16
    assert "process.memory.change" in span.attributes
    labels = {"mdv.operation": "mdv.get_byte_data", "outcome": "ok"}
    assert [attributes for _, attributes in duration.records] == [labels]
    assert [attributes for _, attributes in memory_growth.records] == [labels]
    assert memory_growth.records[0][0] >= 0


def test_a_failed_operation_is_recorded_as_an_error_and_still_raises(recorded):
    spans, duration, _ = recorded

    @telemetry.traced("mdv.upload.anndata")
    def fail():
        raise ValueError("bad file")

    with pytest.raises(ValueError):
        fail()

    [span] = spans.get_finished_spans()
    assert not span.status.is_ok
    assert duration.records[0][1] == {"mdv.operation": "mdv.upload.anndata", "outcome": "error"}


def test_a_blocking_report_names_the_mdv_code_innermost_first():
    report = [
        "=" * 80,
        "\n2026-11-12T14:29:13Z : Greenlet <Greenlet: get_data> appears to be blocked",
        "Blocked Stack (for thread id 0x1):",
        '  File "/app/.venv/lib/python3.12/site-packages/flask/app.py", line 880, in full_dispatch_request\n    rv = self.dispatch_request()\n',
        '  File "/app/python/mdvtools/server.py", line 362, in get_data\n    bytes_ = project.get_byte_data(...)\n',
        '  File "/app/python/mdvtools/mdvproject.py", line 2575, in get_byte_data\n    byte_list.append(...)\n',
        '  File "/app/.venv/lib/python3.12/site-packages/h5py/_hl/dataset.py", line 1100, in __array__\n    self.read_direct(arr)\n',
        "Info:",
        '  File "/app/python/mdvtools/other.py", line 1, in not_in_the_blocked_stack\n',
    ]

    assert telemetry._blocked_frames(report) == "mdvproject.py:2575 get_byte_data < server.py:362 get_data"


def test_each_greenlet_keeps_its_latest_request_span_until_the_next_one():
    pytest.importorskip("opentelemetry.sdk")
    greenlet = pytest.importorskip("greenlet")
    from opentelemetry.sdk.trace import TracerProvider

    provider = TracerProvider()
    telemetry._remember_request_spans(provider)
    tracer = provider.get_tracer(__name__)
    current = greenlet.getcurrent()

    try:
        with tracer.start_as_current_span("request") as request_span:
            with tracer.start_as_current_span("mdv.get_byte_data"):
                during = telemetry._request_spans.get(current)
        # gunicorn sends a file response after the request's span has ended.
        while_sending = telemetry._request_spans.get(current)
        with tracer.start_as_current_span("next request") as next_span:
            pass
        final = telemetry._request_spans.get(current)
    finally:
        telemetry._request_spans.pop(current, None)

    assert during == request_span.get_span_context()
    assert while_sending == request_span.get_span_context()
    assert final == next_span.get_span_context()


def test_a_blocked_loop_warning_carries_the_blocked_requests_trace_id(caplog):
    pytest.importorskip("opentelemetry.sdk")
    from opentelemetry.trace import SpanContext

    span_context = SpanContext(trace_id=0xAB, span_id=0xCD, is_remote=False)
    original_factory = logging.getLogRecordFactory()
    try:
        telemetry._add_trace_ids_to_log_records()
        with caplog.at_level(logging.WARNING, logger=telemetry.logger.name):
            telemetry._log_blocked_loop(0.1, [], span_context)
            telemetry._log_blocked_loop(0.1, [], None)
    finally:
        logging.setLogRecordFactory(original_factory)

    assert [getattr(r, TRACE_ID_RECORD_ATTR) for r in caplog.records] == [format(0xAB, "032x"), ""]


def test_an_unsampled_request_replaces_the_previous_requests_span():
    pytest.importorskip("opentelemetry.instrumentation.flask")
    greenlet = pytest.importorskip("greenlet")
    from opentelemetry import trace
    from opentelemetry.instrumentation.flask import FlaskInstrumentor
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.sampling import ALWAYS_OFF
    from opentelemetry.trace import SpanContext

    app = Flask(__name__)
    FlaskInstrumentor().instrument_app(app, tracer_provider=TracerProvider(sampler=ALWAYS_OFF))
    app.before_request(telemetry._remember_request_span)
    seen = {}
    current = greenlet.getcurrent()

    @app.get("/")
    def index():
        seen["request"] = trace.get_current_span().get_span_context()
        seen["remembered"] = telemetry._request_spans.get(greenlet.getcurrent())
        return ""

    telemetry._request_spans[current] = SpanContext(trace_id=0xAB, span_id=0xCD, is_remote=False)
    try:
        app.test_client().get("/")
    finally:
        FlaskInstrumentor().uninstrument_app(app)
        telemetry._request_spans.pop(current, None)

    assert seen["remembered"] == seen["request"]


def test_name_span_after_project_route_renames_span_and_sets_http_route():
    pytest.importorskip("opentelemetry.instrumentation.flask")
    from opentelemetry.instrumentation.flask import FlaskInstrumentor
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.export import SimpleSpanProcessor
    from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter
    from opentelemetry.semconv.attributes.http_attributes import HTTP_ROUTE

    spans = InMemorySpanExporter()
    provider = TracerProvider()
    provider.add_span_processor(SimpleSpanProcessor(spans))
    app = Flask(__name__)
    FlaskInstrumentor().instrument_app(app, tracer_provider=provider)
    app.after_request(telemetry._name_span_after_project_route)

    @app.get("/project/<project_id>/<path:subpath>")
    def project_route(project_id, subpath):
        endpoint = request.url_rule.endpoint if request.url_rule else None
        methods = request.url_rule.methods if request.url_rule else None
        request.url_rule = Rule("/project/<project_id>/get_data", endpoint=endpoint, methods=methods)
        return "ok"

    try:
        assert app.test_client().get("/project/42/get_data").status_code == 200
    finally:
        FlaskInstrumentor().uninstrument_app(app)

    [span] = spans.get_finished_spans()
    assert span.name == "GET /project/<project_id>/get_data"
    assert span.attributes is not None
    assert span.attributes[HTTP_ROUTE] == "/project/<project_id>/get_data"


def test_excluded_telemetry_request_suppresses_sqlalchemy_spans_and_clears_request_span():
    pytest.importorskip("opentelemetry.instrumentation.flask")
    pytest.importorskip("opentelemetry.instrumentation.sqlalchemy")
    greenlet = pytest.importorskip("greenlet")
    from opentelemetry.instrumentation.flask import FlaskInstrumentor
    from opentelemetry.instrumentation.sqlalchemy import SQLAlchemyInstrumentor
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.export import SimpleSpanProcessor
    from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter
    from opentelemetry.trace import SpanContext
    from sqlalchemy import create_engine, text

    spans = InMemorySpanExporter()
    provider = TracerProvider()
    provider.add_span_processor(SimpleSpanProcessor(spans))
    telemetry._remember_request_spans(provider)

    engine = create_engine("sqlite:///:memory:")
    SQLAlchemyInstrumentor().instrument(engine=engine, tracer_provider=provider)
    app = Flask(__name__)
    FlaskInstrumentor().instrument_app(app, tracer_provider=provider, excluded_urls=telemetry._EXCLUDED_URLS)
    app.before_request(telemetry._suppress_excluded_request_telemetry)
    app.teardown_request(telemetry._restore_excluded_request_telemetry)
    app.before_request(telemetry._remember_request_span)

    @app.before_request
    def auth_db_lookup():
        with engine.connect() as conn:
            conn.execute(text("SELECT 1"))

    @app.get("/telemetry/config")
    def cfg():
        return {"enabled": False}

    current = greenlet.getcurrent()
    telemetry._request_spans[current] = SpanContext(trace_id=0xAB, span_id=0xCD, is_remote=False)
    try:
        assert app.test_client().get("/telemetry/config").status_code == 200
        remembered = telemetry._request_spans.get(current)
    finally:
        FlaskInstrumentor().uninstrument_app(app)
        SQLAlchemyInstrumentor().uninstrument(engine=engine)
        telemetry._request_spans.pop(current, None)

    assert spans.get_finished_spans() == ()
    assert remembered is None


def test_watch_event_loop_spawns_greenlet_from_hub_callback_and_disables_gevent_reports(monkeypatch):
    pytest.importorskip("opentelemetry.sdk")
    gevent = pytest.importorskip("gevent")
    greenlet = pytest.importorskip("greenlet")
    from gevent import monkey
    from gevent.events import EventLoopBlocked
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.trace import SpanContext
    from zope.event import subscribers

    scheduled = []
    hub = gevent.get_hub()
    current = greenlet.getcurrent()
    span_context = SpanContext(trace_id=0x12, span_id=0x34, is_remote=False)
    prev_print_reports = gevent.config.print_blocking_reports
    prev_monitor_thread = gevent.config.monitor_thread
    prev_subscribers_len = len(subscribers)

    monkeypatch.setattr(monkey, "is_module_patched", lambda name: name == "socket")
    monkeypatch.setattr(hub, "start_periodic_monitoring_thread", lambda: object())
    monkeypatch.setattr(
        hub,
        "loop",
        SimpleNamespace(run_callback_threadsafe=lambda fn, *args: scheduled.append((fn, args))),
    )
    telemetry._request_spans[current] = span_context
    try:
        started = telemetry._watch_event_loop(TracerProvider())
        assert started is True
        assert gevent.config.print_blocking_reports is False

        on_event = subscribers[-1]
        on_event(EventLoopBlocked(current, 0.2, ["Blocked Stack", "Info:"], hub=hub))
    finally:
        del subscribers[prev_subscribers_len:]
        gevent.config.print_blocking_reports = prev_print_reports
        gevent.config.monitor_thread = prev_monitor_thread
        telemetry._request_spans.pop(current, None)

    assert len(scheduled) == 1
    callback, args = scheduled[0]
    assert callback is gevent.spawn
    assert callable(args[0])
    assert args[1:] == (0.2, ["Blocked Stack", "Info:"], span_context)


def test_operation_survives_resident_memory_failure_and_uses_real_meter_provider(monkeypatch):
    import os

    pytest.importorskip("opentelemetry.sdk")
    from opentelemetry.sdk.metrics import MeterProvider
    from opentelemetry.sdk.metrics.export import InMemoryMetricReader
    from opentelemetry.sdk.trace import TracerProvider
    from opentelemetry.sdk.trace.export import SimpleSpanProcessor
    from opentelemetry.sdk.trace.export.in_memory_span_exporter import InMemorySpanExporter

    monkeypatch.setenv("OTEL_EXPORTER_OTLP_ENDPOINT", "http://alloy:4318")
    spans = InMemorySpanExporter()
    tracer_provider = TracerProvider()
    tracer_provider.add_span_processor(SimpleSpanProcessor(spans))
    metric_reader = InMemoryMetricReader()
    meter_provider = MeterProvider(metric_readers=[metric_reader])

    class BrokenProcess:
        def memory_info(self):
            raise OSError("proc unavailable")

    monkeypatch.setattr(telemetry, "otel_trace", SimpleNamespace(get_tracer=tracer_provider.get_tracer))
    monkeypatch.setattr(telemetry, "otel_metrics", SimpleNamespace(get_meter=meter_provider.get_meter))
    monkeypatch.setattr(telemetry, "_process", (os.getpid(), BrokenProcess()))
    telemetry._operation_histograms.cache_clear()
    try:
        with telemetry.operation("mdv.resilient") as note:
            note(**{"mdv.bytes": 4})
    finally:
        telemetry._operation_histograms.cache_clear()

    [span] = spans.get_finished_spans()
    assert span.name == "mdv.resilient"
    assert span.attributes is not None
    assert "process.memory.change" not in span.attributes
    metrics_data = metric_reader.get_metrics_data()
    assert metrics_data is not None
    metric_names = {
        m.name
        for rm in metrics_data.resource_metrics
        for sm in rm.scope_metrics
        for m in sm.metrics
    }
    assert "mdv.operation.duration" in metric_names


def test_operation_histograms_emit_documented_names_units_and_labels(monkeypatch):
    import os

    pytest.importorskip("opentelemetry.sdk")
    from opentelemetry.sdk.metrics import MeterProvider
    from opentelemetry.sdk.metrics.export import InMemoryMetricReader
    from opentelemetry.sdk.trace import TracerProvider

    monkeypatch.setenv("OTEL_EXPORTER_OTLP_ENDPOINT", "http://alloy:4318")
    tracer_provider = TracerProvider()
    metric_reader = InMemoryMetricReader()
    meter_provider = MeterProvider(metric_readers=[metric_reader])

    class GrowingProcess:
        def __init__(self) -> None:
            self.calls = 0

        def memory_info(self):
            self.calls += 1
            return SimpleNamespace(rss=100 * 1024 * 1024 + self.calls * 1024 * 1024)

    monkeypatch.setattr(telemetry, "otel_trace", SimpleNamespace(get_tracer=tracer_provider.get_tracer))
    monkeypatch.setattr(telemetry, "otel_metrics", SimpleNamespace(get_meter=meter_provider.get_meter))
    monkeypatch.setattr(telemetry, "_process", (os.getpid(), GrowingProcess()))
    telemetry._operation_histograms.cache_clear()
    try:
        with telemetry.operation("mdv.contract_check"):
            pass
    finally:
        telemetry._operation_histograms.cache_clear()

    metrics_data = metric_reader.get_metrics_data()
    assert metrics_data is not None
    by_name = {
        m.name: m
        for rm in metrics_data.resource_metrics
        for sm in rm.scope_metrics
        for m in sm.metrics
    }
    assert set(by_name) >= {"mdv.operation.duration", "mdv.operation.memory_growth"}
    assert by_name["mdv.operation.duration"].unit == "s"
    assert by_name["mdv.operation.memory_growth"].unit == "By"
    for name in ("mdv.operation.duration", "mdv.operation.memory_growth"):
        data_points = getattr(by_name[name].data, "data_points")
        attrs = dict(data_points[0].attributes or {})
        assert attrs == {"mdv.operation": "mdv.contract_check", "outcome": "ok"}


def test_event_loop_blocked_counter_and_log_message_contract(monkeypatch, caplog):
    pytest.importorskip("opentelemetry.sdk")
    gevent = pytest.importorskip("gevent")
    greenlet = pytest.importorskip("greenlet")
    from gevent import monkey
    from gevent.events import EventLoopBlocked
    from opentelemetry import metrics as otel_metrics_api
    from opentelemetry.sdk.metrics import MeterProvider
    from opentelemetry.sdk.metrics.export import InMemoryMetricReader
    from opentelemetry.sdk.trace import TracerProvider
    from zope.event import subscribers

    scheduled = []
    hub = gevent.get_hub()
    current = greenlet.getcurrent()
    metric_reader = InMemoryMetricReader()
    meter_provider = MeterProvider(metric_readers=[metric_reader])
    prev_print_reports = gevent.config.print_blocking_reports
    prev_monitor_thread = gevent.config.monitor_thread
    prev_subscribers_len = len(subscribers)

    monkeypatch.setattr(otel_metrics_api, "get_meter", meter_provider.get_meter)
    monkeypatch.setattr(monkey, "is_module_patched", lambda name: name == "socket")
    monkeypatch.setattr(hub, "start_periodic_monitoring_thread", lambda: object())
    monkeypatch.setattr(
        hub,
        "loop",
        SimpleNamespace(run_callback_threadsafe=lambda fn, *args: scheduled.append((fn, args))),
    )
    try:
        assert telemetry._watch_event_loop(TracerProvider()) is True
        subscribers[-1](EventLoopBlocked(current, 0.25, ["Blocked Stack", "Info:"], hub=hub))
    finally:
        del subscribers[prev_subscribers_len:]
        gevent.config.print_blocking_reports = prev_print_reports
        gevent.config.monitor_thread = prev_monitor_thread

    _, (report_fn, *report_args) = scheduled[0]
    with caplog.at_level(logging.WARNING, logger=telemetry.logger.name):
        report_fn(*report_args)

    assert any("Event loop blocked" in r.getMessage() for r in caplog.records)
    metrics_data = metric_reader.get_metrics_data()
    assert metrics_data is not None
    by_name = {
        m.name: m
        for rm in metrics_data.resource_metrics
        for sm in rm.scope_metrics
        for m in sm.metrics
    }
    assert "mdv.event_loop.blocked_time" in by_name
    assert by_name["mdv.event_loop.blocked_time"].unit == "s"


def test_telemetry_dashboard_names_match_docs_telemetry_md():
    """Guard Grafana dashboard contract names in docs/telemetry.md against silent drift."""
    import inspect
    from pathlib import Path

    repo_root = Path(__file__).resolve().parents[3]
    doc_path = repo_root / "docs" / "telemetry.md"
    assert doc_path.is_file(), f"Missing {doc_path}"
    doc = doc_path.read_text(encoding="utf-8")
    section_marker = "## Names the dashboards read"
    assert section_marker in doc
    names_section = doc.split(section_marker, 1)[1]

    # Process metrics pinned in telemetry._PROCESS_METRICS
    for process_metric in (
        "process.cpu.time",
        "process.memory.usage",
        "process.open_file_descriptor.count",
    ):
        assert process_metric in telemetry._PROCESS_METRICS
        assert f"`{process_metric}`" in names_section

    # Server metrics, labels, HTTP semconv opt-in, and log strings
    telemetry_src = inspect.getsource(telemetry)
    for token in (
        "mdv.operation.duration",
        "mdv.operation.memory_growth",
        "mdv.operation",
        "outcome",
        "mdv.event_loop.blocked_time",
        "OTEL_SEMCONV_STABILITY_OPT_IN",
        "Event loop blocked",
    ):
        assert token in telemetry_src, f"Expected {token!r} in telemetry.py"
        assert token in names_section, f"Expected {token!r} in docs/telemetry.md § Names the dashboards read"

    # Log trace_id suffix contract
    assert "trace_id=" in names_section

