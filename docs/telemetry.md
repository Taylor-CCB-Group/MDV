# Telemetry from MDV

MDV can send server traces and metrics over OTLP/HTTP and browser timings to a Grafana Faro receiver, and it sends nothing unless a deployment sets the variables below. [ADR 0025](adr/0025-self-hosted-grafana-observability.md) explains the design. The Grafana stack that receives the data runs beside MDV on each server and is kept in a separate operations repository.

## Settings

| Variable | What it does |
|---|---|
| `OTEL_EXPORTER_OTLP_ENDPOINT` | Switches server telemetry on and says where to send OTLP/HTTP data, such as `http://alloy:4318` (HTTP, not gRPC `:4317`) |
| `OTEL_SERVICE_NAME` | Names the deployment in Grafana (server default `unknown_service`). Also sets the browser Faro `app_name` to `<OTEL_SERVICE_NAME>-browser` (default `mdv-browser`, even when only `FARO_COLLECTOR_URL` is set). Give each deployment on a server its own name |
| `OTEL_TRACES_SAMPLER`, `OTEL_TRACES_SAMPLER_ARG` | Keep a fraction of traces, such as `parentbased_traceidratio` and `0.2` for 20%. Default records all traces. Request metrics still count every request |
| `FARO_COLLECTOR_URL` | Switches browser telemetry on and says where MDV forwards it, such as `http://alloy:12347/collect` |
| `FARO_API_KEY` | Sent with each forwarded browser post. It must match the collector's key |
| `FARO_SAMPLE_RATE` | Records a fraction of browser sessions, such as `0.2` for 20%. Default is `1` (all sessions) |
| `GEVENT_MAX_BLOCKING_TIME` | How long the event loop may stay blocked before MDV reports it, in seconds. gevent's default is 0.1 |

## Connect a deployment

Start the stack first, because it creates the `mdv-telemetry` network. Then add the following to the MDV service in the deployment's Compose file and recreate that service:

```yaml
services:
  mdv_app:
    environment:
      OTEL_EXPORTER_OTLP_ENDPOINT: http://alloy:4318
      OTEL_SERVICE_NAME: <deployment name>
      FARO_COLLECTOR_URL: http://alloy:12347/collect
      FARO_API_KEY: <the stack's FARO_API_KEY>
    networks:
      - default
      - mdv-telemetry

networks:
  mdv-telemetry:
    external: true
```

Compose does not create an external network, so the `mdv-telemetry` network must exist whenever the MDV service is recreated, such as on a redeploy. Stopping the stack keeps the network, but `docker compose down` or removing the network by hand takes it away. If it is missing, start the stack to create it, or remove the 4 variables and the `mdv-telemetry` entries from the service.

With `FARO_COLLECTOR_URL` set, MDV's pages check `GET telemetry/config` on their own deployment and load Grafana Faro, which records page loads, Web Vitals, request timings and uncaught errors, but not console messages. Faro posts to `POST telemetry/faro` on the same deployment, and MDV forwards each post to the collector. MDV refuses posts from other origins, posts over 256 KiB and more than 10 posts a second from one address, with bursts of up to 100. With auth on, sign-in is needed too.

## Names the dashboards read

The stack's dashboards and Grafana settings query these names. Renaming or removing one, or changing its labels, needs a matching change to the stack. A pull request that changes a name in this section fails the Telemetry dashboard names check until its description has a line starting with "Dashboards:" that says how the stack will follow.

Server metrics, with the name Prometheus stores in brackets:

- `mdv.operation.duration` (`mdv_operation_duration_seconds`), labelled `mdv.operation` and `outcome`
- `mdv.operation.memory_growth` (`mdv_operation_memory_growth_bytes`), labelled `mdv.operation` and `outcome`
- `mdv.event_loop.blocked_time` (`mdv_event_loop_blocked_time_seconds_total`)
- `http.server.request.duration` (`http_server_request_duration_seconds`), labelled `http.route` and `http.response.status_code`, from the Flask instrumentation, which MDV switches to the current HTTP names by setting `OTEL_SEMCONV_STABILITY_OPT_IN=http`
- `process.cpu.time` (`process_cpu_time_seconds_total`), `process.memory.usage` (`process_memory_usage_bytes`) and `process.open_file_descriptor.count` (`process_open_file_descriptor_count`), from the system metrics instrumentation

Browser measurements and labels, sent through Faro:

- `app_name`, set to `<OTEL_SERVICE_NAME>-browser` (default `mdv-browser`), used to filter deployments on the browser dashboard
- `mdv_spatial_first_load` and `mdv_spatial_settle_load`, each with a `duration_ms` value

Logs:

- While a request is traced, every line of a log message ends with ` trace_id=<32 hex digits>`. Grafana uses it to link a log line to its trace and to find a span's logs.
- Event loop stall warnings include the literal text `Event loop blocked`, which the logs dashboard filters on.
