/**
 * Browser telemetry with Grafana Faro, off unless the server switches it on.
 *
 * The page asks `telemetry/config` on its own deployment. When the server has
 * `FARO_COLLECTOR_URL` set, the page loads Faro, which records page loads,
 * Web Vitals, how long each request takes and uncaught errors, and posts them to
 * `telemetry/faro` on the same deployment. The server forwards them to Alloy
 * (ADR 0025). Faro's tracing also adds a `traceparent` header to MDV's own
 * requests, so a slow request in the browser links to its trace on the server.
 *
 * Faro is only downloaded when telemetry is on. A page whose API is on another
 * origin, such as a hosted preview pointed at a server with `?dir=`, never
 * starts it, because the server only accepts posts from its own pages.
 */
import type { Faro } from "@grafana/faro-web-sdk";
import { buildApiUrl } from "@/utils/mdvRouting";

type TelemetryConfig = { enabled: false } | { enabled: true; app_name: string; sample_rate: number };

type Timing = { type: string; values: Record<string, number>; context?: Record<string, string> };

let started = false;
let settled = false;
let faro: Faro | null = null;
// Timings recorded before startup has finished, such as a spatial chart that
// loads while the config request is still out. Sent once Faro starts.
const pending: Timing[] = [];
const MAX_PENDING = 50;

function parseTelemetryConfig(raw: unknown): TelemetryConfig | null {
    if (typeof raw !== "object" || raw === null) return null;
    if ("enabled" in raw && raw.enabled === false) return { enabled: false };
    if (
        "enabled" in raw &&
        raw.enabled === true &&
        "app_name" in raw &&
        typeof raw.app_name === "string" &&
        "sample_rate" in raw &&
        typeof raw.sample_rate === "number" &&
        Number.isFinite(raw.sample_rate)
    ) {
        return { enabled: true, app_name: raw.app_name, sample_rate: raw.sample_rate };
    }
    return null;
}

/** Whether browser telemetry is running or still starting up. */
export function isBrowserTelemetryActive() {
    return faro !== null || !settled;
}

/**
 * Send a named timing, such as how long the spatial canvas took to load, as a Faro
 * measurement. Grafana finds it in Loki under `{source="faro", kind="measurement"}`
 * with `type=<type>`. Does nothing while browser telemetry is off.
 */
export function recordBrowserTiming(type: string, values: Record<string, number>, context?: Record<string, string>) {
    if (faro) {
        faro.api.pushMeasurement({ type, values }, { context });
    } else if (!settled && pending.length < MAX_PENDING) {
        pending.push({ type, values, context });
    }
}

export async function startBrowserTelemetry() {
    if (started) return;
    started = true;
    try {
        const collectUrl = new URL(buildApiUrl("telemetry/faro"), window.location.href);
        if (collectUrl.origin !== window.location.origin) return;

        // Avoid following auth redirects to login HTML or external IdPs, and ignore
        // non-JSON 200 responses (e.g. SPA HTML fallbacks).
        const response = await fetch(buildApiUrl("telemetry/config"), { redirect: "manual" });
        if (!response.ok || response.redirected) return;
        const contentType = response.headers?.get("content-type") ?? "";
        if (!contentType.includes("application/json")) return;
        const config = parseTelemetryConfig(await response.json());
        if (!config?.enabled || config.sample_rate <= 0) return;

        const [{ initializeFaro, getWebInstrumentations }, { TracingInstrumentation }] = await Promise.all([
            import("@grafana/faro-web-sdk"),
            import("@grafana/faro-web-tracing"),
        ]);
        faro = initializeFaro({
            url: collectUrl.toString(),
            app: {
                name: config.app_name,
                version: import.meta.env.VITE_GIT_COMMIT_HASH || "dev",
            },
            sessionTracking: { samplingRate: config.sample_rate },
            // MDV writes a lot to the console. Uncaught errors are still recorded.
            // Omit `traceparent` for unsampled browser sessions so the server's
            // parent-based sampler does not drop backend traces and log trace IDs.
            instrumentations: [
                ...getWebInstrumentations({ captureConsole: false }),
                new TracingInstrumentation({ omitTraceContextForUnsampledSessions: true }),
            ],
        });
        for (const { type, values, context } of pending) {
            faro.api.pushMeasurement({ type, values }, { context });
        }
    } catch (error) {
        // Telemetry must never get in the way of using MDV.
        console.warn("Browser telemetry did not start", error);
    } finally {
        settled = true;
        pending.length = 0;
    }
}
