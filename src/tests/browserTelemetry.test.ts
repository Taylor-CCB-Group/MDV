import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";

const initializeFaro = vi.fn();
const tracingCtor = vi.fn();

vi.mock("@grafana/faro-web-sdk", () => ({
    initializeFaro,
    getWebInstrumentations: () => [],
}));
vi.mock("@grafana/faro-web-tracing", () => ({
    TracingInstrumentation: class {
        constructor(options?: unknown) {
            tracingCtor(options);
        }
    },
}));

function serverSays(
    config: object,
    overrides: Partial<{ ok: boolean; redirected: boolean; contentType: string }> = {},
) {
    const fetchMock = vi.fn().mockResolvedValue({
        ok: overrides.ok ?? true,
        redirected: overrides.redirected ?? false,
        headers: new Headers({ "content-type": overrides.contentType ?? "application/json" }),
        json: async () => config,
    });
    vi.stubGlobal("fetch", fetchMock);
    return fetchMock;
}

async function start() {
    // The module starts Faro at most once, so each test loads a fresh copy.
    const { startBrowserTelemetry } = await import("@/utils/browserTelemetry");
    await startBrowserTelemetry();
}

describe("startBrowserTelemetry", () => {
    beforeEach(() => {
        vi.resetModules();
        initializeFaro.mockClear();
        tracingCtor.mockClear();
        window.history.replaceState(null, "", "/project/1");
    });

    afterEach(() => {
        vi.restoreAllMocks();
        vi.unstubAllGlobals();
    });

    it("stays off when the server has no collector", async () => {
        const fetchMock = serverSays({ enabled: false });

        const { isBrowserTelemetryActive, startBrowserTelemetry } = await import("@/utils/browserTelemetry");
        await startBrowserTelemetry();

        expect(fetchMock).toHaveBeenCalledWith("/telemetry/config", { redirect: "manual" });
        expect(initializeFaro).not.toHaveBeenCalled();
        expect(isBrowserTelemetryActive()).toBe(false);
    });

    it("posts to the deployment it was served from, under the server's name and sample rate", async () => {
        serverSays({ enabled: true, app_name: "mdv-test-browser", sample_rate: 0.5 });

        await start();

        expect(initializeFaro).toHaveBeenCalledTimes(1);
        const config = initializeFaro.mock.calls[0][0];
        expect(config.url).toBe(`${window.location.origin}/telemetry/faro`);
        expect(config.app.name).toBe("mdv-test-browser");
        expect(config.sessionTracking).toEqual({ samplingRate: 0.5 });
        expect(tracingCtor).toHaveBeenCalledWith({ omitTraceContextForUnsampledSessions: true });
    });

    it("uses the mounted subpath on reverse-proxied deployments", async () => {
        window.history.replaceState(null, "", "/mdv/project/1");
        const fetchMock = serverSays({ enabled: true, app_name: "mdv-subpath-browser", sample_rate: 1 });

        await start();

        expect(fetchMock).toHaveBeenCalledWith("/mdv/telemetry/config", { redirect: "manual" });
        expect(initializeFaro.mock.calls[0][0].url).toBe(`${window.location.origin}/mdv/telemetry/faro`);
    });

    it("sends timings recorded while Faro was still starting and after startup", async () => {
        serverSays({ enabled: true, app_name: "mdv-test-browser", sample_rate: 1 });
        const pushMeasurement = vi.fn();
        initializeFaro.mockReturnValueOnce({ api: { pushMeasurement } });
        const { isBrowserTelemetryActive, recordBrowserTiming, startBrowserTelemetry } = await import(
            "@/utils/browserTelemetry"
        );

        const starting = startBrowserTelemetry();
        recordBrowserTiming("mdv_spatial_first_load", { duration_ms: 420 }, { chart: "c1" });
        await starting;
        recordBrowserTiming("mdv_spatial_settle_load", { duration_ms: 150 }, { chart: "c1" });

        expect(isBrowserTelemetryActive()).toBe(true);
        expect(pushMeasurement).toHaveBeenNthCalledWith(
            1,
            { type: "mdv_spatial_first_load", values: { duration_ms: 420 } },
            { context: { chart: "c1" } },
        );
        expect(pushMeasurement).toHaveBeenNthCalledWith(
            2,
            { type: "mdv_spatial_settle_load", values: { duration_ms: 150 } },
            { context: { chart: "c1" } },
        );
    });

    it("starts at most once on duplicate calls", async () => {
        const fetchMock = serverSays({ enabled: true, app_name: "mdv-test-browser", sample_rate: 1 });
        const { startBrowserTelemetry } = await import("@/utils/browserTelemetry");

        await Promise.all([startBrowserTelemetry(), startBrowserTelemetry()]);
        await startBrowserTelemetry();

        expect(fetchMock).toHaveBeenCalledTimes(1);
        expect(initializeFaro).toHaveBeenCalledTimes(1);
    });

    it("ignores non-JSON 200 HTML responses without warning", async () => {
        const warnSpy = vi.spyOn(console, "warn").mockImplementation(() => {});
        const json = vi.fn().mockRejectedValue(new SyntaxError("Unexpected token <"));
        vi.stubGlobal(
            "fetch",
            vi.fn().mockResolvedValue({
                ok: true,
                redirected: false,
                headers: new Headers({ "content-type": "text/html; charset=utf-8" }),
                json,
            }),
        );

        const { isBrowserTelemetryActive, startBrowserTelemetry } = await import("@/utils/browserTelemetry");
        await startBrowserTelemetry();

        expect(json).not.toHaveBeenCalled();
        expect(initializeFaro).not.toHaveBeenCalled();
        expect(warnSpy).not.toHaveBeenCalled();
        expect(isBrowserTelemetryActive()).toBe(false);
    });

    it("ignores redirected responses (e.g. auth redirect) without warning", async () => {
        const warnSpy = vi.spyOn(console, "warn").mockImplementation(() => {});
        vi.stubGlobal(
            "fetch",
            vi.fn().mockResolvedValue({
                ok: false,
                redirected: true,
                headers: new Headers({ "content-type": "text/html" }),
                json: vi.fn(),
            }),
        );

        const { isBrowserTelemetryActive, startBrowserTelemetry } = await import("@/utils/browserTelemetry");
        await startBrowserTelemetry();

        expect(initializeFaro).not.toHaveBeenCalled();
        expect(warnSpy).not.toHaveBeenCalled();
        expect(isBrowserTelemetryActive()).toBe(false);
    });

    it("never starts when the API is on another origin", async () => {
        window.history.replaceState(null, "", "/?dir=https://elsewhere.example/project/1");
        const fetchMock = serverSays({ enabled: true, app_name: "x", sample_rate: 1 });

        await start();

        expect(fetchMock).not.toHaveBeenCalled();
        expect(initializeFaro).not.toHaveBeenCalled();
    });

    it("recordSpatialLoaded emits documented browser measurement names matching docs/telemetry.md", async () => {
        const fs = await import("node:fs");
        const path = await import("node:path");
        const telemetryDoc = fs.readFileSync(path.resolve(process.cwd(), "docs/telemetry.md"), "utf8");
        const namesSection = telemetryDoc.split("## Names the dashboards read")[1] ?? "";

        serverSays({ enabled: true, app_name: "mdv-test-browser", sample_rate: 1 });
        const pushMeasurement = vi.fn();
        initializeFaro.mockReturnValueOnce({ api: { pushMeasurement } });

        const { startBrowserTelemetry } = await import("@/utils/browserTelemetry");
        const { recordSpatialLoaded } = await import("@/react/spatialdata/perf");
        await startBrowserTelemetry();

        recordSpatialLoaded("first", 321, { chart: "c1" });
        recordSpatialLoaded("settle", 88, { chart: "c1" });

        expect(pushMeasurement).toHaveBeenNthCalledWith(
            1,
            { type: "mdv_spatial_first_load", values: { duration_ms: 321 } },
            { context: { chart: "c1" } },
        );
        expect(pushMeasurement).toHaveBeenNthCalledWith(
            2,
            { type: "mdv_spatial_settle_load", values: { duration_ms: 88 } },
            { context: { chart: "c1" } },
        );

        for (const contractName of [
            "`app_name`",
            "`mdv_spatial_first_load`",
            "`mdv_spatial_settle_load`",
            "`duration_ms`",
        ]) {
            expect(namesSection).toContain(contractName);
        }
    });
});
