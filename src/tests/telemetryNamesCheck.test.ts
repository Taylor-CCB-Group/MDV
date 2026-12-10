import { describe, expect, test } from "vitest";
import { checkTelemetryNames, dashboardNames } from "../../scripts/telemetry-names-check.mjs";

const doc = (names: string) => `# Telemetry from MDV

Settings mention \`OTEL_SERVICE_NAME\`.

## Names the dashboards read

${names}

## Later section

\`not_a_dashboard_name\`
`;

const BEFORE = doc("- `mdv.operation.duration`, labelled `outcome`\n- `Event loop blocked`");

describe("telemetry dashboard name check", () => {
    test("reads only the backticked names inside the dashboards section", () => {
        expect([...dashboardNames(BEFORE)].sort()).toEqual(["Event loop blocked", "mdv.operation.duration", "outcome"]);
        expect(dashboardNames("no section here").size).toBe(0);
    });

    test("passes when the names are unchanged, even if the wording around them changes", () => {
        const after = doc("- `outcome` labels `mdv.operation.duration`\n- logs contain `Event loop blocked`");
        expect(checkTelemetryNames(BEFORE, after, "")).toEqual({ ok: true, removed: [], added: [] });
    });

    test("fails a rename when the PR body has no Dashboards line, listing old and new names", () => {
        const after = BEFORE.replace("`outcome`", "`result`");
        expect(checkTelemetryNames(BEFORE, after, "Renames a label.")).toEqual({
            ok: false,
            removed: ["outcome"],
            added: ["result"],
        });
    });

    test("passes a rename once the PR body has a Dashboards line", () => {
        const after = BEFORE.replace("`outcome`", "`result`");
        const body = "Renames a label.\n\nDashboards: ops PR updates the outcome filter\n";
        expect(checkTelemetryNames(BEFORE, after, body).ok).toBe(true);
        expect(checkTelemetryNames(BEFORE, after, "Dashboards:").ok).toBe(false);
    });

    test("treats a doc that did not exist on the base branch as all names added", () => {
        expect(checkTelemetryNames("", BEFORE, "").added).toEqual([
            "Event loop blocked",
            "mdv.operation.duration",
            "outcome",
        ]);
    });
});
