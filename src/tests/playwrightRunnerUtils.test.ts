import { describe, expect, test } from "vitest";
import { hasFlag, hasPositionalArgs, normalizeRunnerArgs } from "../../scripts/playwright/arg-utils.mjs";
import { playwrightSpawnEnv } from "../../scripts/playwright/playwright-env.mjs";

describe("Playwright runner argument and environment helpers", () => {
    test("normalizeRunnerArgs strips leading literal `--` forwarded by pnpm run", () => {
        expect(normalizeRunnerArgs(["--", "e2e/project/views/view_management.spec.ts", "--reporter=list"])).toEqual([
            "e2e/project/views/view_management.spec.ts",
            "--reporter=list",
        ]);
        expect(normalizeRunnerArgs(["--", "--", "--ui"])).toEqual(["--ui"]);
        expect(normalizeRunnerArgs(["e2e/project/", "--project=chromium"])).toEqual([
            "e2e/project/",
            "--project=chromium",
        ]);
    });

    test("hasPositionalArgs ignores flag values and detects spec paths", () => {
        expect(hasPositionalArgs(["--project", "chromium", "--reporter", "list"])).toBe(false);
        expect(hasPositionalArgs(["--project=chromium", "e2e/project/views/view_management.spec.ts"])).toBe(true);
    });

    test("hasFlag detects exact flags and --flag=value syntax", () => {
        expect(hasFlag(["--project", "chromium"], "--project")).toBe(true);
        expect(hasFlag(["--project=chromium"], "--project")).toBe(true);
        expect(hasFlag(["--workers=1"], "--project")).toBe(false);
    });

    test("playwrightSpawnEnv strips cursor-sandbox-cache PLAYWRIGHT_BROWSERS_PATH", () => {
        const cleaned = playwrightSpawnEnv({
            PATH: "/usr/bin",
            PLAYWRIGHT_BROWSERS_PATH: "/var/folders/xx/cursor-sandbox-cache/pw",
        });
        expect(cleaned.PLAYWRIGHT_BROWSERS_PATH).toBeUndefined();
        expect(cleaned.PATH).toBe("/usr/bin");

        const preserved = playwrightSpawnEnv({
            PLAYWRIGHT_BROWSERS_PATH: "/custom/explicit/browsers",
        });
        expect(preserved.PLAYWRIGHT_BROWSERS_PATH).toBe("/custom/explicit/browsers");
    });
});
