import { describe, expect, test } from "vitest";
import { hasFlag, hasPositionalArgs, normalizeRunnerArgs } from "../../scripts/playwright/arg_utils.mjs";
import { playwrightSpawnEnv } from "../../scripts/playwright/playwright_env.mjs";

describe("Playwright runner argument and environment helpers", () => {
    test("normalizeRunnerArgs strips leading literal `--` forwarded by pnpm run", () => {
        expect(
            normalizeRunnerArgs(["--", "tests_playwright/project/views/view_management.spec.ts", "--reporter=list"]),
        ).toEqual(["tests_playwright/project/views/view_management.spec.ts", "--reporter=list"]);
        expect(normalizeRunnerArgs(["--", "--", "--ui"])).toEqual(["--ui"]);
        expect(normalizeRunnerArgs(["tests_playwright/project/", "--project=chromium"])).toEqual([
            "tests_playwright/project/",
            "--project=chromium",
        ]);
    });

    test("hasPositionalArgs ignores flag values and detects spec paths", () => {
        expect(hasPositionalArgs(["--project", "chromium", "--reporter", "list"])).toBe(false);
        expect(
            hasPositionalArgs(["--project=chromium", "tests_playwright/project/views/view_management.spec.ts"]),
        ).toBe(true);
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
