import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import { describe, expect, test } from "vitest";

const REPO_ROOT = process.cwd();

const trackedFiles = execFileSync("git", ["ls-files", "-z"], { cwd: REPO_ROOT, encoding: "utf8" })
    .split("\0")
    .filter(Boolean);

const KEBAB_FILE_NAME = /^[a-z0-9]+(-[a-z0-9]+)*(\.[a-z]+)+$/;

describe("repository layout and naming", () => {
    test("package.json scripts are one lowercase word or group:kebab-name", () => {
        // The Netlify app's build command runs `npm run vite-build`, so that name stays.
        const allowed = new Set(["vite-build"]);
        const pkg = JSON.parse(fs.readFileSync(path.join(REPO_ROOT, "package.json"), "utf8"));
        const offenders = Object.keys(pkg.scripts).filter(
            (name) => !allowed.has(name) && !/^[a-z]+(:[a-z0-9]+(-[a-z0-9]+)*)?$/.test(name),
        );
        expect(offenders).toEqual([]);
    });

    test("files in scripts/ use kebab-case names", () => {
        const offenders = trackedFiles.filter(
            (f) => f.startsWith("scripts/") && !KEBAB_FILE_NAME.test(path.basename(f)),
        );
        expect(offenders).toEqual([]);
    });

    test("compose files are docker-compose.yml or docker-compose.<name>.yml at the root", () => {
        const offenders = trackedFiles.filter(
            (f) =>
                /compose|override/.test(path.basename(f)) &&
                /\.ya?ml$/.test(f) &&
                !/^docker-compose(\.[a-z0-9-]+)?\.yml$/.test(f),
        );
        expect(offenders).toEqual([]);
    });

    test("the root has one deploy script per platform", () => {
        const deployScripts = trackedFiles.filter((f) => !f.includes("/") && f.startsWith("deploy"));
        expect(deployScripts.sort()).toEqual(["deploy.bat", "deploy.sh"]);
    });

    test("Vitest tests live in src/tests and end in .test.ts or .test.tsx", () => {
        const offenders = trackedFiles.filter(
            (f) =>
                f.startsWith("src/") &&
                /\.(test|spec)\.[cm]?[jt]sx?$/.test(f) &&
                !(f.startsWith("src/tests/") && /\.test\.tsx?$/.test(f)),
        );
        expect(offenders).toEqual([]);
    });

    test("Playwright tests live in e2e and end in .spec.ts", () => {
        const offenders = trackedFiles.filter(
            (f) =>
                /\.(test|spec)\.[cm]?[jt]sx?$/.test(f) &&
                !f.startsWith("src/") &&
                !(f.startsWith("e2e/") && f.endsWith(".spec.ts")),
        );
        expect(offenders).toEqual([]);
    });

    test("Python tests are named test_*.py and live in python/mdvtools/tests or python/manual_tests", () => {
        const offenders = trackedFiles.filter((f) => {
            const name = path.basename(f);
            if (!f.startsWith("python/") || !/^test_.*\.py$|_test\.py$/.test(name)) return false;
            const inHome = f.startsWith("python/mdvtools/tests/") || f.startsWith("python/manual_tests/");
            return !inHome || !name.startsWith("test_");
        });
        expect(offenders).toEqual([]);
    });

    test("test folders exist only at src/tests and python/mdvtools/tests", () => {
        const allowed = new Set(["src/tests", "python/mdvtools/tests"]);
        const folders = new Set<string>();
        for (const f of trackedFiles) {
            const parts = f.split("/");
            for (let i = 0; i < parts.length - 1; i++) {
                if (/^(tests?|__tests__|tests_.*|test_projects)$/.test(parts[i])) {
                    folders.add(parts.slice(0, i + 1).join("/"));
                }
            }
        }
        const offenders = [...folders].filter((d) => ![...allowed].some((a) => d === a || d.startsWith(`${a}/`)));
        expect(offenders).toEqual([]);
    });

    test("examples live only in the root examples folder", () => {
        const offenders = trackedFiles.filter((f) => /(^|\/)examples?\//.test(f) && !f.startsWith("examples/"));
        expect(offenders).toEqual([]);
    });

    test("the mdvtools package holds no file over 5 MB", () => {
        const limit = 5 * 1024 * 1024;
        const offenders = trackedFiles.filter(
            (f) => f.startsWith("python/mdvtools/") && fs.statSync(path.join(REPO_ROOT, f)).size > limit,
        );
        expect(offenders).toEqual([]);
    });
});
