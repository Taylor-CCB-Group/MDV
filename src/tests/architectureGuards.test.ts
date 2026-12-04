import fs from "node:fs";
import path from "node:path";
import { describe, expect, test } from "vitest";

const REPO_ROOT = process.cwd();

function walkFiles(dir: string, predicate: (filePath: string) => boolean): string[] {
    if (!fs.existsSync(dir)) return [];
    const results: string[] = [];
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
        const full = path.join(dir, entry.name);
        if (entry.isDirectory()) {
            results.push(...walkFiles(full, predicate));
        } else if (predicate(full)) {
            results.push(full);
        }
    }
    return results.sort();
}

function stripComments(source: string): string {
    return source.replace(/\/\*[\s\S]*?\*\//g, "").replace(/\/\/.*$/gm, "");
}

describe("mechanical architecture guards (converted from agent prose)", () => {
    test("spatial image channel controls never import or call debounce/use-debounce", () => {
        const guardedFiles = [
            "src/react/components/spatialLayers/ImageLayerPanel.tsx",
            "src/react/components/ColorChannelComponents.tsx",
            "src/react/spatialdata/image_layer_runtime.ts",
        ];

        for (const rel of guardedFiles) {
            const code = stripComments(fs.readFileSync(path.join(REPO_ROOT, rel), "utf8"));
            expect(code, `${rel} must not import use-debounce`).not.toMatch(/from\s+["']use-debounce["']/);
            expect(code, `${rel} must not use debounce()`).not.toMatch(/\buseDebouncedCallback\b|\bdebounce\s*\(/);
        }
    });

    test("src/react/spatialdata/perf.ts is the sole spatial perf flag and timer mechanism", () => {
        const spatialFiles = walkFiles(
            path.join(REPO_ROOT, "src/react/spatialdata"),
            (f) => f.endsWith(".ts") || f.endsWith(".tsx"),
        );

        for (const file of spatialFiles) {
            const rel = path.relative(REPO_ROOT, file);
            if (rel === "src/react/spatialdata/perf.ts") continue;
            const code = stripComments(fs.readFileSync(file, "utf8"));
            expect(code, `${rel} must not read MDV_SPATIAL_PERF directly`).not.toContain("MDV_SPATIAL_PERF");
            expect(code, `${rel} must use perf.ts instead of console.time`).not.toMatch(/\bconsole\.time(End)?\s*\(/);
        }
    });

    test("MDV never calls zarrextra enableWorkerChunkDecode directly (SpatialData.js owns codec workers)", () => {
        const srcFiles = walkFiles(
            path.join(REPO_ROOT, "src"),
            (f) =>
                (f.endsWith(".ts") || f.endsWith(".tsx") || f.endsWith(".js")) &&
                !f.includes(`${path.sep}tests${path.sep}`),
        );

        for (const file of srcFiles) {
            const rel = path.relative(REPO_ROOT, file);
            const code = stripComments(fs.readFileSync(file, "utf8"));
            expect(code, `${rel} must not call enableWorkerChunkDecode directly`).not.toMatch(
                /\benableWorkerChunkDecode\b/,
            );
        }
    });

    test("every file calling usePointsFeatureState opts out of React Compiler via 'use no memo'", () => {
        const srcFiles = walkFiles(
            path.join(REPO_ROOT, "src"),
            (f) => (f.endsWith(".ts") || f.endsWith(".tsx")) && !f.includes(`${path.sep}tests${path.sep}`),
        );

        const callers: string[] = [];
        for (const file of srcFiles) {
            const code = stripComments(fs.readFileSync(file, "utf8"));
            if (/\busePointsFeatureState\s*\(/.test(code)) {
                const rel = path.relative(REPO_ROOT, file);
                callers.push(rel);
                expect(code, `${rel} calls usePointsFeatureState and must include 'use no memo'`).toMatch(
                    /["']use no memo["']/,
                );
            }
        }
        expect(callers.length).toBeGreaterThan(0);
    });

    test("modern spatialdata and workspace directories contain zero `as any` or `as unknown as` casts", () => {
        const cleanRoots = ["src/react/spatialdata", "src/react/workspace"];
        const violations: string[] = [];

        for (const root of cleanRoots) {
            const files = walkFiles(path.join(REPO_ROOT, root), (f) => f.endsWith(".ts") || f.endsWith(".tsx"));
            for (const file of files) {
                const rel = path.relative(REPO_ROOT, file);
                const code = stripComments(fs.readFileSync(file, "utf8"));
                if (/\bas\s+any\b/.test(code) || /\bas\s+unknown\s+as\b/.test(code)) {
                    violations.push(rel);
                }
            }
        }

        expect(violations).toEqual([]);
    });

    test("Playwright specs never import removed legacy testUtils/tempProject and clean up temp projects in finally", () => {
        const pwFiles = walkFiles(path.join(REPO_ROOT, "tests_playwright"), (f) => f.endsWith(".ts"));
        expect(pwFiles.length).toBeGreaterThan(0);

        for (const file of pwFiles) {
            const rel = path.relative(REPO_ROOT, file);
            const code = stripComments(fs.readFileSync(file, "utf8"));
            expect(code, `${rel} must not import legacy testUtils`).not.toMatch(/from\s+["'][^"']*testUtils/);
            expect(code, `${rel} must not import deprecated tempProject`).not.toMatch(/from\s+["'][^"']*tempProject/);

            if (rel.startsWith(`tests_playwright${path.sep}project${path.sep}`) && rel.endsWith(".spec.ts")) {
                if (code.includes("createTemporaryProject")) {
                    expect(code, `${rel} creates a temp project without finally { cleanup() }`).toMatch(
                        /\bfinally\s*\{[\s\S]*?\.cleanup\s*\(/,
                    );
                }
            }
        }
    });
});
