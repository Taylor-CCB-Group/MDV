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

    test("chart code moved to the chart host does not reach for ChartManager again", () => {
        // grows as each need moves to ChartHost (docs/design/workspace/chartmanager-audit.md, step 2b)
        const movedFiles = [
            "src/spatial_stats/domainSourceEnv.ts",
            "src/spatial_stats/CrossPcfChartComponent.tsx",
            "src/spatial_stats/useFollowLegacyInteractions.ts",
            "src/react/chartLinkHooks.ts",
            "src/react/spatialdata/table_association.ts",
        ];
        for (const rel of movedFiles) {
            const code = stripComments(fs.readFileSync(path.join(REPO_ROOT, rel), "utf8"));
            expect(code, `${rel} must use its chart's host, not window.mdv.chartManager`).not.toMatch(
                /\bmdv\.chartManager\b/,
            );
            expect(code, `${rel} must use useChartHost(), not useChartManager()`).not.toMatch(/\buseChartManager\s*\(/);
        }
    });

    test("chart code finds datasources and loads columns through its host", () => {
        // files that still use ChartManager for other needs (theme, the computed graph) until those move
        const files = [
            "src/charts/BaseChart.ts",
            "src/charts/TableChart.js",
            "src/charts/GenomeBrowser.js",
            "src/react/components/SpatialDataMDVReact.tsx",
            "src/react/components/HighlightedFeatureComponent.tsx",
            "src/react/hooks.ts",
        ];
        const dataNeeds =
            /\b(chartManager|cm)\??\.(dataSources|dsIndex|getDataSource|loadColumnSet|loadColumnSetAsync|_getColumnsAsync)\b/;
        for (const rel of files) {
            const code = stripComments(fs.readFileSync(path.join(REPO_ROOT, rel), "utf8"));
            expect(code, `${rel} must use its host's dataSources and columns`).not.toMatch(dataNeeds);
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

    test("every component calling usePointsFeatureState opts out of React Compiler via 'use no memo'", () => {
        const srcFiles = walkFiles(
            path.join(REPO_ROOT, "src"),
            (f) => (f.endsWith(".ts") || f.endsWith(".tsx")) && !f.includes(`${path.sep}tests${path.sep}`),
        );

        const callers: string[] = [];
        for (const file of srcFiles) {
            const code = stripComments(fs.readFileSync(file, "utf8"));
            const rel = path.relative(REPO_ROOT, file);
            for (const call of code.matchAll(/\busePointsFeatureState\s*\(/g)) {
                callers.push(rel);
                const before = code.slice(0, call.index);
                const starts = [
                    ...before.matchAll(/^(?:export\s+)?(?:default\s+)?(?:function\s+\w+|const\s+\w+\s*=)/gm),
                ];
                const component = before.slice(starts.at(-1)?.index ?? 0);
                expect(component, `${rel}: each component calling usePointsFeatureState needs 'use no memo'`).toMatch(
                    /["']use no memo["']/,
                );
            }
        }
        expect(callers.length).toBeGreaterThan(0);
    });

    test("the workspace runtime builds charts without ChartManager", () => {
        const files = walkFiles(path.join(REPO_ROOT, "src/react/workspace/runtime"), (f) => /\.tsx?$/.test(f));
        const violations = files.filter((file) =>
            /ChartManager\b|\bchartManager\b/.test(stripComments(fs.readFileSync(file, "utf8"))),
        );
        expect(files.length).toBeGreaterThan(0);
        expect(violations.map((file) => path.relative(REPO_ROOT, file))).toEqual([]);
    });

    test("the workspace reads datasources through ProjectData, not ChartManager's list", () => {
        const files = walkFiles(path.join(REPO_ROOT, "src/react/workspace"), (f) => /\.tsx?$/.test(f));
        const violations = files.filter((file) =>
            /\b(cm|chartManager)\??\.dataSources\b/.test(stripComments(fs.readFileSync(file, "utf8"))),
        );
        expect(violations.map((file) => path.relative(REPO_ROOT, file))).toEqual([]);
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
        const pwFiles = walkFiles(path.join(REPO_ROOT, "e2e"), (f) => f.endsWith(".ts"));
        expect(pwFiles.length).toBeGreaterThan(0);

        for (const file of pwFiles) {
            const rel = path.relative(REPO_ROOT, file);
            const code = stripComments(fs.readFileSync(file, "utf8"));
            expect(code, `${rel} must not import legacy testUtils`).not.toMatch(/from\s+["'][^"']*testUtils/);
            expect(code, `${rel} must not import deprecated tempProject`).not.toMatch(/from\s+["'][^"']*tempProject/);

            if (rel.startsWith(`e2e${path.sep}project${path.sep}`) && rel.endsWith(".spec.ts")) {
                const created = code.match(/\bcreateTemporaryProject\w*\s*\(/g)?.length ?? 0;
                const cleaned = [...code.matchAll(/\bfinally\s*\{/g)].filter((m) => {
                    let depth = 0;
                    let end = m.index + m[0].length - 1;
                    do {
                        if (code[end] === "{") depth++;
                        else if (code[end] === "}") depth--;
                        end++;
                    } while (depth > 0 && end < code.length);
                    return /\.cleanup\s*\(/.test(code.slice(m.index, end));
                }).length;
                expect(
                    cleaned,
                    `${rel} creates ${created} temp projects but has ${cleaned} finally { cleanup() }`,
                ).toBeGreaterThanOrEqual(created);
            }
        }
    });

    test("Playwright project specs avoid networkidle, `as unknown as`, and new `as any` / DOM setAttribute mutations", () => {
        // Legacy ratchet caps (discovered during ablation eval: 8/9 replicates copied `as any` and
        // 2/9 copied `setAttribute` from existing specs). New specs must stay at 0; legacy caps only shrink.
        const legacyAsAnyCap: Record<string, number> = {
            "e2e/project/charts/chart_creation_single.spec.ts": 1,
            "e2e/project/charts/color_legend_categorical.spec.ts": 1,
            "e2e/project/charts/color_legend_continuous.spec.ts": 1,
            "e2e/project/charts/density_grid_selection.spec.ts": 6,
            "e2e/project/charts/scatter_selection_tools.spec.ts": 12,
            "e2e/project/table_react/rename_table_column.spec.ts": 6,
            "e2e/project/table_react/soft_delete_column.spec.ts": 14,
        };
        const legacySetAttributeAllowlist = new Set([
            "e2e/project/charts/density_grid_selection.spec.ts",
            "e2e/project/charts/scatter_selection_tools.spec.ts",
        ]);

        const specFiles = walkFiles(path.join(REPO_ROOT, "e2e/project"), (f) => f.endsWith(".spec.ts"));
        expect(specFiles.length).toBeGreaterThan(0);

        for (const file of specFiles) {
            const rel = path.relative(REPO_ROOT, file).split(path.sep).join("/");
            const code = stripComments(fs.readFileSync(file, "utf8"));
            expect(code, `${rel} must not use flaky waitForLoadState("networkidle")`).not.toContain("networkidle");
            expect(code, `${rel} must not use \`as unknown as\` casts`).not.toMatch(/\bas\s+unknown\s+as\b/);

            const asAnyCount = (code.match(/\bas\s+any\b/g) ?? []).length;
            const maxAllowed = legacyAsAnyCap[rel] ?? 0;
            expect(
                asAnyCount,
                `${rel} has ${asAnyCount} \`as any\` casts (max allowed: ${maxAllowed}); add typed helpers instead`,
            ).toBeLessThanOrEqual(maxAllowed);

            if (!legacySetAttributeAllowlist.has(rel)) {
                expect(code, `${rel} must not mutate app DOM via setAttribute() inside tests`).not.toMatch(
                    /\.setAttribute\s*\(/,
                );
            }
        }
    });
});
