import fs from "node:fs";
import path from "node:path";
import * as ts from "typescript";
import { expect, test } from "vitest";

const REPO_ROOT = process.cwd();
const ROOTS = ["src", "tests_playwright"];
const BASELINE_PATH = path.join(REPO_ROOT, "src/tests/typeAssertionBaseline.json");
const UPDATE_COMMAND = "UPDATE_CAST_BASELINE=1 pnpm exec vitest run src/tests/typeAssertionRatchet.test.ts";

function sourceFiles(dir: string): string[] {
    const files: string[] = [];
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
        const full = path.join(dir, entry.name);
        if (entry.isDirectory()) {
            if (entry.name !== "node_modules") files.push(...sourceFiles(full));
        } else if (/\.tsx?$/.test(entry.name) && !entry.name.endsWith(".d.ts")) {
            files.push(full);
        }
    }
    return files;
}

/** Counts `x as T` and `<T>x`, leaving out `as const`, which narrows without overriding the checker. */
function countTypeAssertions(file: string): number {
    const kind = file.endsWith(".tsx") ? ts.ScriptKind.TSX : ts.ScriptKind.TS;
    const source = ts.createSourceFile(file, fs.readFileSync(file, "utf8"), ts.ScriptTarget.Latest, true, kind);
    let count = 0;
    const visit = (node: ts.Node) => {
        if (ts.isAsExpression(node) || ts.isTypeAssertionExpression(node)) {
            const isConst = ts.isTypeReferenceNode(node.type) && node.type.typeName.getText(source) === "const";
            if (!isConst) count += 1;
        }
        ts.forEachChild(node, visit);
    };
    visit(source);
    return count;
}

function currentCounts(): Record<string, number> {
    const counts: Record<string, number> = {};
    for (const root of ROOTS) {
        for (const file of sourceFiles(path.join(REPO_ROOT, root))) {
            const count = countTypeAssertions(file);
            if (count > 0) counts[path.relative(REPO_ROOT, file).split(path.sep).join("/")] = count;
        }
    }
    return Object.fromEntries(Object.entries(counts).sort(([a], [b]) => a.localeCompare(b)));
}

test("no file gains a type assertion beyond its baseline", () => {
    const counts = currentCounts();
    if (process.env.UPDATE_CAST_BASELINE) {
        fs.writeFileSync(BASELINE_PATH, `${JSON.stringify(counts, null, 4)}\n`);
    }
    const baseline: Record<string, number> = fs.existsSync(BASELINE_PATH)
        ? JSON.parse(fs.readFileSync(BASELINE_PATH, "utf8"))
        : {};

    const problems: string[] = [];
    for (const [file, count] of Object.entries(counts)) {
        const allowed = baseline[file] ?? 0;
        if (count > allowed) {
            problems.push(
                `${file}: ${count} type assertions, baseline allows ${allowed}. Type the value instead; if the cast is unavoidable, raise the baseline with ${UPDATE_COMMAND} and say why in the PR.`,
            );
        }
    }
    for (const [file, allowed] of Object.entries(baseline)) {
        const count = counts[file] ?? 0;
        if (count < allowed) {
            problems.push(
                `${file}: ${count} type assertions, baseline still allows ${allowed}. Lower it with ${UPDATE_COMMAND}.`,
            );
        }
    }
    expect(problems).toEqual([]);
});
