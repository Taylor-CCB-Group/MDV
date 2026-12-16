import { spawn } from "node:child_process";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { hasFlag, hasPositionalArgs, normalizeRunnerArgs } from "./arg-utils.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const REPO_ROOT = path.resolve(HERE, "../..");
const args = normalizeRunnerArgs(process.argv.slice(2));
const DEFAULT_CATALOG_SPECS = [
    "e2e/catalog/catalog_view.spec.ts",
    "e2e/catalog/project_operations.spec.ts",
    "e2e/catalog/share_project.spec.ts",
];

async function run(command, commandArgs) {
    await new Promise((resolve, reject) => {
        const child = spawn(command, commandArgs, {
            cwd: REPO_ROOT,
            env: process.env,
            stdio: "inherit",
        });
        child.on("exit", (code) => {
            if (code === 0) {
                resolve();
                return;
            }
            reject(new Error(`${command} exited with code ${code}`));
        });
        child.on("error", reject);
    });
}

const forwardedArgs = [...args];
if (!hasPositionalArgs(args)) {
    forwardedArgs.unshift(...DEFAULT_CATALOG_SPECS);
}
if (!hasFlag(args, "--project")) {
    forwardedArgs.push("--project=chromium");
}

await run("node", ["scripts/playwright/run-playwright-cli.mjs", "test", ...forwardedArgs]);
