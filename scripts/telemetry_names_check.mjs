// Fails a pull request that changes a name the Grafana dashboards read, unless its body has a
// "Dashboards:" line saying how the separate operations stack will follow the change.
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import { pathToFileURL } from "node:url";

const DOC_PATH = "docs/telemetry.md";
const SECTION = "## Names the dashboards read";

/** The backticked names in the dashboards section of docs/telemetry.md. */
export function dashboardNames(markdown) {
    const start = markdown.indexOf(SECTION);
    if (start === -1) return new Set();
    const rest = markdown.slice(start + SECTION.length);
    const end = rest.search(/^## /m);
    const section = end === -1 ? rest : rest.slice(0, end);
    return new Set([...section.matchAll(/`([^`\n]+)`/g)].map((match) => match[1]));
}

export function checkTelemetryNames(baseDoc, headDoc, prBody) {
    const before = dashboardNames(baseDoc);
    const after = dashboardNames(headDoc);
    const removed = [...before].filter((name) => !after.has(name)).sort();
    const added = [...after].filter((name) => !before.has(name)).sort();
    const changed = removed.length > 0 || added.length > 0;
    const acknowledged = /^Dashboards:[ \t]*\S/m.test(prBody ?? "");
    return { ok: !changed || acknowledged, removed, added };
}

function baseDocument(baseSha) {
    try {
        return execFileSync("git", ["show", `${baseSha}:${DOC_PATH}`], { encoding: "utf8" });
    } catch {
        return "";
    }
}

if (import.meta.url === pathToFileURL(process.argv[1]).href) {
    const baseSha = process.env.BASE_SHA;
    if (!baseSha) throw new Error("BASE_SHA is not set");
    const result = checkTelemetryNames(baseDocument(baseSha), fs.readFileSync(DOC_PATH, "utf8"), process.env.PR_BODY);
    const list = (names) => (names.length > 0 ? names.join(", ") : "none");
    const summary = `Removed: ${list(result.removed)}. Added: ${list(result.added)}.`;
    if (result.removed.length === 0 && result.added.length === 0) {
        console.log("No dashboard names changed.");
    } else if (result.ok) {
        console.log(`::notice file=${DOC_PATH}::Dashboard names changed. ${summary}`);
    } else {
        console.log(
            `::error file=${DOC_PATH}::Dashboard names changed. ${summary} The Grafana dashboards in the operations repository query these names. Add a line starting "Dashboards:" to the PR description saying how the stack will follow the change.`,
        );
        process.exitCode = 1;
    }
}
