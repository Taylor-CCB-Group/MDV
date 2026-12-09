#!/usr/bin/env node
/**
 * Point MDV at a local SpatialData.js checkout (dist builds) via pnpm `link:`.
 *
 * Usage:
 *   pnpm link:spatialdata
 *   SPATIALDATA_ROOT=~/code/www/SpatialData.ts pnpm link:spatialdata
 *   pnpm unlink:spatialdata
 *
 * After linking, rebuild upstream when you change it:
 *   (cd "$SPATIALDATA_ROOT" && pnpm --filter @spatialdata/vis build)
 * or keep a watch running in that repo.
 */

import { execSync } from "node:child_process";
import * as fs from "node:fs";
import * as os from "node:os";
import * as path from "node:path";
import { fileURLToPath } from "node:url";

const mdvRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const packageJsonPath = path.join(mdvRoot, "package.json");

const PACKAGE_DIRS = {
    "@spatialdata/avivatorish": "packages/avivatorish",
    "@spatialdata/core": "packages/core",
    "@spatialdata/layers": "packages/layers",
    "@spatialdata/react": "packages/react",
    "@spatialdata/vis": "packages/vis",
    zarrextra: "packages/zarrextra",
};

/**
 * What `unlink` restores. Keep in step with the ranges in package.json — this is a
 * separate copy of them, so it goes stale silently and unlink then writes a pin
 * nobody chose.
 *
 * 0.18.0 is what these pins ask for. It bounds a points-zarr element's per-feature tile
 * index at ~64 MB (LRU over genes), so browsing many genes no longer grows memory without
 * limit (SpatialData.js#340), and widens the codec worker pool to all but two cores, 2-8
 * workers (SpatialData.js#342). It brings zarrextra 0.8.0, exactly, and deck.gl ~9.4.2.
 *
 * 0.17.1: shapes and labels layers compare their feature state
 * by identity rather than sorting and serialising it every render, which made a grid of one
 * layer's categories take ~70 ms per render to pan (SpatialData.js#323).
 *
 * 0.16.0: feature pick events carry the `entryId` of the
 * picked Render Stack entry (`resolvePickedEntryId`), which isolated groups need.
 *
 * 0.15.2 computed channel stats faster in avivatorish and
 * stops the `includeRaster` raster from being scrambled (SpatialData.js#290).
 *
 * 0.15.0 bounds the tiled points cache by the bytes its
 * tiles hold instead of 16 tiles, so zooming back over levels already visited no longer
 * refetches and rebuilds ~50 tile layers per sweep (SpatialData.js#269). 0.14.0 brought
 * zarrextra 0.7.1, which builds the store tree from consolidated metadata in a few
 * requests rather than one per node.
 *
 * 0.13.1 lays the points feature palette out in 2-D, so
 * colour-by-feature works on panels wider than the GPU's maximum texture size (a
 * 12,448-gene Xenium panel exceeded WebGPU's default 8192 and blanked the canvas).
 * 0.13.0 is the first release where an image layer
 * draws reliably on a dev-server reload (StrictMode's double-mount could leave a loaded
 * image undrawn until a layer edit, MDV#580). Below that, 0.10.0 is the
 * release where the progressive points preload moved off
 * the main thread (SpatialData.js#174), turning a preload that never finished on a
 * 4.83M-row Xenium element into 75s, worst task 113s -> ~4.2s. Do not quietly drop back
 * to 0.9.0 to dodge an install problem; it compiles and then freezes the tab.
 *
 * 0.9.0 remains the hard floor: the points worker became the parquet worker with
 * no aliases, so `@spatialdata/core/points-worker`, `enablePointsWorker` and
 * `isPointsWorkerEnabled` are gone and MDV does not compile below it. It is also the
 * first release a production build survives — core loads its vendored parquet-wasm
 * through the `@spatialdata/core/parquet-wasm` export, so MDV's bundler emits the wasm
 * instead of 404ing on a path nothing emitted (MDV#539).
 *
 * Earlier floors, still true underneath: 0.8.0 first published the worker entry as an ES
 * module, and therefore the first that can start it at all — below it
 * `new Worker(url, {type:"module"})` dies on `require is not defined`, and the
 * feature-index scan that fetches a selected feature's points from beyond the memory cap
 * is impossible. It also carries `describeFeatureRowState` (which this app imports rather
 * than mirroring) and the resident-vs-dataset feature counts. 0.7.0 first re-exported
 * `PointsFeatureStateProvider` / `usePointsFeatureState` from the vis entry, and 0.6.0
 * the fill-colour scheme MDV hands a shapes layer (`categoricalPalette: { byValue }`,
 * `numericDomain`) — against 0.4.0 that did not merely fail to typecheck, it crashed
 * the layer at runtime.
 */
const PUBLISHED_RANGES = {
    "@spatialdata/avivatorish": "^0.18.0",
    "@spatialdata/core": "^0.18.0",
    "@spatialdata/layers": "^0.18.0",
    "@spatialdata/react": "^0.18.0",
    "@spatialdata/vis": "^0.18.0",
    zarrextra: "0.8.0",
};

function expandHome(p) {
    if (p.startsWith("~/")) return path.join(os.homedir(), p.slice(2));
    return p;
}

function candidateRoots() {
    const fromEnv = process.env.SPATIALDATA_ROOT?.trim();
    const candidates = [];
    if (fromEnv) candidates.push(expandHome(fromEnv));
    candidates.push(
        path.resolve(mdvRoot, "../SpatialData.ts"),
        path.resolve(mdvRoot, "../SpatialData.js"),
        path.resolve(os.homedir(), "code/www/SpatialData.ts"),
        path.resolve(os.homedir(), "code/www/SpatialData.js"),
    );
    return candidates;
}

function resolveSpatialRoot() {
    for (const root of candidateRoots()) {
        const visPkg = path.join(root, "packages/vis/package.json");
        if (fs.existsSync(visPkg)) return root;
    }
    throw new Error(
        `Could not find SpatialData.js checkout. Set SPATIALDATA_ROOT (tried:\n  ${candidateRoots().join("\n  ")})`,
    );
}

function readPackageJson() {
    return JSON.parse(fs.readFileSync(packageJsonPath, "utf8"));
}

function writePackageJson(pkg) {
    fs.writeFileSync(packageJsonPath, `${JSON.stringify(pkg, null, 2)}\n`);
}

function assertDistBuilt(root) {
    const missing = [];
    for (const [name, rel] of Object.entries(PACKAGE_DIRS)) {
        const distIndex = path.join(root, rel, "dist/index.js");
        if (!fs.existsSync(distIndex)) missing.push(`${name} (${rel}/dist)`);
    }
    if (missing.length) {
        throw new Error(
            `Local SpatialData packages need a build before linking. Missing:\n  ${missing.join("\n  ")}\n` +
                `From ${root}: pnpm build`,
        );
    }
}

function link() {
    const root = resolveSpatialRoot();
    assertDistBuilt(root);
    const pkg = readPackageJson();
    pkg.dependencies ??= {};
    pkg.pnpm ??= {};
    pkg.pnpm.overrides ??= {};

    for (const [name, rel] of Object.entries(PACKAGE_DIRS)) {
        const target = path.join(root, rel);
        const spec = `link:${target}`;
        if (name in pkg.dependencies) pkg.dependencies[name] = spec;
        pkg.pnpm.overrides[name] = spec;
    }

    writePackageJson(pkg);
    console.log(`Linked @spatialdata/* + zarrextra → ${root}`);
    console.log("Running pnpm install…");
    execSync("pnpm install", { cwd: mdvRoot, stdio: "inherit" });
    console.log("\nLinked. Restart Vite (clear .vite cache if needed: rm -rf node_modules/.vite).");
}

function unlinkPackages() {
    const pkg = readPackageJson();
    pkg.dependencies ??= {};
    pkg.pnpm ??= {};
    pkg.pnpm.overrides ??= {};

    for (const [name, range] of Object.entries(PUBLISHED_RANGES)) {
        if (name in pkg.dependencies) pkg.dependencies[name] = range;
        if (pkg.pnpm.overrides[name]?.startsWith("link:")) {
            delete pkg.pnpm.overrides[name];
        }
    }

    writePackageJson(pkg);
    console.log("Restored published @spatialdata/* / zarrextra ranges");
    console.log("Running pnpm install…");
    execSync("pnpm install", { cwd: mdvRoot, stdio: "inherit" });
}

const unlink = process.argv.includes("--unlink") || process.argv.includes("unlink");
if (unlink) unlinkPackages();
else link();
