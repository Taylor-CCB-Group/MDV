import type { SimpleFeatureCollection } from "@deck.gl-community/editable-layers";
import { Matrix4 } from "@math.gl/core";
import { domainArea, domainContains } from "intraspatial/spatial/domain";
import { describe, expect, test } from "vitest";
import type { Gate } from "@/react/gates/types";
import {
    type AnalysisFrame,
    frameFromMatrix,
    identityFrame,
    regionsScaleFrame,
    withPhysicalUnit,
} from "@/spatial_stats/analysisFrame";
import { binAtX, miniCurvePath } from "@/spatial_stats/CrossPcfCurves";
import { matrixAt, pairCurve } from "@/spatial_stats/CrossPcfMatrix";
import { crossPcfInDomain, gatherCells } from "@/spatial_stats/crossPcfCompute";
import type { DomainSource } from "@/spatial_stats/domainSource";
import {
    featureRings,
    gateDomainSource,
    polygonGeometryDomain,
    selectionDomainSource,
} from "@/spatial_stats/domainSource";
import {
    defaultDomainSourceRef,
    listDomainSources,
    refKey,
    resolveDomainSourceRef,
} from "@/spatial_stats/domainSourceRef";
import { labelGutter, MIN_CELL, matrixCells, panelLayout } from "@/spatial_stats/layout";
import { cellsAlong, continuePaint, resolvePairs, startPaint, togglePair } from "@/spatial_stats/pairSelection";
import {
    addRAt,
    binGrid,
    binRangeText,
    matrixGrid,
    moveRAt,
    nearestBin,
    type RAt,
    rAtFrom,
    removeRAt,
    shownBins,
    toSelection,
} from "@/spatial_stats/rBins";
import { boundsDomain, imageExtentFromShape } from "@/spatial_stats/regionDomain";
import { regionImageKey, type SpatialDataTransforms, spatialDataRegionFrame } from "@/spatial_stats/spatialDataFrame";
import { tweenValue } from "@/spatial_stats/useTweened";

/** A 400×400 square with a 100×100 hole, in data-column units (pixels). */
const holed: SimpleFeatureCollection = {
    type: "FeatureCollection",
    features: [
        {
            type: "Feature",
            properties: {},
            geometry: {
                type: "Polygon",
                coordinates: [
                    [
                        [0, 0],
                        [400, 0],
                        [400, 400],
                        [0, 400],
                        [0, 0],
                    ],
                    [
                        [150, 150],
                        [250, 150],
                        [250, 250],
                        [150, 250],
                        [150, 150],
                    ],
                ],
            },
        },
    ],
};

/** Anisotropic pixels plus an offset: what a real NGFF scale+translation sequence gives. */
const aniso: AnalysisFrame = frameFromMatrix(new Matrix4().translate([10, -5, 0]).scale([0.5, 0.25, 1]), "µm", "test");

/** Stand-in for sd.js: `images[key].getTransformation(cs)` → `{ toMatrix, output.axes }`. */
function fakeStore(matrix: Matrix4, unit?: string): SpatialDataTransforms {
    return {
        images: {
            morphology_focus: {
                getTransformation: (cs) =>
                    cs === "global"
                        ? {
                              ok: true,
                              value: {
                                  toMatrix: () => matrix,
                                  output: {
                                      name: "global",
                                      axes: [
                                          { name: "x", unit },
                                          { name: "y", unit },
                                      ],
                                  },
                              },
                          }
                        : { ok: false, error: new Error(`no ${cs}`) },
            },
        },
    };
}

const region = {
    spatial: { coordinate_system: "global", file: "sdata_X" },
    viv_image: { file: "sdata_X/images/morphology_focus" },
};

describe("analysis frame", () => {
    test("region image key comes from the converter's viv_image path", () => {
        expect(regionImageKey(region)).toBe("morphology_focus");
        expect(regionImageKey({ ...region, viv_image: { file: "other.ome.tiff" } })).toBeUndefined();
    });

    test("SpatialData image transform → µm, converting the coordinate system's unit", () => {
        const px = new Matrix4().scale([0.2125, 0.2125, 1]);
        const um = spatialDataRegionFrame(fakeStore(px, "micrometer"), region);
        if ("error" in um) throw new Error(um.error);
        expect(um.unit).toBe("µm");
        expect(um.toAnalysis[0]).toBeCloseTo(0.2125);

        const mm = spatialDataRegionFrame(fakeStore(new Matrix4().scale([0.001, 0.002, 1]), "millimeter"), region);
        if ("error" in mm) throw new Error(mm.error);
        expect(mm.toAnalysis[0]).toBeCloseTo(1);
        expect(mm.toAnalysis[5]).toBeCloseTo(2);
        // what the system states, before conversion: images in it that state no unit are in it too
        expect(mm.systemUnit).toBe("millimeter");
        expect(um.systemUnit).toBe("micrometer");
    });

    test("an unstated unit is reported, not assumed to be µm", () => {
        const f = spatialDataRegionFrame(fakeStore(new Matrix4().identity(), "unit"), region);
        if ("error" in f) throw new Error(f.error);
        expect(f.unit).toContain("unstated");
    });

    test("missing coordinate system or image is an error, not a guess", () => {
        const store = fakeStore(new Matrix4().identity(), "micrometer");
        expect(
            spatialDataRegionFrame(store, { ...region, spatial: { ...region.spatial, coordinate_system: "x" } }),
        ).toHaveProperty("error");
        expect(spatialDataRegionFrame({}, region)).toHaveProperty("error");
    });

    test("regions.scale stopgap stays available and labelled", () => {
        expect(regionsScaleFrame({ scale: 2, scale_unit: "µm" }).provenance).toBe("regions.scale");
        expect(regionsScaleFrame(undefined).provenance).toBe("identity");
    });
});

describe("domain sources", () => {
    test("keeps every ring and maps it through the frame", () => {
        expect(featureRings(holed)).toHaveLength(2);
        const d = polygonGeometryDomain(holed, aniso);
        expect(d.bbox).toEqual([10, -5, 210, 95]);
        // Centre is in the hole; a point between the hole and the outer edge is inside.
        expect(domainContains(d, 10 + 200 * 0.5, -5 + 200 * 0.25)).toBe(false);
        expect(domainContains(d, 10 + 50 * 0.5, -5 + 50 * 0.25)).toBe(true);
    });

    test("a lasso that crosses itself is read even–odd", () => {
        const bowtie: SimpleFeatureCollection = {
            type: "FeatureCollection",
            features: [
                {
                    type: "Feature",
                    properties: {},
                    geometry: {
                        type: "Polygon",
                        coordinates: [
                            [
                                [0, 0],
                                [2, 2],
                                [2, 0],
                                [0, 2],
                                [0, 0],
                            ],
                        ],
                    },
                },
            ],
        };
        const d = polygonGeometryDomain(bowtie, identityFrame());
        expect(domainArea(d)).toBeCloseTo(2);
        expect(domainContains(d, 1.5, 1)).toBe(true);
        expect(domainContains(d, 1, 1.5)).toBe(false);
    });

    test("a live selection and a saved gate with the same geometry give the same domain", () => {
        const gate: Gate = {
            id: "g",
            name: "g",
            geometry: holed,
            columns: ["x", "y"],
            createdAt: 0,
            labelPosition: [0, 0],
            region: "r1",
        };
        const sel = selectionDomainSource({ selectionFeatureCollection: holed, param: ["x", "y"], region: "r1" });
        const fromGate = gateDomainSource(gate);
        expect(sel?.columns).toEqual(fromGate.columns);
        expect(sel?.region).toBe("r1");
        expect(sel?.toDomain(aniso)).toEqual(fromGate.toDomain(aniso));
    });

    test("an empty selection is no source", () => {
        expect(
            selectionDomainSource({
                selectionFeatureCollection: { type: "FeatureCollection", features: [] },
                param: ["x", "y"],
            }),
        ).toBeUndefined();
    });
});

describe("cross-PCF on a domain", () => {
    const n = 60_000;
    const x = new Float32Array(n);
    const y = new Float32Array(n);
    const type = new Uint8Array(n);
    const region = new Uint8Array(n);
    let seed = 1;
    const rand = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    for (let i = 0; i < n; i++) {
        x[i] = rand() * 600 - 100; // some cells outside the domain
        y[i] = rand() * 600 - 100;
        type[i] = i % 3;
        region[i] = i % 2;
    }
    const base = {
        x,
        y,
        type: { codes: type, nTypes: 3 },
        region: { codes: region, code: 1 },
    };

    test("cells go through the same frame as the domain, into typed arrays", () => {
        const domain = polygonGeometryDomain(holed, aniso);
        const cells = gatherCells({ ...base, frame: aniso, domain });
        expect(cells.xs).toBeInstanceOf(Float64Array);
        expect(cells.typeId).toBeInstanceOf(Uint16Array);
        // Every gathered cell is the data-frame cell mapped through the frame.
        const inData = polygonGeometryDomain(holed, identityFrame());
        let insideData = 0;
        for (let i = 0; i < n; i++) if (region[i] === 1 && domainContains(inData, x[i], y[i])) insideData++;
        let insideFrame = 0;
        for (let i = 0; i < cells.xs.length; i++) if (domainContains(domain, cells.xs[i], cells.ys[i])) insideFrame++;
        expect(insideFrame).toBe(insideData);
    });

    test("positions are read from whichever array DataStore built (Float32 or Int32)", () => {
        const domain = polygonGeometryDomain(holed, aniso);
        const asInt = gatherCells({ ...base, x: Int32Array.from(x), y: Int32Array.from(y), frame: aniso, domain });
        const asFloat = gatherCells({
            ...base,
            x: Float32Array.from(x, Math.trunc),
            y: Float32Array.from(y, Math.trunc),
            frame: aniso,
            domain,
        });
        expect(asInt.xs.length).toBeGreaterThan(0);
        expect(Array.from(asInt.xs)).toEqual(Array.from(asFloat.xs));
        expect(Array.from(asInt.typeId)).toEqual(Array.from(asFloat.typeId));
    });

    test("uniform random cells give g ≈ 1 inside a holed domain under an anisotropic frame", () => {
        // Anisotropy shrinks y 2× relative to x: the domain and the cells must both see it, or the
        // density is wrong near the hole and g drifts from 1.
        const res = crossPcfInDomain({
            ...base,
            frame: aniso,
            domain: polygonGeometryDomain(holed, aniso),
            rMax: 10,
            nBins: 4,
            edgeCorrected: true,
        });
        const inside = res.counts.reduce((a, b) => a + b, 0);
        expect(inside / (n / 2)).toBeCloseTo((400 ** 2 - 100 ** 2) / 600 ** 2, 1);
        expect(res.candidates - (res.outside ?? 0)).toBe(inside);
        let worst = 0;
        for (const v of res.g) worst = Math.max(worst, Math.abs(v - 1));
        expect(worst).toBeLessThan(0.15);
    });
});

describe("physical unit override", () => {
    test("scales after the store's transform and says so", () => {
        const f = withPhysicalUnit(frameFromMatrix(new Matrix4().translate([100, 0, 0]), "px", "store"), 0.5, "test");
        expect(f.unit).toBe("µm");
        expect(f.provenance).toContain("test");
        expect(f.toAnalysis[0]).toBeCloseTo(0.5);
        expect(f.toAnalysis[12]).toBeCloseTo(50);
    });
});

/** Whole-region stand-in: a fixed square per region, labelled so tests can see which one was used. */
function fakeRegionSource(region?: string): DomainSource {
    const bounds = { minX: 0, minY: 0, maxX: 500, maxY: 500 };
    return {
        label: `whole ${region ?? "extent"}`,
        key: `region:${region ?? ""}`,
        columns: ["x", "y"],
        region,
        toDomain: (f) => boundsDomain(bounds, f),
    };
}
function regionEnv(regions: string[] = ["r1"]) {
    const made = new Map<string, DomainSource>();
    return {
        regions,
        regionSource: (region?: string) => {
            const k = region ?? "";
            if (!made.has(k)) made.set(k, fakeRegionSource(region));
            return made.get(k) ?? fakeRegionSource(region);
        },
    };
}

describe("domain source refs", () => {
    const ds = {};
    const other = {};
    const empty: SimpleFeatureCollection = { type: "FeatureCollection", features: [] };
    const scatter = { id: "s1", title: "Spatial", param: ["x", "y"], region: "r1", selectionFeatureCollection: holed };
    const env = (selection = holed) => ({
        dataStore: ds,
        charts: [
            { dataStore: ds, config: { ...scatter, selectionFeatureCollection: selection } },
            { dataStore: ds, config: { id: "t", param: ["a"] } }, // no selection layer
            { dataStore: other, config: { ...scatter, id: "s2" } }, // other datasource
        ],
        gates: new Map<string, Gate>([
            ["g1", { id: "g1", name: "G", geometry: holed, columns: ["x", "y"], createdAt: 0, labelPosition: [0, 0] }],
        ]),
        ...regionEnv(),
    });

    test("lists selection hosts on the same datastore, its gates and its regions", () => {
        const list = listDomainSources(env());
        expect(list.map((s) => refKey(s.ref))).toEqual(["selection:s1", "gate:g1", "region:r1"]);
        expect(listDomainSources(env(empty))[0].ready).toBe(false);
        expect(listDomainSources({ ...env(), regions: [] }).at(-1)?.label).toBe("Whole extent");
    });

    test("default is a drawn selection, else the whole region", () => {
        expect(defaultDomainSourceRef(env())).toEqual({ kind: "selection", chartId: "s1" });
        expect(defaultDomainSourceRef(env(empty))).toEqual({ kind: "region", region: "r1" });
        expect(defaultDomainSourceRef({ ...env(empty), regions: [] })).toEqual({ kind: "region" });
    });

    test("resolves to the live geometry; nothing drawn or a deleted gate falls back to the whole region", () => {
        expect(resolveDomainSourceRef({ kind: "selection", chartId: "s1" }, env()).region).toBe("r1");
        expect(resolveDomainSourceRef({ kind: "selection", chartId: "s1" }, env(empty)).label).toBe("whole r1");
        expect(resolveDomainSourceRef({ kind: "gate", gateId: "nope" }, env()).label).toBe("whole extent");
        expect(resolveDomainSourceRef({ kind: "gate", gateId: "g1" }, env()).columns).toEqual(["x", "y"]);
        expect(resolveDomainSourceRef({ kind: "region", region: "r1" }, env()).label).toBe("whole r1");
    });
});

test("a resolved source is stable for the same geometry and new for an edit", () => {
    const config = { id: "s", param: ["x", "y"], selectionFeatureCollection: holed };
    const env = { dataStore: {}, charts: [{ dataStore: {}, config }], gates: new Map<string, Gate>(), ...regionEnv() };
    const ref = { kind: "selection", chartId: "s" } as const;
    const a = resolveDomainSourceRef(ref, env);
    expect(resolveDomainSourceRef(ref, env)).toBe(a);
    config.selectionFeatureCollection = { ...holed };
    expect(resolveDomainSourceRef(ref, env)).not.toBe(a);
    const r = resolveDomainSourceRef({ kind: "region", region: "r1" }, env);
    expect(resolveDomainSourceRef({ kind: "region", region: "r1" }, env)).toBe(r);
});

describe("whole-region domain", () => {
    test("image extent from an NGFF shape: x last, y second last", () => {
        expect(imageExtentFromShape([1, 13770, 34155])).toEqual({ minX: 0, minY: 0, maxX: 34155, maxY: 13770 });
        expect(imageExtentFromShape([5])).toBeUndefined();
    });

    test("bounds through an axis-aligned frame stay a rectangle in the analysis frame", () => {
        const d = boundsDomain({ minX: 0, minY: 0, maxX: 400, maxY: 400 }, aniso);
        expect(d.kind).toBe("rect");
        expect(d.bbox).toEqual([10, -5, 210, 95]);
    });

    test("bounds through a rotation become the exact quadrilateral", () => {
        const rot = frameFromMatrix(new Matrix4().rotateZ(Math.PI / 4), "µm", "test");
        const d = boundsDomain({ minX: 0, minY: 0, maxX: 100, maxY: 100 }, rot);
        expect(d.kind).toBe("polygon");
        expect(domainArea(d)).toBeCloseTo(100 * 100, 6);
        expect(domainContains(d, 0, 70)).toBe(true); // inside the rotated square, outside its pre-image
    });

    test("uniform cells give g ≈ 1 with the whole extent as the window", () => {
        const n = 40_000;
        const x = new Float32Array(n);
        const y = new Float32Array(n);
        const type = new Uint8Array(n);
        let seed = 7;
        const rand = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
        for (let i = 0; i < n; i++) {
            x[i] = rand() * 400;
            y[i] = rand() * 400;
            type[i] = i % 2;
        }
        const res = crossPcfInDomain({
            x,
            y,
            type: { codes: type, nTypes: 2 },
            frame: aniso,
            domain: boundsDomain({ minX: 0, minY: 0, maxX: 400, maxY: 400 }, aniso),
            rMax: 10,
            nBins: 4,
            edgeCorrected: true,
        });
        expect(res.counts[0] + res.counts[1]).toBe(n);
        let worst = 0;
        for (const v of res.g) worst = Math.max(worst, Math.abs(v - 1));
        expect(worst).toBeLessThan(0.1);
    });
});

describe("matrix view", () => {
    // K = 3 types, B = 2 bins; type 1 has no cells.
    const res = {
        nTypes: 3,
        nBins: 2,
        counts: [5, 0, 4],
        r: [0.5, 1.5],
        g: Float64Array.from({ length: 18 }, (_, i) => i),
        pairs: new Float64Array(18).fill(1),
    };

    test("keeps present types, at one bin or the r-mean", () => {
        const bin = matrixAt(res, { kind: "bin", k: 1 });
        expect(bin.types).toEqual([0, 2]);
        expect(Array.from(bin.value)).toEqual([1, 5, 13, 17]); // g[a*6 + b*2 + 1]
        expect(Array.from(matrixAt(res, { kind: "mean" }).value)).toEqual([0.5, 4.5, 12.5, 16.5]);
        expect(pairCurve(res, 2, 0)).toEqual([12, 13]);
    });

    test("chosen pairs are labels; ones naming a missing category are skipped but keep their index", () => {
        const labels = ["acinar", "beta", "ductal"];
        const pairs = [
            { a: "ductal", b: "acinar" },
            { a: "gone", b: "acinar" },
            { a: "beta", b: "beta" },
        ];
        expect(resolvePairs(labels, pairs)).toEqual([
            { a: 2, b: 0, index: 0 },
            { a: 1, b: 1, index: 2 },
        ]);
    });

    test("toggling adds A → B, and removes it again; B → A is a different pair", () => {
        const one = togglePair([], "ductal", "acinar");
        expect(one).toEqual([{ a: "ductal", b: "acinar" }]);
        expect(togglePair(one, "acinar", "ductal")).toHaveLength(2);
        expect(togglePair(one, "ductal", "acinar")).toEqual([]);
    });
});

test("scale tween eases out and lands on the target", () => {
    expect(tweenValue(2, 10, 0)).toBe(2);
    expect(tweenValue(2, 10, 1)).toBe(10);
    expect(tweenValue(2, 10, 2)).toBe(10);
    const mid = tweenValue(2, 10, 0.5);
    expect(mid).toBeGreaterThan(6); // ease-out: past halfway at half time
    expect(mid).toBeLessThan(10);
});

describe("brushing pairs", () => {
    const two = [
        { a: "ductal", b: "acinar" },
        { a: "beta", b: "beta" },
    ];
    const p = (a: string, b: string) => ({ a, b });

    test("a plain stroke starts afresh and adds what it passes over", () => {
        let s = startPaint(two, p("beta", "ductal"), false);
        expect(s).toEqual({ pairs: [p("beta", "ductal")], mode: "add" });
        s = { ...s, pairs: continuePaint(s.pairs, p("beta", "acinar"), s.mode) };
        expect(continuePaint(s.pairs, p("beta", "acinar"), s.mode)).toEqual([p("beta", "ductal"), p("beta", "acinar")]);
    });

    test("a modified stroke adds from an unchosen cell and removes from a chosen one", () => {
        const add = startPaint(two, p("x", "y"), true);
        expect(add.mode).toBe("add");
        expect(add.pairs).toHaveLength(3);
        const rem = startPaint(two, p("beta", "beta"), true);
        expect(rem).toEqual({ pairs: [p("ductal", "acinar")], mode: "remove" });
        // the same stroke never adds back
        expect(continuePaint(rem.pairs, p("x", "y"), rem.mode)).toEqual([p("ductal", "acinar")]);
        expect(continuePaint(rem.pairs, p("ductal", "acinar"), rem.mode)).toEqual([]);
    });

    test("cells along a jump are all visited, in order, without the start", () => {
        expect(cellsAlong({ i: 0, j: 0 }, { i: 0, j: 3 })).toEqual([
            { i: 0, j: 1 },
            { i: 0, j: 2 },
            { i: 0, j: 3 },
        ]);
        const diag = cellsAlong({ i: 0, j: 0 }, { i: 2, j: 2 });
        expect(diag.at(-1)).toEqual({ i: 2, j: 2 });
        expect(diag.length).toBeGreaterThanOrEqual(2);
        expect(cellsAlong({ i: 1, j: 1 }, { i: 1, j: 1 })).toEqual([]);
    });
});

describe("curve interaction helpers", () => {
    test("plot x maps to the bin under it, clamped to the axis", () => {
        // 20 bins of 2.5 over a 200 px plot starting at x = 34
        expect(binAtX(34, 34, 200, 50, 2.5, 20)).toBe(0);
        expect(binAtX(34 + 45, 34, 200, 50, 2.5, 20)).toBe(4); // r = 11.25
        expect(binAtX(0, 34, 200, 50, 2.5, 20)).toBe(0);
        expect(binAtX(1000, 34, 200, 50, 2.5, 20)).toBe(19);
    });

    test("mini curve spans the box on the shared scale and clips above it", () => {
        const d = miniCurvePath([0, 1, 4], 20, 10, 2);
        expect(d).toBe("M0.0,10.0L10.0,5.0L20.0,0.0");
    });
});

describe("r bins by width and range", () => {
    test("a bin is named by the range it covers, as the tables name gr20", () => {
        expect(binRangeText(2, 10, "µm")).toBe("20–30 µm");
        expect(binRangeText(1, 2.5, "µm")).toBe("2.5–5 µm");
        expect(binRangeText(0, 1 / 3, "px")).toBe("0–0.333 px");
        // fine bins keep neighbouring edges apart
        expect(binRangeText(1, 0.005, "µm")).toBe("0.005–0.01 µm");
    });

    test("the bins are whole bins of the width set, as many as reach nearest r max", () => {
        expect(binGrid({ r_max: 100, r_bin_width: 10 })).toEqual({ nBins: 10, rMax: 100, width: 10 });
        expect(binGrid({ r_max: 100, r_bin_width: 7 })).toEqual({ nBins: 14, rMax: 98, width: 7 });
        expect(binGrid({ r_max: 103, r_bin_width: 5 })).toEqual({ nBins: 21, rMax: 105, width: 5 });
        expect(binGrid({ r_max: 0.3, r_bin_width: 0.1 })).toEqual({ nBins: 3, rMax: 0.3, width: 0.1 });
        // past the limit, the width gives way and r max stays
        expect(binGrid({ r_max: 100, r_bin_width: 0.01 })).toEqual({ nBins: 200, rMax: 100, width: 0.5 });
    });

    /** The range each configured r shows in, for a config's bins. */
    type RangeConfig = { r_max: number; r_bin_width: number; r_at: RAt[] };
    const shownRanges = (c: RangeConfig) => {
        const { width, nBins } = binGrid(c);
        return shownBins(c.r_at, width, nBins).bins.map((b) => (b === "mean" ? b : binRangeText(b, width, "µm")));
    };

    test("stepping the bin width moves no r and no r max, however many steps", () => {
        const c: RangeConfig = { r_max: 100, r_bin_width: 5, r_at: [22.5] };
        const seen: string[] = [];
        for (const w of [6, 7, 8, 9, 10, 11, 10, 9, 8, 7, 6, 5]) {
            c.r_bin_width = w;
            seen.push(...shownRanges(c).slice(0, 1));
        }
        expect(seen.slice(0, 5)).toEqual(["18–24 µm", "21–28 µm", "16–24 µm", "18–27 µm", "20–30 µm"]);
        expect(seen.at(-1)).toBe("20–25 µm");
        expect(binGrid(c).rMax).toBe(100);
    });

    test("stepping r max moves no r", () => {
        const c: RangeConfig = { r_max: 100, r_bin_width: 5, r_at: [22.5] };
        for (let r = 101; r <= 200; r++) {
            c.r_max = r;
            expect(shownRanges(c)).toEqual(["20–25 µm"]);
        }
        expect(binGrid(c)).toEqual({ nBins: 40, rMax: 200, width: 5 });
    });

    test("saved bin indices become the distances they stood for", () => {
        // 20–30 of 10 µm bins is stored at 25: still 20–30 at 10 µm, the lower half at 5 µm
        expect(rAtFrom({ r_bins: [2, "mean"] }, 10)).toEqual([25, "mean"]);
        expect(rAtFrom({ r_bin: 4 }, 5)).toEqual([22.5]);
        expect(rAtFrom({}, 5)).toEqual(["mean"]);
        expect(rAtFrom({ r_at: [12], r_bins: [3] }, 5)).toEqual([12]);
        expect(shownRanges({ r_max: 100, r_bin_width: 10, r_at: [25] })).toEqual(["20–30 µm"]);
        expect(shownRanges({ r_max: 100, r_bin_width: 5, r_at: [25] })).toEqual(["20–25 µm"]);
    });
});

describe("several r's", () => {
    test("editing keeps one matrix at least and no two r's in a bin", () => {
        const at10 = (r: RAt[]) => shownBins(r, 10, 10);
        expect(addRAt([25], at10([25]), 2, 10)).toEqual([25]);
        expect(addRAt([25], at10([25]), 7, 10)).toEqual([25, 75]);
        expect(removeRAt([25], at10([25]), 0)).toEqual([25]);
        expect(removeRAt([25, 75, "mean"], at10([25, 75, "mean"]), 1)).toEqual([25, "mean"]);
        expect(moveRAt([25, 75], at10([25, 75]), 1, 9, 10)).toEqual([25, 95]);
        expect(moveRAt([25, 75], at10([25, 75]), 1, 2, 10)).toEqual([25, 75]); // never onto another r's bin
    });

    test("r's sharing a bin after a widening show, move and remove as one; the rest keep their distance", () => {
        const r: RAt[] = [22.5, 27.5, "mean"]; // 20–25 and 25–30 at 5 µm
        const at10 = shownBins(r, 10, 10);
        expect(at10).toEqual({ bins: [2, "mean"], entries: [[0, 1], [2]] });
        expect(removeRAt(r, at10, 0)).toEqual(["mean"]);
        expect(moveRAt(r, at10, 0, 5, 10)).toEqual([55, "mean"]);
        // left alone, both come back apart at 5 µm
        expect(shownBins(r, 5, 20).bins).toEqual([4, 5, "mean"]);
    });

    test("the nearest band is the one a plain drag moves; the mean has no band", () => {
        expect(nearestBin([2, 12, "mean"], 9)).toBe(1);
        expect(nearestBin(["mean"], 3)).toBe(-1);
        expect(toSelection(30, 20)).toEqual({ kind: "bin", k: 19 });
    });

    test("matrices tile to the largest square that fits", () => {
        expect(matrixGrid(1, 400, 300)).toEqual({ cols: 1, rows: 1, side: 300 });
        expect(matrixGrid(2, 800, 300)).toEqual({ cols: 2, rows: 1, side: 300 });
        expect(matrixGrid(2, 300, 800)).toEqual({ cols: 1, rows: 2, side: 300 });
        expect(matrixGrid(4, 600, 600).side).toBe(300);
    });
});

describe("panel layout", () => {
    test("label gutter follows the longest category name, within bounds", () => {
        expect(labelGutter(2)).toBe(24);
        expect(labelGutter(14)).toBeGreaterThan(labelGutter(4));
        expect(labelGutter(200)).toBe(130);
    });

    test("matrices share one label gutter and get equal cells, as large as fit", () => {
        // 2 matrices of 19 types in 800 × 420 with a 24 px gutter: side by side wins
        const g = matrixCells(2, 19, 800, 420, 24);
        expect(g.cols).toBe(2);
        expect(g.cell * 19 * 2 + 24 + g.gap).toBeLessThanOrEqual(800);
        expect(g.cell * 19 + 24 + g.strip).toBeLessThanOrEqual(420);
    });

    test("one matrix sits beside full-height curves; several tile in a row under a wide curve strip", () => {
        const one = panelLayout(1600, 900, 1, 19, 24);
        expect(one.stacked).toBe(false);
        expect(one.curves).toEqual({ width: 760, height: 900 });
        const three = panelLayout(1900, 950, 3, 19, 24);
        expect(three.stacked).toBe(true);
        expect(three.grid).toMatchObject({ cols: 3, rows: 1 });
        expect(three.grid.cell).toBeGreaterThanOrEqual(26);
    });

    test("the arrangement chosen is the one with the larger cells", () => {
        for (const [w, h, m] of [
            [1900, 950, 3],
            [1200, 900, 2],
            [900, 1400, 2],
        ]) {
            const l = panelLayout(w, h, m, 19, 24);
            // the arrangement not chosen, as panelLayout sizes it
            const sideW = Math.round(Math.min(640, Math.max(280, w * 0.38)));
            const stackH = Math.round(Math.min(420, Math.max(180, h * 0.38)));
            const other = l.stacked
                ? matrixCells(m, 19, w - sideW - 10, h, 24)
                : matrixCells(m, 19, w, h - stackH - 10, 24);
            expect(l.grid.cell).toBeGreaterThanOrEqual(other.cell);
        }
        expect(panelLayout(500, 900, 2, 19, 24).stacked).toBe(true);
    });
});

test("a small chart keeps matrix cells at a usable minimum (and scrolls) rather than vanishing", () => {
    expect(panelLayout(292, 213, 3, 19, 24).grid.cell).toBe(MIN_CELL);
});
