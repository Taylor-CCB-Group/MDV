/**
 * PROTOTYPE (analyses across regions) — throwaway. Three ways to meet one analysis that spans every
 * sample, each computed only when pulled, switchable via `?samples=A|B|C` and the floating bar:
 *   A "Samples as var": pick samples in the samples table; a features × picked-samples matrix pulls them.
 *   B "Long table": the paper's table, fixed rows (sample × feature), filtered by picks; on-screen rows pull.
 *   C "Spatial first": the sample a spatial chart shows is pulled; an across-samples summary fills in.
 * The footer shows the pull state of every sample (who pulls it, its status) and the params.
 */
import { runInAction } from "mobx";
import { observer } from "mobx-react-lite";
import { useEffect, useMemo, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { findCells, type SampleResult, type SampleStatus, SamplesAnalysis } from "./model";

export const VARIANTS = ["A", "B", "C"] as const;
export type Variant = (typeof VARIANTS)[number];
const NAMES: Record<Variant, string> = { A: "Samples as var", B: "Long table (paper)", C: "Spatial first" };

type Measure = "rho" | "p" | "n";

function setUrlVariant(v: Variant) {
    const url = new URL(window.location.href);
    url.searchParams.set("samples", v);
    window.history.replaceState(window.history.state, "", url);
}

function Switcher({ variant, onVariant }: { variant: Variant; onVariant(v: Variant): void }) {
    const step = (d: number) =>
        onVariant(VARIANTS[(VARIANTS.indexOf(variant) + d + VARIANTS.length) % VARIANTS.length]);
    useEffect(() => {
        const onKey = (e: KeyboardEvent) => {
            const t = e.target as HTMLElement | null;
            if (t?.closest("input, textarea, select, [contenteditable]")) return;
            if (!e.altKey) return; // Alt+←/→, so charts keep their arrow keys
            if (e.key === "ArrowLeft") step(-1);
            if (e.key === "ArrowRight") step(1);
        };
        window.addEventListener("keydown", onKey);
        return () => window.removeEventListener("keydown", onKey);
    });
    return (
        <div className="sa-switcher" role="toolbar" aria-label="Prototype variant">
            <button type="button" aria-label="Previous variant" onClick={() => step(-1)}>
                ‹
            </button>
            <span>
                PROTOTYPE · {variant} ({NAMES[variant]}) · Alt+←/→
            </span>
            <button type="button" aria-label="Next variant" onClick={() => step(1)}>
                ›
            </button>
        </div>
    );
}

const fmt = (m: Measure, v: number) =>
    Number.isNaN(v) ? "NaN" : m === "rho" ? v.toFixed(2) : m === "p" ? v.toFixed(3) : String(v);

/** Diverging blue–white–red for ρ, sequential for p (small = dark). */
function cellColour(m: Measure, v: number) {
    if (Number.isNaN(v)) return "transparent";
    if (m === "rho") {
        const t = Math.max(-1, Math.min(1, v));
        const a = Math.abs(t);
        return t >= 0 ? `rgba(200,40,40,${a})` : `rgba(40,80,200,${a})`;
    }
    if (m === "p") return `rgba(120,60,160,${Math.max(0, 1 - v * 10)})`;
    return "transparent";
}

const Badge = ({ s }: { s: SampleStatus | undefined }) => (
    <span className={`sa-badge sa-${(s ?? "").replace(/ /g, "-")}`}>{s}</span>
);

const Missing = observer(function Missing({ a, sample }: { a: SamplesAnalysis; sample: string }) {
    const s = a.status.get(sample);
    return <span className="sa-missing">{s === "computing" ? "computing…" : s === "queued" ? "queued" : "—"}</span>;
});

const AskBanner = observer(function AskBanner({ a }: { a: SamplesAnalysis }) {
    const ask = a.pendingAsk;
    if (!ask) return null;
    const uncached = ask.samples.filter((s) => !a.result(s)).length;
    const est = ((uncached * a.simulatedMs) / 1000).toFixed(0);
    return (
        <div className="sa-ask">
            <b>{ask.by}</b> would compute {uncached} samples (about {est} s; more than {a.askAbove} asks first).
            <button type="button" onClick={() => a.confirmAsk()}>
                Compute all {uncached}
            </button>
            <button type="button" onClick={() => a.dismissAsk()}>
                Not now
            </button>
        </div>
    );
});

type Picks = [string[], (next: string[] | ((prev: string[]) => string[])) => void, string | undefined];

/**
 * The picked samples: a region selector chart's `selected_regions` when the view has one (read and
 * written, so the samples table and the selector are one pick), else this panel's own.
 */
function usePicks(cm: ChartManager): Picks {
    const [own, setOwn] = useState<string[]>([]);
    const [selector, setSelector] = useState<{ title: string; config: any } | undefined>();
    const [, tick] = useState(0);
    useEffect(() => {
        const read = () => {
            const found = Object.values<any>(cm.charts).find((c) => c?.chart?.config?.region_selector);
            const next = found ? { title: found.chart.config.title, config: found.chart.config } : undefined;
            setSelector((prev) => (prev?.config === next?.config ? prev : next));
            tick((t) => t + 1);
        };
        read();
        const t = setInterval(read, 400);
        return () => clearInterval(t);
    }, [cm]);
    if (!selector) return [own, setOwn, undefined];
    const picks: string[] = [...(selector.config.selected_regions ?? [])];
    const set = (next: string[] | ((prev: string[]) => string[])) => {
        const value = typeof next === "function" ? next(picks) : next;
        runInAction(() => {
            selector.config.selected_regions = value;
        });
        tick((t) => t + 1);
    };
    return [picks, set, selector.title];
}

/** A: samples table on the left (the host datasource), matrix features × picked samples on the right. */
const VariantA = observer(function VariantA({ a, cm }: { a: SamplesAnalysis; cm: ChartManager }) {
    const [picked, setPicked, source] = usePicks(cm);
    const [measure, setMeasure] = useState<Measure>("rho");
    useEffect(() => {
        a.pull("matrix (A)", picked);
    }, [a, picked]);
    useEffect(() => () => a.release("matrix (A)"), [a]);
    const toggle = (k: string) => setPicked((p) => (p.includes(k) ? p.filter((x) => x !== k) : [...p, k]));
    return (
        <div className="sa-variant sa-a">
            <div className="sa-samples">
                <div className="sa-h">
                    Samples table{" "}
                    <small>
                        (host datasource: one row per sample
                        {source ? `; picks are the region selector "${source}"'s` : "; no region selector in this view"}
                        )
                    </small>
                </div>
                <div className="sa-actions">
                    <button type="button" onClick={() => setPicked(a.samples.map((s) => s.key))}>
                        Pick all
                    </button>
                    <button type="button" onClick={() => setPicked([])}>
                        Clear
                    </button>
                </div>
                <table>
                    <thead>
                        <tr>
                            <th />
                            <th>sample</th>
                            <th>cells</th>
                            <th>patches</th>
                            <th>status</th>
                        </tr>
                    </thead>
                    <tbody>
                        {a.samples.map((s) => (
                            <tr
                                key={s.key}
                                className={picked.includes(s.key) ? "sa-picked" : ""}
                                onClick={() => toggle(s.key)}
                            >
                                <td>
                                    <input type="checkbox" readOnly checked={picked.includes(s.key)} />
                                </td>
                                <td title={s.key}>{s.label}</td>
                                <td>{s.cells.toLocaleString()}</td>
                                <td>{a.result(s.key)?.patches ?? ""}</td>
                                <td>
                                    <Badge s={a.status.get(s.key)} />
                                </td>
                            </tr>
                        ))}
                    </tbody>
                </table>
            </div>
            <div className="sa-matrix">
                <div className="sa-h">
                    Screen: features × picked samples{" "}
                    <small>(rows-as-columns: columns {measure}|&lt;sample&gt;, loading one pulls that sample)</small>
                </div>
                <div className="sa-actions">
                    subgroup:{" "}
                    {(["rho", "p", "n"] as Measure[]).map((m) => (
                        <label key={m}>
                            <input type="radio" checked={measure === m} onChange={() => setMeasure(m)} /> {m}
                        </label>
                    ))}
                </div>
                {picked.length === 0 ? (
                    <div className="sa-empty">
                        Pick samples on the left: each picked sample becomes a column and is computed.
                    </div>
                ) : (
                    <table className="sa-heat">
                        <thead>
                            <tr>
                                <th>feature</th>
                                {picked.map((k) => (
                                    <th key={k} title={k}>
                                        {a.samples.find((s) => s.key === k)?.label}
                                    </th>
                                ))}
                            </tr>
                        </thead>
                        <tbody>
                            {a.features.map((f, fi) => (
                                <tr key={f}>
                                    <td>{f === a.params.anchor ? `${f} (anchor)` : f}</td>
                                    {picked.map((k) => {
                                        const r = a.result(k);
                                        const v = r?.[measure][fi];
                                        return (
                                            <td
                                                key={k}
                                                style={{
                                                    background: v === undefined ? undefined : cellColour(measure, v),
                                                }}
                                            >
                                                {v === undefined ? <Missing a={a} sample={k} /> : fmt(measure, v)}
                                            </td>
                                        );
                                    })}
                                </tr>
                            ))}
                        </tbody>
                    </table>
                )}
            </div>
        </div>
    );
});

/** B: the paper's long table. Rows fixed at samples × features; picks filter rows, never rebuild them. */
const VariantB = observer(function VariantB({ a, cm }: { a: SamplesAnalysis; cm: ChartManager }) {
    const [picked, setPicked, source] = usePicks(cm);
    const [sort, setSort] = useState<"abs" | "sample">("abs");
    const visibleSamples = picked.length ? picked : a.samples.map((s) => s.key);
    const visibleKey = visibleSamples.join("\0");
    // biome-ignore lint/correctness/useExhaustiveDependencies: keyed by the joined list
    useEffect(() => {
        a.pull("long table (B)", visibleSamples);
    }, [a, visibleKey]);
    useEffect(() => () => a.release("long table (B)"), [a]);
    const rows = useMemo(() => {
        const out: { sample: string; label: string; fi: number; r: SampleResult | undefined }[] = [];
        for (const s of a.samples)
            for (let fi = 0; fi < a.features.length; fi++)
                if (a.features[fi] !== a.params.anchor)
                    out.push({ sample: s.key, label: s.label, fi, r: a.result(s.key) });
        return out;
        // biome-ignore lint/correctness/useExhaustiveDependencies: recomputed as results land
    }, [a.samples, a.features, a.cache.size, a.paramsKey]);
    const shown = rows.filter((r) => visibleSamples.includes(r.sample));
    const absRho = (r: (typeof shown)[number]) => (r.r ? Math.abs(r.r.rho[r.fi]) || 0 : -1);
    if (sort === "abs") shown.sort((x, y) => absRho(y) - absRho(x));
    else shown.sort((x, y) => x.label.localeCompare(y.label) || x.fi - y.fi);
    const toggle = (k: string) => setPicked((p) => (p.includes(k) ? p.filter((x) => x !== k) : [...p, k]));
    return (
        <div className="sa-variant sa-b">
            <div className="sa-h">
                anchor_screen{" "}
                <small>
                    (derived table: {rows.length} rows fixed = {a.samples.length} samples × {a.features.length - 1}{" "}
                    features (anchor left out); {shown.length} pass the filter)
                </small>
            </div>
            <div className="sa-actions sa-chips">
                {source ? (
                    <span>
                        filtered by the region selector <b>{source}</b>: {picked.length || "none"} picked
                        {picked.length === 0 ? " (every sample shown)" : ""}
                    </span>
                ) : (
                    <>
                        filter by sample (picks in the samples table):
                        {a.samples.map((s) => (
                            <button
                                key={s.key}
                                type="button"
                                className={picked.includes(s.key) ? "sa-chip-on" : ""}
                                onClick={() => toggle(s.key)}
                                title={s.key}
                            >
                                {s.label} <Badge s={a.status.get(s.key)} />
                            </button>
                        ))}
                    </>
                )}
                <button type="button" onClick={() => setPicked([])}>
                    all
                </button>
                · sort:
                <select value={sort} onChange={(e) => setSort(e.target.value as "abs" | "sample")}>
                    <option value="abs">|ρ| (computed first)</option>
                    <option value="sample">sample</option>
                </select>
            </div>
            <div className="sa-scroll">
                <table className="sa-long">
                    <thead>
                        <tr>
                            <th>sample</th>
                            <th>feature</th>
                            <th>ρ</th>
                            <th>p</th>
                            <th>n patches</th>
                        </tr>
                    </thead>
                    <tbody>
                        {shown.map(({ sample, label, fi, r }) => (
                            <tr key={`${sample}|${fi}`}>
                                <td title={sample}>{label}</td>
                                <td>{a.features[fi]}</td>
                                {(["rho", "p", "n"] as Measure[]).map((m) => (
                                    <td key={m} style={{ background: r ? cellColour(m, r[m][fi]) : undefined }}>
                                        {r ? fmt(m, r[m][fi]) : <Missing a={a} sample={sample} />}
                                    </td>
                                ))}
                            </tr>
                        ))}
                    </tbody>
                </table>
            </div>
        </div>
    );
});

/** The region each spatial chart shows, read from live chart configs (view state, not the graph). */
function useChartRegions(cm: ChartManager): { id: string; title: string; region: string }[] {
    const [regions, setRegions] = useState<{ id: string; title: string; region: string }[]>([]);
    useEffect(() => {
        const read = () => {
            const out: { id: string; title: string; region: string }[] = [];
            for (const [id, c] of Object.entries<any>(cm.charts)) {
                const region = c?.chart?.config?.region;
                if (typeof region === "string") out.push({ id, title: c.chart.config.title || id, region });
            }
            setRegions((prev) => (JSON.stringify(prev) === JSON.stringify(out) ? prev : out));
        };
        read();
        const t = setInterval(read, 500);
        return () => clearInterval(t);
    }, [cm]);
    return regions;
}

/** C: spatial charts pull the sample they show; an across-samples summary fills in as samples land. */
const VariantC = observer(function VariantC({ a, cm }: { a: SamplesAnalysis; cm: ChartManager }) {
    const charts = useChartRegions(cm);
    const [summaryAll, setSummaryAll] = useState(false);
    const shownKey = charts.map((c) => `${c.id}=${c.region}`).join("\0");
    // biome-ignore lint/correctness/useExhaustiveDependencies: keyed by the joined list
    useEffect(() => {
        for (const c of charts) a.pull(`spatial chart ${c.title}`, [c.region]);
        return () => {
            for (const c of charts) a.release(`spatial chart ${c.title}`);
        };
    }, [a, shownKey]);
    useEffect(() => {
        if (summaryAll)
            a.pull(
                "summary (C)",
                a.samples.map((s) => s.key),
            );
        else a.release("summary (C)");
    }, [a, summaryAll]);
    useEffect(() => () => a.release("summary (C)"), [a]);
    const done = a.samples.filter((s) => a.result(s.key));
    const median = (v: number[]) => {
        const s = v.filter((x) => !Number.isNaN(x)).sort((x, y) => x - y);
        return s.length ? s[Math.floor((s.length - 1) / 2)] : Number.NaN;
    };
    return (
        <div className="sa-variant sa-c">
            <div className="sa-col">
                <div className="sa-h">
                    Shown in spatial charts{" "}
                    <small>(change a chart's region: its sample is pulled; the node doesn't follow the chart)</small>
                </div>
                {charts.length === 0 && <div className="sa-empty">No spatial chart in this view.</div>}
                {charts.map((c) => {
                    const r = a.result(c.region);
                    const label = a.samples.find((s) => s.key === c.region)?.label ?? c.region;
                    const top = r
                        ? a.features
                              .map((f, fi) => ({ f, rho: r.rho[fi], p: r.p[fi] }))
                              .filter((x) => x.f !== a.params.anchor)
                              .sort((x, y) => Math.abs(y.rho) - Math.abs(x.rho))
                        : [];
                    return (
                        <div key={c.id} className="sa-card">
                            <div>
                                <b>{c.title}</b> shows <b>{label}</b> <Badge s={a.status.get(c.region)} />
                                {r && <small> · {r.patches} patches</small>}
                            </div>
                            {top.map((x) => (
                                <div key={x.f} className="sa-bar">
                                    <span>{x.f}</span>
                                    <span className="sa-bar-track">
                                        <span
                                            className="sa-bar-fill"
                                            style={{
                                                width: `${Math.abs(x.rho) * 50}%`,
                                                marginLeft: x.rho >= 0 ? "50%" : `${50 - Math.abs(x.rho) * 50}%`,
                                                background: x.rho >= 0 ? "#c33" : "#36c",
                                            }}
                                        />
                                    </span>
                                    <span>
                                        {x.rho.toFixed(2)} {x.p < 0.05 ? "*" : ""}
                                    </span>
                                </div>
                            ))}
                        </div>
                    );
                })}
            </div>
            <div className="sa-col">
                <div className="sa-h">
                    Across samples{" "}
                    <small>
                        (a gathering view: {done.length} of {a.samples.length} samples in)
                    </small>
                </div>
                <div className="sa-actions">
                    <label>
                        <input type="checkbox" checked={summaryAll} onChange={(e) => setSummaryAll(e.target.checked)} />{" "}
                        include every sample (pulls the rest)
                    </label>
                </div>
                <table className="sa-long">
                    <thead>
                        <tr>
                            <th>feature</th>
                            <th>median ρ</th>
                            <th>p &lt; 0.05</th>
                            <th>samples</th>
                        </tr>
                    </thead>
                    <tbody>
                        {a.features.map((f, fi) => {
                            const rhos = done.map((s) => a.result(s.key)!.rho[fi]);
                            const sig = done.filter((s) => a.result(s.key)!.p[fi] < 0.05).length;
                            const m = median(rhos);
                            return (
                                <tr key={f} className={done.length < a.samples.length ? "sa-partial" : ""}>
                                    <td>{f === a.params.anchor ? `${f} (anchor)` : f}</td>
                                    <td style={{ background: cellColour("rho", m) }}>
                                        {done.length ? m.toFixed(2) : "—"}
                                    </td>
                                    <td>{done.length ? `${sig} / ${done.length}` : "—"}</td>
                                    <td>
                                        {done.length} / {a.samples.length}
                                    </td>
                                </tr>
                            );
                        })}
                    </tbody>
                </table>
            </div>
        </div>
    );
});

/** Every sample's pull state, the params, and the log: the state the variants share. */
const Footer = observer(function Footer({ a }: { a: SamplesAnalysis }) {
    return (
        <div className="sa-footer">
            <div className="sa-state">
                {a.samples.map((s) => {
                    const by = [...(a.pulledBy.get(s.key) ?? [])];
                    return (
                        <div key={s.key} className="sa-state-row" title={a.errors.get(s.key) ?? s.key}>
                            <span className="sa-state-label">{s.label}</span> <Badge s={a.status.get(s.key)} />
                            <small>{by.length ? ` ← ${by.join(", ")}` : ""}</small>
                        </div>
                    );
                })}
            </div>
            <div className="sa-params">
                <label>
                    patch
                    <select value={a.params.size} onChange={(e) => a.setParams({ size: Number(e.target.value) })}>
                        {[150, 300, 600].map((v) => (
                            <option key={v} value={v}>
                                {v} µm
                            </option>
                        ))}
                    </select>
                </label>
                <label>
                    anchor
                    <select value={a.params.anchor} onChange={(e) => a.setParams({ anchor: e.target.value })}>
                        {a.features.map((f) => (
                            <option key={f}>{f}</option>
                        ))}
                    </select>
                </label>
                <label>
                    ask above
                    <input
                        type="number"
                        min={0}
                        value={a.askAbove}
                        onChange={(e) => (a.askAbove = Number(e.target.value))}
                        style={{ width: 40 }}
                    />
                </label>
                <label>
                    simulated ms/sample
                    <input
                        type="number"
                        min={0}
                        step={100}
                        value={a.simulatedMs}
                        onChange={(e) => (a.simulatedMs = Number(e.target.value))}
                        style={{ width: 60 }}
                    />
                </label>
                <small>cached: {a.cache.size}</small>
            </div>
            <div className="sa-log">
                {a.log.slice(0, 6).map((l) => (
                    <div key={l}>{l}</div>
                ))}
            </div>
        </div>
    );
});

const SamplesPanel = observer(function SamplesPanel({ cm, initial }: { cm: ChartManager; initial: Variant }) {
    const [variant, setVariant] = useState<Variant>(initial);
    const [open, setOpen] = useState(true);
    const analysis = useMemo(() => {
        const cells = findCells(cm);
        return cells ? new SamplesAnalysis(cm, cells) : undefined;
    }, [cm]);
    const onVariant = (v: Variant) => {
        setVariant(v);
        setUrlVariant(v);
    };
    return (
        <div className={`sa-root${open ? " sa-open" : ""}`}>
            <div className="sa-panel">
                <div className="sa-title">
                    <b>Patch screen across samples</b>{" "}
                    <small>
                        PROTOTYPE · per sample: {analysis?.params.size} µm patches over {analysis?.cells.name}, mean of
                        each gene, Spearman ρ vs the anchor with a within-sample permutation p · simulated zonal cost
                    </small>
                    <button type="button" className="sa-close" onClick={() => setOpen((o) => !o)}>
                        {open ? "▾ hide" : "▴ show"}
                    </button>
                </div>
                {open && (
                    <>
                        {!analysis && (
                            <div className="sa-empty">No datasource with several spatial regions in this project.</div>
                        )}
                        {analysis?.loadError && <div className="sa-empty">Failed: {analysis.loadError}</div>}
                        {analysis && !analysis.ready && !analysis.loadError && (
                            <div className="sa-empty">Loading positions and genes…</div>
                        )}
                        {analysis?.ready && (
                            <>
                                <AskBanner a={analysis} />
                                {variant === "A" && <VariantA a={analysis} cm={cm} />}
                                {variant === "B" && <VariantB a={analysis} cm={cm} />}
                                {variant === "C" && <VariantC a={analysis} cm={cm} />}
                                <Footer a={analysis} />
                            </>
                        )}
                    </>
                )}
            </div>
            {!import.meta.env.PROD && <Switcher variant={variant} onVariant={onVariant} />}
        </div>
    );
});

export default SamplesPanel;
