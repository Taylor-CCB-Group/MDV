import { Button, Typography } from "@mui/material";
import type { ElementIssue, SpatialData, StoreIssue } from "@spatialdata/core";
import { observer } from "mobx-react-lite";
import { useEffect, useState, useSyncExternalStore } from "react";

import type { ValidationFinding } from "@/lib/ValidationFindingsStore";
import { elementIssueId, issuesByElement, projectSpatialStores } from "@/react/spatialdata/data_quality";
import { describeElementIssue, remediesFor } from "@/react/spatialdata/entry_status";
import { sharedSpatialDataReader } from "@/react/spatialdata/spatial_data_reader";
import { useChartManager } from "../hooks";

/*
 * Settings › Data quality: what is wrong with the project's data, for a researcher checking their
 * own project. The dialog (`DebugJsonDialogComponent`) arranges these parts, with the chart config
 * findings, into that section.
 *
 * `DatasourceFindings` lists each datasource with the validation findings recorded against it
 * (`ValidationFindingsStore`): its datasources.json entry failing the schema, and problems found
 * when its columns' data arrive, such as category codes with no labels.
 *
 * `SpatialStoresQuality` lists how each of the project's SpatialData stores is written, as sd.js
 * judges it (`SpatialData.assessIssues`), and what to do about it. The one place these are listed
 * in full: the layer dialog notes them on a collapsed line at most (`data_quality.ts`).
 *
 * Stores are read through the page's shared reader. One a chart has already opened is listed
 * at once; any other waits for "Check", so opening Settings never starts reading a remote store.
 *
 * Each issue carries its `Remedy` as data. Fixing a store from here (asking the server to
 * rewrite it with spatialdata-js-util) would act on that; for now the remedy is described.
 */

/** The project's SpatialData stores, each with its issues. */
export const SpatialStoresQuality = observer(function SpatialStoresQuality() {
    const { dataSources } = useChartManager();
    const stores = projectSpatialStores(dataSources ?? []);
    return (
        <div className="grid gap-3 pb-2">
            {stores.map((store) => (
                <StoreQuality key={store.url} url={store.url} dataSources={store.dataSources} />
            ))}
        </div>
    );
});

/** Whether the project has any SpatialData store, for showing their part of the section at all. */
export function useHasSpatialStores(): boolean {
    const { dataSources } = useChartManager();
    return projectSpatialStores(dataSources ?? []).length > 0;
}

/**
 * One section per datasource, with the issues recorded against it; a datasource that has
 * findings but was not loaded (one written by a newer MDV) is listed too.
 */
export const DatasourceFindings = observer(function DatasourceFindings() {
    const { dataSources, validationFindings } = useChartManager();
    const findings = validationFindings?.snapshot.datasources ?? {};
    const names = (dataSources ?? []).map((ds) => ds.name);
    for (const name of Object.keys(findings)) {
        if (!names.includes(name)) names.push(name);
    }
    if (names.length === 0) {
        return (
            <Typography variant="body2" color="text.secondary">
                This project has no datasources.
            </Typography>
        );
    }
    return (
        <div className="grid gap-3 pb-2">
            {names.map((name) => (
                <DatasourceQuality key={name} name={name} findings={findings[name] ?? []} />
            ))}
        </div>
    );
});

function DatasourceQuality({ name, findings }: { name: string; findings: readonly ValidationFinding[] }) {
    const rows = datasourceIssueRows(findings);
    return (
        <section className="grid gap-1" aria-label={`Datasource ${name}`}>
            <Typography variant="subtitle2">{name}</Typography>
            {rows.length === 0 ? (
                <Typography variant="body2" color="text.secondary">
                    No issues found.
                </Typography>
            ) : (
                <ul className="grid gap-2">
                    {rows.map((row) => (
                        <li key={row.key} className="grid gap-0.5">
                            <Typography variant="body2">{row.message}</Typography>
                            {row.path && (
                                <Typography variant="caption" color="text.secondary">
                                    {row.path}
                                </Typography>
                            )}
                        </li>
                    ))}
                </ul>
            )}
        </section>
    );
}

type DatasourceIssueRow = { key: string; message: string; path: string };

/**
 * One row per issue of each finding. A schema issue's path names a column by its index in
 * datasources.json; the finding's config is used to name it by its field instead.
 */
export function datasourceIssueRows(findings: readonly ValidationFinding[]): DatasourceIssueRow[] {
    const rows: DatasourceIssueRow[] = [];
    const seen = new Set<string>();
    for (const finding of findings) {
        for (const issue of finding.latest?.issues ?? []) {
            const path = describeIssuePath(issue.path, finding.latest?.rawConfig);
            const key = `${issue.code ?? ""}|${path}|${issue.message}`;
            if (seen.has(key)) continue;
            seen.add(key);
            rows.push({ key, message: issue.message, path });
        }
    }
    return rows;
}

function describeIssuePath(path: string, rawConfig: unknown): string {
    return path.replace(/^columns\.(\d+)(?=\.|$)/, (whole, index: string) => {
        const field = columnFieldAt(rawConfig, Number(index));
        return field === undefined ? whole : `columns.${field}`;
    });
}

function columnFieldAt(rawConfig: unknown, index: number): string | undefined {
    if (!rawConfig || typeof rawConfig !== "object" || !("columns" in rawConfig)) return undefined;
    const { columns } = rawConfig;
    if (!Array.isArray(columns)) return undefined;
    const column: unknown = columns[index];
    if (!column || typeof column !== "object" || !("field" in column)) return undefined;
    return typeof column.field === "string" ? column.field : undefined;
}

function storeName(url: string): string {
    const parts = url.replace(/\/+$/, "").split("/");
    return parts.at(-1) || url;
}

function useStoreRead(url: string) {
    const reader = sharedSpatialDataReader();
    return useSyncExternalStore(reader.subscribe, () => reader.peek(url)?.state);
}

/**
 * `assessIssues()` for a store once it is read, and a retry for when that fails: the store
 * read stays as it is, only the assessment runs again.
 */
function useStoreIssues(spatialData: SpatialData | null) {
    const [attempt, setAttempt] = useState(0);
    const [result, setResult] = useState<{ spatialData: SpatialData; attempt: number; issues: StoreIssue[] | Error }>();
    useEffect(() => {
        if (!spatialData) return;
        let cancelled = false;
        spatialData.assessIssues().then(
            (issues) => {
                if (!cancelled) setResult({ spatialData, attempt, issues: [...issues] });
            },
            (error) => {
                if (!cancelled)
                    setResult({
                        spatialData,
                        attempt,
                        issues: error instanceof Error ? error : new Error(String(error)),
                    });
            },
        );
        return () => {
            cancelled = true;
        };
    }, [spatialData, attempt]);
    const current = result && result.spatialData === spatialData && result.attempt === attempt;
    return { issues: current ? result.issues : undefined, retry: () => setAttempt((n) => n + 1) };
}

function StoreQuality({ url, dataSources }: { url: string; dataSources: string[] }) {
    const state = useStoreRead(url);
    const { issues, retry: retryCheck } = useStoreIssues(state?.spatialData ?? null);
    const reader = sharedSpatialDataReader();
    return (
        <section className="grid gap-1">
            <div className="flex items-baseline gap-2">
                <Typography variant="subtitle2" title={url}>
                    {storeName(url)}
                </Typography>
                <Typography variant="caption" color="text.secondary">
                    {dataSources.join(", ")}
                </Typography>
            </div>
            {!state ? (
                <div className="flex items-center gap-2">
                    <Typography variant="body2" color="text.secondary">
                        Not opened by any chart yet.
                    </Typography>
                    <Button size="small" variant="outlined" onClick={() => reader.open(url)}>
                        Check
                    </Button>
                </div>
            ) : state.error ? (
                <div className="flex items-center gap-2">
                    <Typography variant="body2" color="error">
                        Could not read the store: {state.error.message}
                    </Typography>
                    <Button size="small" variant="outlined" onClick={() => reader.retry()}>
                        Retry
                    </Button>
                </div>
            ) : state.loading || issues === undefined ? (
                <Typography variant="body2" color="text.secondary">
                    Checking…
                </Typography>
            ) : issues instanceof Error ? (
                <div className="flex items-center gap-2">
                    <Typography variant="body2" color="error">
                        Could not check the store: {issues.message}
                    </Typography>
                    <Button size="small" variant="outlined" onClick={retryCheck}>
                        Retry
                    </Button>
                </div>
            ) : issues.length === 0 ? (
                <Typography variant="body2" color="text.secondary">
                    No issues found.
                </Typography>
            ) : (
                <StoreIssueList issues={issues} />
            )}
        </section>
    );
}

type IssueRow = { id: string; label: string; issue: ElementIssue; paths: string[] };

/**
 * One row per layout issue of an element, and one per coordinate system that has no length
 * unit, naming the elements it affects: that issue is about the coordinate system, and every
 * element with a transform to it reports it.
 */
function issueRows(issues: readonly StoreIssue[]): IssueRow[] {
    const rows: IssueRow[] = [];
    const unitRows = new Map<string, IssueRow>();
    for (const [path, elementIssues] of issuesByElement(issues)) {
        for (const issue of elementIssues) {
            const id = elementIssueId(issue);
            if (issue.kind === "no-length-unit") {
                const row = unitRows.get(id);
                if (row) row.paths.push(path);
                else {
                    const created = {
                        id,
                        label: "Length unit",
                        issue,
                        paths: [path],
                    };
                    unitRows.set(id, created);
                    rows.push(created);
                }
                continue;
            }
            rows.push({ id, label: path, issue, paths: [path] });
        }
    }
    return rows;
}

function StoreIssueList({ issues }: { issues: StoreIssue[] }) {
    return (
        <ul className="grid gap-2">
            {issueRows(issues).map((row) => {
                const grouped = row.paths.length > 1 || row.label !== row.paths[0];
                return (
                    <li key={`${row.label}:${row.id}`} className="grid gap-0.5">
                        <Typography variant="body2">
                            <span className="font-medium">{row.label}</span>: {describeElementIssue(row.issue)}
                        </Typography>
                        {grouped && (
                            <Typography variant="caption" color="text.secondary">
                                {row.paths.join(", ")}
                            </Typography>
                        )}
                        <Typography variant="caption" color="text.secondary">
                            {remediesFor([row.issue]).join(" ")}
                        </Typography>
                    </li>
                );
            })}
        </ul>
    );
}
