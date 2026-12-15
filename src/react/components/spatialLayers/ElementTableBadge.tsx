import FunctionsIcon from "@mui/icons-material/Functions";
import TableChartOutlinedIcon from "@mui/icons-material/TableChartOutlined";
import { Typography } from "@mui/material";
import type { RenderStackSpatialElementType } from "@spatialdata/layers";
import { observer } from "mobx-react-lite";
import { outputTable } from "@/computed/computedSpec";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import type DataStore from "@/datastore/DataStore";
import { useChartManager, useDataSources } from "@/react/hooks";
import { useChartSpatialData, useChartSpatialDataName } from "@/react/spatialdata/shared_spatial_data";
import {
    type DataSourceAssociationCandidate,
    resolveAssociatedElementTable,
} from "@/react/spatialdata/table_association";

/** Which table annotates an element, as the layer list and add menu show it. */
export type ElementTableSummary =
    | { status: "none" }
    | { status: "ambiguous"; detail: string }
    | { status: "resolved"; tableName: string; dataSourceName: string }
    /** A computed element's table: a derived datasource its node makes, with its rows so far. */
    | {
          status: "computed";
          tableName: string;
          nodeId: string;
          rows: number | undefined;
          /** For a node partitioned by sample: how many samples its table holds so far. */
          samples?: number;
          state: "computing" | "ready" | "error";
          error?: string;
      };

/** The table a computed element's node makes, as the layer list shows it. Read from an observer. */
export function computedTableSummary(
    computed: ProjectComputed | undefined,
    dsIndex: Record<string, { dataStore: DataStore } | undefined>,
    nodeId: string,
): ElementTableSummary | null {
    const spec = computed?.runtime.spec(nodeId);
    const table = spec && outputTable(spec);
    if (!computed || !table) return null;
    const rows = dsIndex[table.name]?.dataStore.size;
    if (spec.partition) {
        // computed sample by sample, as charts show them: the table is the samples so far
        const binding = computed.binding(table.name);
        const running = computed.runtime.sampleRuns(nodeId).some(([, r]) => r.status === "running");
        return {
            status: "computed",
            tableName: table.name,
            nodeId,
            rows,
            samples: binding?.samplesApplied,
            state: binding?.status === "error" ? "error" : running || !binding ? "computing" : "ready",
            error: binding?.error,
        };
    }
    const run = computed.runtime.run(nodeId);
    const state = run?.error ? "error" : run?.status === "done" ? "ready" : "computing";
    return {
        status: "computed",
        tableName: table.name,
        nodeId,
        rows,
        state,
        error: run?.error,
    };
}

type AssociationSource = Parameters<typeof resolveAssociatedElementTable>[0]["spatialData"];

/**
 * Whether a table annotates the element, by the same association the layer panels use
 * (`resolveAssociatedElementTable`), without loading the element: it reads the store's
 * metadata and the datasources' provenance only, so it is cheap enough for every row.
 *
 * Only shapes and labels: they are the layers MDV colours by a column and gives tooltip
 * fields. A table on a points or image element is not used by their panels, so it is not
 * advertised: those get `null`, as does any element while the store is being read.
 */
export function summarizeElementTable<TDataStore>(
    spatialData: AssociationSource,
    dataSources: readonly DataSourceAssociationCandidate<TDataStore>[],
    elementType: RenderStackSpatialElementType,
    elementKey: string,
    spatialDataName?: string,
): ElementTableSummary | null {
    if (elementType !== "shapes" && elementType !== "labels") return null;
    if (!spatialData) return null;
    const table = resolveAssociatedElementTable({ spatialData, elementType, elementKey, dataSources, spatialDataName });
    switch (table.status) {
        case "none":
            return { status: "none" };
        case "ambiguous":
            return {
                status: "ambiguous",
                detail: table.dataSourceNames
                    ? `table '${table.tableNames[0]}' matches several datasources (${table.dataSourceNames.join(", ")})`
                    : `several tables annotate it (${table.tableNames.join(", ")})`,
            };
        case "resolved":
            return { status: "resolved", tableName: table.tableName, dataSourceName: table.dataSourceName };
    }
}

/** {@link summarizeElementTable} for the chart's store and the project's datasources. */
export function useElementTableSummary() {
    const { spatialData } = useChartSpatialData();
    const dataSources = useDataSources();
    const spatialDataName = useChartSpatialDataName();
    return (elementType: RenderStackSpatialElementType, elementKey: string) =>
        summarizeElementTable(spatialData ?? undefined, dataSources, elementType, elementKey, spatialDataName);
}

/** What a summary means, for a tooltip. */
export function elementTableDescription(summary: ElementTableSummary): string {
    switch (summary.status) {
        case "none":
            return "No table annotates this element: it cannot be coloured by a column, and tooltips show the feature id only.";
        case "ambiguous":
            return `Ambiguous table: ${summary.detail}, so there are no columns to colour by or show.`;
        case "resolved":
            return `Annotated by datasource '${summary.dataSourceName}' (table '${summary.tableName}'): colour by its columns and show them in tooltips.`;
        case "computed": {
            const samples = summary.samples === undefined ? "" : ` over ${summary.samples.toLocaleString()} samples`;
            const rows = summary.rows === undefined ? "" : `, ${summary.rows.toLocaleString()} rows${samples}`;
            const state =
                summary.state === "computing"
                    ? " Computing…"
                    : summary.state === "error"
                      ? ` Failed: ${summary.error}`
                      : " Recomputed when its parameters change.";
            return `Annotated by the computed table '${summary.tableName}' (made by node '${summary.nodeId}'${rows}): colour by its columns, or chart it like any datasource.${state}`;
        }
    }
}

/** A table icon for an annotated element (amber when the association is ambiguous); nothing otherwise. */
export function ElementTableIcon({ summary }: { summary: ElementTableSummary }) {
    if (summary.status === "none") return null;
    const description = elementTableDescription(summary);
    if (summary.status === "computed") {
        // a computed table: the table icon with a function mark, dimmed while it computes
        return (
            <span
                className="flex shrink-0 items-center gap-0.5"
                title={description}
                role="img"
                aria-label={description}
                style={{ opacity: summary.state === "computing" ? 0.5 : 1 }}
            >
                <TableChartOutlinedIcon
                    fontSize="small"
                    color={summary.state === "error" ? "error" : "info"}
                    sx={{ fontSize: 16 }}
                />
                <FunctionsIcon color={summary.state === "error" ? "error" : "info"} sx={{ fontSize: 12 }} />
            </span>
        );
    }
    return (
        <span className="flex shrink-0" title={description} role="img" aria-label={description}>
            <TableChartOutlinedIcon
                fontSize="small"
                color={summary.status === "ambiguous" ? "warning" : "action"}
                sx={{ fontSize: 16 }}
            />
        </span>
    );
}

/**
 * The head of a computed layer's details: the table its node makes, how many rows it has, and
 * whether it is computing, as a line a user can read at a glance.
 */
export const ComputedTableSummary = observer(function ComputedTableSummary({ nodeId }: { nodeId: string }) {
    const cm = useChartManager();
    const summary = computedTableSummary(cm.computed, cm.dsIndex, nodeId);
    if (summary?.status !== "computed") return null;
    return (
        <div
            className="flex items-center gap-2 rounded border px-2 py-1"
            style={{ borderColor: "var(--mui-palette-info-main, #0288d1)" }}
        >
            <ElementTableIcon summary={summary} />
            <Typography variant="body2" sx={{ minWidth: 0 }}>
                Computed table <b>{summary.tableName}</b>
                {summary.rows !== undefined && ` · ${summary.rows.toLocaleString()} rows`}
                {summary.samples !== undefined && ` over ${summary.samples.toLocaleString()} samples so far`}
                {summary.state === "computing" && " · computing…"}
            </Typography>
            {summary.state === "error" && (
                <Typography variant="caption" color="error" sx={{ minWidth: 0 }}>
                    {summary.error}
                </Typography>
            )}
        </div>
    );
});

/** The add menu's note on an element: the annotating datasource, "ambiguous table", or "no table". */
export function ElementTableMenuHint({ summary }: { summary: ElementTableSummary }) {
    return (
        <span className="ml-auto pl-4 flex items-center gap-1" title={elementTableDescription(summary)}>
            <ElementTableIcon summary={summary} />
            <Typography
                variant="caption"
                color={summary.status === "ambiguous" ? "warning.main" : "text.secondary"}
                sx={{ fontStyle: summary.status === "none" ? "italic" : undefined }}
            >
                {summary.status === "resolved"
                    ? summary.dataSourceName
                    : summary.status === "ambiguous"
                      ? "ambiguous table"
                      : "no table"}
            </Typography>
        </span>
    );
}
