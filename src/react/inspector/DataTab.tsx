import { useState } from "react";
import { ShowInGraphButton } from "@/computed/ui/ShowInGraphButton";
import type { ChartSummary } from "@/react/chartCard/types";
import type { DataSourceSummary, InspectorRuntime } from "./types";

/** A data source can have thousands of columns; a search narrows the rest. */
const MAX_COLUMNS_SHOWN = 100;

function DataSourceCard({
    source,
    charts,
    runtime,
}: {
    source: DataSourceSummary;
    charts: readonly ChartSummary[];
    runtime: InspectorRuntime;
}) {
    const [open, setOpen] = useState(false);
    const [search, setSearch] = useState("");
    const { name, label, filtered, total, columnCount } = source;
    const own = charts.filter(({ dataSource }) => dataSource === name);
    const query = search.trim().toLowerCase();
    const matches = open ? runtime.columns(name).filter((column) => column.name.toLowerCase().includes(query)) : [];
    return (
        <section className="workspace-data-card">
            <h4 title={label}>{label}</h4>
            <p>
                {filtered.toLocaleString()} of {total.toLocaleString()} rows
            </p>
            <span className="workspace-data-bar">
                <i style={{ width: `${total ? (100 * filtered) / total : 0}%` }} />
            </span>
            <p>
                {own.length} chart{own.length === 1 ? "" : "s"} in this view ·{" "}
                {own.filter(({ filtering }) => filtering).length} filtering
            </p>
            <div className="workspace-data-actions">
                <button type="button" aria-expanded={open} onClick={() => setOpen(!open)}>
                    {open ? "Hide" : "Show"} {columnCount.toLocaleString()} column{columnCount === 1 ? "" : "s"}
                </button>
                <button
                    type="button"
                    aria-label={`Reset filters on ${label}`}
                    onClick={() => runtime.resetFilters(name)}
                >
                    Reset filters
                </button>
                <ShowInGraphButton computed={runtime.computed} dataSource={name} label={label}>
                    Show in graph
                </ShowInGraphButton>
            </div>
            {open && (
                <>
                    <input
                        type="search"
                        aria-label={`Search columns of ${label}`}
                        placeholder="Search columns"
                        value={search}
                        onChange={(e) => setSearch(e.target.value)}
                    />
                    <ul className="workspace-column-list">
                        {matches.slice(0, MAX_COLUMNS_SHOWN).map((column) => (
                            <li key={column.field}>
                                <span className="workspace-column-name" title={column.name}>
                                    {column.name}
                                </span>
                                <small>{column.datatype}</small>
                            </li>
                        ))}
                    </ul>
                    {matches.length > MAX_COLUMNS_SHOWN && (
                        <p>
                            Showing {MAX_COLUMNS_SHOWN} of {matches.length.toLocaleString()}. Search to find others.
                        </p>
                    )}
                    {matches.length === 0 && <p>No columns match.</p>}
                </>
            )}
        </section>
    );
}

/**
 * A derived data source the computed graph defines that nothing has computed yet: it has no rows
 * until it is computed, here or by a view that uses it.
 */
function UncomputedDataSourceCard({ source, runtime }: { source: DataSourceSummary; runtime: InspectorRuntime }) {
    const [state, setState] = useState<{ status: "idle" | "computing" } | { status: "failed"; error: string }>({
        status: "idle",
    });
    const { name, label, columnCount } = source;
    const compute = () => {
        setState({ status: "computing" });
        // once computed it is listed with its rows, and this card is replaced
        runtime.computeDataSource(name).catch((e: unknown) => {
            setState({ status: "failed", error: e instanceof Error ? e.message : String(e) });
        });
    };
    return (
        <section className="workspace-data-card is-uncomputed">
            <h4 title={label}>{label}</h4>
            <p>
                Not computed yet · {columnCount.toLocaleString()} column{columnCount === 1 ? "" : "s"}
            </p>
            {state.status === "failed" && <p role="alert">Couldn't compute it: {state.error}</p>}
            <div className="workspace-data-actions">
                <button type="button" disabled={state.status === "computing"} onClick={compute}>
                    {state.status === "computing" ? "Computing…" : "Compute"}
                </button>
                <ShowInGraphButton computed={runtime.computed} dataSource={name} label={label}>
                    Show in graph
                </ShowInGraphButton>
            </div>
        </section>
    );
}

/** Each data source: rows left by the filters, its charts, and its columns. */
export default function DataTab({
    dataSources,
    charts,
    runtime,
}: {
    dataSources: readonly DataSourceSummary[];
    charts: readonly ChartSummary[];
    runtime: InspectorRuntime;
}) {
    return dataSources.map((source) =>
        source.computed ? (
            <DataSourceCard key={source.name} source={source} charts={charts} runtime={runtime} />
        ) : (
            <UncomputedDataSourceCard key={source.name} source={source} runtime={runtime} />
        ),
    );
}
