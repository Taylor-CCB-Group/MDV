import { useState } from "react";
import { ShowInGraphButton } from "@/computed/ui/ShowInGraphButton";
import type { ChartSummary } from "@/react/chartCard/types";
import type { DataSourceSummary, InspectorRuntime } from "./types";

/** A data source can have thousands of columns; a search narrows the rest. */
const MAX_COLUMNS_SHOWN = 100;

/** Computing a derived data source from the Data tab: whether it is running, and why it last failed. */
function useCompute(name: string, runtime: InspectorRuntime) {
    const [state, setState] = useState<{ computing: boolean; error?: string }>({ computing: false });
    const compute = () => {
        setState({ computing: true });
        runtime.computeDataSource(name).then(
            () => setState({ computing: false }),
            (e: unknown) => setState({ computing: false, error: e instanceof Error ? e.message : String(e) }),
        );
    };
    return { ...state, compute };
}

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
    const { name, label, filtered, total, columnCount, error } = source;
    // its writers' failure is the source's own, so a retry that fails again shows it there too
    const { computing, compute } = useCompute(name, runtime);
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
            {error && <p role="alert">Some columns are missing: {error}</p>}
            <div className="workspace-data-actions">
                {error && (
                    <button type="button" disabled={computing} onClick={compute}>
                        {computing ? "Computing…" : "Compute again"}
                    </button>
                )}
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
 * until it is computed, here or by a view that uses it. One computed per sample is computed only
 * for the samples views show, so it is not offered here.
 */
function UncomputedDataSourceCard({ source, runtime }: { source: DataSourceSummary; runtime: InspectorRuntime }) {
    const { name, label, columnCount, perSample } = source;
    // once computed it is listed with its rows, and this card is replaced
    const { computing, error, compute } = useCompute(name, runtime);
    return (
        <section className="workspace-data-card is-uncomputed">
            <h4 title={label}>{label}</h4>
            <p>
                {perSample ? "Computed per sample, as views show them" : "Not computed yet"} ·{" "}
                {columnCount.toLocaleString()} column{columnCount === 1 ? "" : "s"}
            </p>
            {error && <p role="alert">Couldn't compute it: {error}</p>}
            <div className="workspace-data-actions">
                {!perSample && (
                    <button type="button" disabled={computing} onClick={compute}>
                        {computing ? "Computing…" : "Compute"}
                    </button>
                )}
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
