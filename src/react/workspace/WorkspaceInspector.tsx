/** PROTOTYPE — the docked inspector: the selected chart's settings, the view's charts, and its data sources. */
import { Tab, Tabs } from "@mui/material";
import { EyeIcon, EyeOffIcon, LockIcon, LockOpenIcon, XIcon } from "lucide-react";
import { useDeferredValue, useId, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import type { LegacyChartAdapter, LegacyChartSummary, LegacyDataSourceSummary } from "./LegacyChartAdapter";
import { chartIcon } from "./WorkspaceCardHeader";
import { inReadingOrder, type WorkspaceSnapshot } from "./WorkspaceSession";

export type InspectorTab = "chart" | "charts" | "data";
const TABS: readonly { id: InspectorTab; label: string }[] = [
    { id: "chart", label: "Chart" },
    { id: "charts", label: "Charts" },
    { id: "data", label: "Data" },
];
const isTab = (value: unknown): value is InspectorTab => TABS.some(({ id }) => id === value);
/** A data source can have thousands of columns; a search narrows the rest. */
const MAX_COLUMNS_SHOWN = 100;

function ChartTab({ chart, adapter }: { chart?: LegacyChartSummary; adapter: LegacyChartAdapter }) {
    // building a chart's settings can be slow, and a chart is selected as it starts to be dragged
    const shown = useDeferredValue(chart);
    if (!shown) return <p className="workspace-inspector-note">Select a chart to change its settings here.</p>;
    const Icon = chartIcon(shown.type);
    return (
        <>
            <div className="workspace-inspector-chart">
                <Icon aria-hidden="true" />
                <strong title={shown.title}>{shown.title}</strong>
                <span className="workspace-card-ds">{shown.dataSource}</span>
            </div>
            <ErrorBoundary
                key={shown.id}
                fallback={<p className="workspace-inspector-note">This chart’s settings could not be shown.</p>}
            >
                {adapter.settingsPanel(shown.id)}
            </ErrorBoundary>
        </>
    );
}

type ChartsTabProps = {
    snapshot: WorkspaceSnapshot;
    onPick: (chartId: string) => void;
    onToggleHidden: (chartId: string) => void;
    onToggleLock: (chartId: string) => void;
};

function ChartsTab({ snapshot, onPick, onToggleHidden, onToggleLock }: ChartsTabProps) {
    const { layout, hiddenCharts, lockedChartIds, selectedChartIds } = snapshot;
    const charts = [
        ...inReadingOrder(snapshot.charts, layout),
        ...snapshot.charts.filter(({ id }) => hiddenCharts.has(id)),
    ];
    return (
        <>
            <ul className="workspace-chart-list">
                {charts.map(({ id, title, type, dataSource, filtering }) => {
                    const Icon = chartIcon(type);
                    const hidden = hiddenCharts.has(id);
                    const locked = lockedChartIds.has(id);
                    const selected = selectedChartIds.includes(id);
                    return (
                        <li key={id} className={`${selected ? "is-selected" : ""}${hidden ? " is-hidden" : ""}`}>
                            <button
                                type="button"
                                aria-label={`${hidden ? "Show" : "Hide"} ${title}`}
                                title={hidden ? "Show" : "Hide"}
                                onClick={() => onToggleHidden(id)}
                            >
                                {hidden ? <EyeOffIcon aria-hidden="true" /> : <EyeIcon aria-hidden="true" />}
                            </button>
                            <button
                                type="button"
                                className="workspace-chart-row"
                                aria-current={selected || undefined}
                                title={hidden ? `${title} (hidden)` : title}
                                onClick={() => onPick(id)}
                            >
                                <Icon aria-hidden="true" />
                                <span className="workspace-chart-name">{title}</span>
                                {/* a hidden chart goes on filtering, so it has to say so */}
                                {filtering && <span className="workspace-chart-filtering">Filtering</span>}
                                <span className="workspace-card-ds">{dataSource}</span>
                            </button>
                            <button
                                type="button"
                                disabled={hidden}
                                aria-label={`Lock position of ${title}`}
                                aria-pressed={locked}
                                title={locked ? "Unlock position" : "Lock position"}
                                onClick={() => onToggleLock(id)}
                            >
                                {locked ? <LockIcon aria-hidden="true" /> : <LockOpenIcon aria-hidden="true" />}
                            </button>
                        </li>
                    );
                })}
            </ul>
            <p className="workspace-inspector-note">
                {charts.length
                    ? "In reading order. A hidden chart keeps its place and any filter it has."
                    : "No charts in this view yet."}
            </p>
        </>
    );
}

function DataSourceCard({
    source,
    charts,
    adapter,
}: {
    source: LegacyDataSourceSummary;
    charts: readonly LegacyChartSummary[];
    adapter: LegacyChartAdapter;
}) {
    const [open, setOpen] = useState(false);
    const [search, setSearch] = useState("");
    const { name, label, filtered, total, columnCount } = source;
    const own = charts.filter(({ dataSource }) => dataSource === name);
    const query = search.trim().toLowerCase();
    const matches = open ? adapter.columns(name).filter((column) => column.name.toLowerCase().includes(query)) : [];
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
                    onClick={() => adapter.resetFilters(name)}
                >
                    Reset filters
                </button>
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

type Props = ChartsTabProps & {
    adapter: LegacyChartAdapter;
    tab: InspectorTab;
    onTab: (tab: InspectorTab) => void;
    onClose: () => void;
};

export default function WorkspaceInspector({ adapter, tab, onTab, onClose, ...chartsTab }: Props) {
    const id = useId();
    const { snapshot } = chartsTab;
    const loading = snapshot.status === "loading";
    const selected = snapshot.charts.find((chart) => chart.id === snapshot.selectedChartIds[0]);
    return (
        <aside className="workspace-inspector" aria-label="Inspector">
            <div className="workspace-inspector-head">
                <Tabs
                    value={tab}
                    onChange={(_, value: unknown) => {
                        if (isTab(value)) onTab(value);
                    }}
                    aria-label="Inspector"
                    variant="fullWidth"
                    sx={{ flex: 1, minHeight: 38 }}
                >
                    {TABS.map(({ id: value, label }) => (
                        <Tab
                            key={value}
                            value={value}
                            label={label}
                            id={`${id}-${value}`}
                            aria-controls={tab === value ? `${id}-panel` : undefined}
                            sx={{ minHeight: 38, minWidth: 0, padding: "0 8px", textTransform: "none" }}
                        />
                    ))}
                </Tabs>
                <button type="button" aria-label="Close inspector" title="Close inspector" onClick={onClose}>
                    <XIcon aria-hidden="true" />
                </button>
            </div>
            <div
                className="workspace-inspector-body"
                role="tabpanel"
                id={`${id}-panel`}
                aria-labelledby={`${id}-${tab}`}
                key={tab}
            >
                {loading && <p className="workspace-inspector-note">Loading view…</p>}
                {!loading && tab === "chart" && <ChartTab chart={selected} adapter={adapter} />}
                {!loading && tab === "charts" && <ChartsTab {...chartsTab} />}
                {!loading &&
                    tab === "data" &&
                    snapshot.dataSources.map((source) => (
                        <DataSourceCard key={source.name} source={source} charts={snapshot.charts} adapter={adapter} />
                    ))}
            </div>
        </aside>
    );
}
