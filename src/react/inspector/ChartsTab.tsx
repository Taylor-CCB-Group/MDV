import { EyeIcon, EyeOffIcon, LockIcon, LockOpenIcon } from "lucide-react";
import { chartIcon } from "@/react/chartCard/chartIcon";
import { inReadingOrder } from "@/react/layout/engine";
import type { InspectorState } from "./types";

export type ChartsTabProps = {
    state: InspectorState;
    onPick: (chartId: string) => void;
    onToggleHidden: (chartId: string) => void;
    /** left out where charts cannot be locked in place, as in a tiling */
    onToggleLock?: (chartId: string) => void;
};

/** The view's charts in reading order, or in their layout's own order, then the hidden ones. */
export default function ChartsTab({ state, onPick, onToggleHidden, onToggleLock }: ChartsTabProps) {
    const { layout, hiddenCharts, lockedChartIds, selectedChartIds, order } = state;
    const shown = order
        ? [
              ...order.flatMap((id) => state.charts.find((chart) => chart.id === id) ?? []),
              ...state.charts.filter(({ id }) => !order.includes(id) && !hiddenCharts.has(id)),
          ]
        : inReadingOrder(state.charts, layout);
    const charts = [...shown, ...state.charts.filter(({ id }) => hiddenCharts.has(id))];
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
                            {onToggleLock && (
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
                            )}
                        </li>
                    );
                })}
            </ul>
            <p className="workspace-inspector-note">
                {charts.length
                    ? `In ${order ? "tile" : "reading"} order. A hidden chart keeps its place and any filter it has.`
                    : "No charts in this view yet."}
            </p>
        </>
    );
}
