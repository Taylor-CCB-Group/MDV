/** PROTOTYPE — the docked inspector: the selected chart's settings, the view's charts, and its data sources. */
import { Tab, Tabs } from "@mui/material";
import { XIcon } from "lucide-react";
import { useId } from "react";
import ChartsTab, { type ChartsTabProps } from "./ChartsTab";
import ChartTab from "./ChartTab";
import DataTab from "./DataTab";
import type { InspectorRuntime } from "./types";
import "./inspector.css";

export type InspectorTab = "chart" | "charts" | "data";
const TABS: readonly { id: InspectorTab; label: string }[] = [
    { id: "chart", label: "Chart" },
    { id: "charts", label: "Charts" },
    { id: "data", label: "Data" },
];
const isTab = (value: unknown): value is InspectorTab => TABS.some(({ id }) => id === value);

type Props = ChartsTabProps & {
    runtime: InspectorRuntime;
    tab: InspectorTab;
    onTab: (tab: InspectorTab) => void;
    onClose: () => void;
};

export default function Inspector({ runtime, tab, onTab, onClose, ...chartsTab }: Props) {
    const id = useId();
    const { state } = chartsTab;
    const loading = state.status === "loading";
    const selected = state.charts.find((chart) => chart.id === state.selectedChartIds[0]);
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
                {!loading && tab === "chart" && <ChartTab chart={selected} runtime={runtime} />}
                {!loading && tab === "charts" && <ChartsTab {...chartsTab} />}
                {!loading && tab === "data" && (
                    <DataTab dataSources={state.dataSources} charts={state.charts} runtime={runtime} />
                )}
            </div>
        </aside>
    );
}
