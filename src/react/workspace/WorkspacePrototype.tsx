/**
 * PROTOTYPE — the first vertical workspace slice: one in-memory session, one grid, real charts.
 * It intentionally excludes persistence, inspector, add/delete and final application chrome.
 */
import { useCallback, useEffect, useState, useSyncExternalStore } from "react";
import InHouseMode from "@/react/prototypes/layoutLab/InHouseMode";
import type { Measurement } from "@/react/prototypes/layoutLab/labShared";
import type { LegacyChartAdapter } from "./LegacyChartAdapter";
import WorkspaceChartHost from "./WorkspaceChartHost";
import { WorkspaceSession } from "./WorkspaceSession";
import "@/react/prototypes/layoutLab/layoutLab.css";
import "./workspacePrototype.css";

export default function WorkspacePrototype({ adapter }: { adapter: LegacyChartAdapter }) {
    const [session] = useState(() => new WorkspaceSession(adapter.snapshot()));
    const snapshot = useSyncExternalStore(session.subscribe, session.getSnapshot);
    const [measurement, setMeasurement] = useState<Measurement>();
    const [copied, setCopied] = useState(false);

    useEffect(
        () =>
            adapter.subscribe((event) => {
                if (event === "view-ready") session.replaceView(adapter.snapshot());
            }),
        [adapter, session],
    );

    const renderChart = useCallback(
        (chartId: string) => <WorkspaceChartHost adapter={adapter} chartId={chartId} />,
        [adapter],
    );

    return (
        <div className="lab-root workspace-prototype" data-workspace-generation={snapshot.generation}>
            <div className="lab-strip workspace-prototype-bar" role="toolbar" aria-label="Workspace preview">
                <span className="workspace-prototype-mark">Workspace preview</span>
                <span className="lab-strip-title">{snapshot.viewId}</span>
                <span className="lab-chip">{snapshot.charts.length} charts</span>
                {[...new Set(snapshot.charts.map((chart) => chart.dataSource))].map((name) => (
                    <span className="lab-chip" key={name}>
                        {name}
                    </span>
                ))}
                <span className="lab-spacer" />
                {measurement && (
                    <span className="lab-results">
                        {measurement.avgFps} fps · worst {measurement.worstFrameMs} ms · {measurement.setSizeCalls}{" "}
                        redraws
                    </span>
                )}
                <button
                    type="button"
                    className="lab-act"
                    onClick={() => {
                        void navigator.clipboard?.writeText(JSON.stringify(session.copyableState(), null, 2));
                        setCopied(true);
                        window.setTimeout(() => setCopied(false), 1200);
                    }}
                >
                    {copied ? "Copied" : "Copy workspace JSON"}
                    {snapshot.dirty && <span className="lab-dirty"> •</span>}
                </button>
            </div>
            <div className="lab-stage">
                <div className="lab-frame">
                    <InHouseMode
                        key={`${snapshot.viewId}-${snapshot.generation}`}
                        charts={snapshot.charts.map((chart) => ({
                            id: chart.id,
                            title: chart.title,
                            dsName: chart.dataSource,
                        }))}
                        layout={snapshot.layout}
                        onLayoutChange={(layout) => session.setLayout(layout)}
                        onMeasured={setMeasurement}
                        renderChart={renderChart}
                    />
                </div>
            </div>
        </div>
    );
}
