import { WorkflowIcon } from "lucide-react";
import { useDeferredValue, useMemo } from "react";
import { ErrorBoundary } from "react-error-boundary";
import { ShowInGraphButton } from "@/computed/ui/ShowInGraphButton";
import { chartIcon } from "@/react/chartCard/chartIcon";
import type { ChartSummary } from "@/react/chartCard/types";
import type { InspectorRuntime } from "./types";

/** The selected chart's settings, and below them its other panels, such as its layers. */
export default function ChartTab({ chart, runtime }: { chart?: ChartSummary; runtime: InspectorRuntime }) {
    // building a chart's settings can be slow, and a chart is selected as it starts to be dragged
    const shown = useDeferredValue(chart);
    // both are asked for again with each new summary, not only a new id: a chart still being built
    // when it was selected has none until then, and one can be replaced under the same id. Without
    // the memo, React Compiler would keep the settings for as long as the id is the same
    const settings = useMemo(() => (shown ? runtime.settingsPanel(shown.id) : null), [runtime, shown]);
    const panels = useMemo(() => (shown ? runtime.chartPanels(shown.id) : []), [runtime, shown]);
    if (!shown) return <p className="workspace-inspector-note">Select a chart to change its settings here.</p>;
    const Icon = chartIcon(shown.type);
    return (
        <>
            <div className="workspace-inspector-chart">
                <Icon aria-hidden="true" />
                <strong title={shown.title}>{shown.title}</strong>
                <span className="workspace-card-ds">{shown.dataSource}</span>
                <ShowInGraphButton
                    computed={runtime.computed}
                    dataSource={shown.dataSource}
                    className="workspace-inspector-graph"
                >
                    <WorkflowIcon aria-hidden="true" />
                </ShowInGraphButton>
            </div>
            <ErrorBoundary
                key={shown.id}
                fallback={<p className="workspace-inspector-note">This chart’s settings could not be shown.</p>}
            >
                {settings}
            </ErrorBoundary>
            {panels.map(({ id, label, content }) => (
                <section key={`${shown.id}:${id}`} className="workspace-inspector-section" aria-label={label}>
                    <h3 className="workspace-inspector-section-head">{label}</h3>
                    <ErrorBoundary
                        fallback={<p className="workspace-inspector-note">This panel could not be shown.</p>}
                    >
                        {content}
                    </ErrorBoundary>
                </section>
            ))}
        </>
    );
}
