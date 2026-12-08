import { ChevronDownIcon, ChevronRightIcon } from "lucide-react";
import { type ReactNode, useDeferredValue, useEffect, useId, useMemo, useRef, useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import { chartIcon } from "@/react/chartCard/chartIcon";
import type { ChartSummary } from "@/react/chartCard/types";
import type { InspectorRuntime } from "./types";

/** A chart asked to show one of its panels; `seq` tells one request from the next for the same panel. */
export type PanelRequest = { chartId: string; panel: string; seq: number };

const SETTINGS = "settings";

/** The selected chart's settings, and below them its other panels, such as its layers. */
export default function ChartTab({
    chart,
    runtime,
    request,
}: {
    chart?: ChartSummary;
    runtime: InspectorRuntime;
    request?: PanelRequest;
}) {
    // building a chart's settings can be slow, and a chart is selected as it starts to be dragged
    const shown = useDeferredValue(chart);
    const shownId = shown?.id;
    const panels = useMemo(() => (shownId ? runtime.chartPanels(shownId) : []), [runtime, shownId]);
    const [closed, setClosed] = useState<ReadonlySet<string>>(() => new Set());
    const sections = useRef(new Map<string, HTMLElement>());

    useEffect(() => {
        if (!request || request.chartId !== shownId) return;
        setClosed((current) => {
            if (!current.has(request.panel)) return current;
            const next = new Set(current);
            next.delete(request.panel);
            return next;
        });
        sections.current.get(request.panel)?.scrollIntoView({ block: "start" });
    }, [request, shownId]);

    if (!shown) return <p className="workspace-inspector-note">Select a chart to change its settings here.</p>;
    const Icon = chartIcon(shown.type);
    const toggle = (id: string) =>
        setClosed((current) => {
            const next = new Set(current);
            if (!next.delete(id)) next.add(id);
            return next;
        });
    const settings = (
        <ErrorBoundary
            key={shown.id}
            fallback={<p className="workspace-inspector-note">This chart’s settings could not be shown.</p>}
        >
            {runtime.settingsPanel(shown.id)}
        </ErrorBoundary>
    );
    const section = (id: string, label: string, content: ReactNode) => (
        <Section
            key={`${shown.id}:${id}`}
            label={label}
            open={!closed.has(id)}
            onToggle={() => toggle(id)}
            sectionRef={(element) => {
                if (element) sections.current.set(id, element);
                else sections.current.delete(id);
            }}
        >
            {content}
        </Section>
    );
    return (
        <>
            <div className="workspace-inspector-chart">
                <Icon aria-hidden="true" />
                <strong title={shown.title}>{shown.title}</strong>
                <span className="workspace-card-ds">{shown.dataSource}</span>
            </div>
            {/* most charts have only their settings, which need no heading */}
            {panels.length === 0
                ? settings
                : [
                      section(SETTINGS, "Settings", settings),
                      ...panels.map(({ id, label, content }) =>
                          section(
                              id,
                              label,
                              <ErrorBoundary
                                  fallback={<p className="workspace-inspector-note">This panel could not be shown.</p>}
                              >
                                  {content}
                              </ErrorBoundary>,
                          ),
                      ),
                  ]}
        </>
    );
}

/** A part of the tab that can be folded away; folded, it keeps what it was showing. */
function Section({
    label,
    open,
    onToggle,
    sectionRef,
    children,
}: {
    label: string;
    open: boolean;
    onToggle: () => void;
    sectionRef: (element: HTMLElement | null) => void;
    children: ReactNode;
}) {
    const bodyId = useId();
    const Chevron = open ? ChevronDownIcon : ChevronRightIcon;
    return (
        <section className="workspace-inspector-section" ref={sectionRef} aria-label={label}>
            <h3 className="workspace-inspector-section-head">
                <button type="button" aria-expanded={open} aria-controls={bodyId} onClick={onToggle}>
                    <Chevron aria-hidden="true" />
                    {label}
                </button>
            </h3>
            <div id={bodyId} hidden={!open}>
                {children}
            </div>
        </section>
    );
}
