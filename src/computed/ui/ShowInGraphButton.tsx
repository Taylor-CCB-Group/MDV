import { observer } from "mobx-react-lite";
import type { ReactNode } from "react";
import type { ProjectComputed } from "../derivedDataSources";

/**
 * "Show in graph" for a data source: opens the graph view with its table selected. Shown only
 * when the data source is a derived table of the project's graph.
 */
export const ShowInGraphButton = observer(function ShowInGraphButton({
    computed,
    dataSource,
    label,
    className,
    title = "Show how this table is computed",
    fallback = null,
    children,
}: {
    computed: ProjectComputed | undefined;
    dataSource: string;
    /** What the data source is shown as. */
    label?: string;
    className?: string;
    title?: string;
    /** Shown in its place for a data source that isn't derived. */
    fallback?: ReactNode;
    children: ReactNode;
}) {
    if (!computed?.isDerived(dataSource)) return fallback;
    return (
        <button
            type="button"
            className={className}
            aria-label={`Show ${label ?? dataSource} in the computed graph`}
            title={title}
            onClick={() => computed.graphView.show({ table: dataSource })}
        >
            {children}
        </button>
    );
});
