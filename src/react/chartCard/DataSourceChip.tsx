import { WorkflowIcon } from "lucide-react";
import type { ProjectComputed } from "@/computed/derivedDataSources";
import { ShowInGraphButton } from "@/computed/ui/ShowInGraphButton";

/** A chart's data source by name; for a derived table, a link to it in the computed graph. */
export default function DataSourceChip({
    dataSource,
    computed,
}: {
    dataSource: string;
    computed: ProjectComputed | undefined;
}) {
    return (
        <ShowInGraphButton
            computed={computed}
            dataSource={dataSource}
            className="workspace-card-ds is-derived"
            title={`Data source: ${dataSource}, a computed table. Show how it is computed`}
            fallback={
                <span className="workspace-card-ds" title={`Data source: ${dataSource}`}>
                    {dataSource}
                </span>
            }
        >
            <span className="workspace-card-ds-name">{dataSource}</span>
            <WorkflowIcon aria-hidden="true" />
        </ShowInGraphButton>
    );
}
