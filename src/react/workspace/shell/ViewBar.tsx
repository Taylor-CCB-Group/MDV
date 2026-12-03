import { observer } from "mobx-react-lite";
import { regionFocusStore } from "@/links/regionFocus";
import RegionFocusControl from "@/react/components/RegionFocusControl";
import type { WorkspaceRuntime } from "../types";
import "./shell.css";

/**
 * Settings the whole view shares, above the canvas: for now the view's region focus
 * (docs/design/region-focus.md). The filter bar is planned for the same place. Hidden while no
 * chart follows a focus, and kept in full screen, where stepping through regions is most useful.
 */
const ViewBar = observer(function ViewBar({ runtime }: { runtime: Pick<WorkspaceRuntime, "regionFocusSources"> }) {
    const store = regionFocusStore();
    const sources = runtime.regionFocusSources().filter(({ dataSource }) => store.hasFollowers(dataSource));
    if (sources.length === 0) return null;
    return (
        <div className="workspace-viewbar" role="toolbar" aria-label="View settings">
            {sources.map((source) => (
                <RegionFocusControl key={source.dataSource} source={source} />
            ))}
        </div>
    );
});

export default ViewBar;
