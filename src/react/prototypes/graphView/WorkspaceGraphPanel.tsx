/**
 * PROTOTYPE (graph view, #784) — throwaway. Variant A's bottom panel, mounted in the v2
 * workspace's canvas: over the bottom of the charts, in the workspace's theme. Opened from its
 * launcher tab, the Data menu, or "Show in graph" on a layer or table.
 */
import { observer } from "mobx-react-lite";
import { useChartManager } from "@/react/hooks";
import { useGraphState } from "./useGraphState";
import VariantColumns from "./VariantColumns";
import "./graphView.css";

const WorkspaceGraphPanel = observer(function WorkspaceGraphPanel() {
    const cm = useChartManager();
    const state = useGraphState(cm, false);
    return (
        <div className={`gv-root gv-root-A${state.open ? " gv-open" : ""}`}>
            <VariantColumns {...state} />
        </div>
    );
});

export default WorkspaceGraphPanel;
