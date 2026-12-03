/**
 * PROTOTYPE — what stays of the old menu bar, which the workspace covers, in the workspace's app
 * bar: back to the catalog, editing rights, chat and settings. Saving, deleting a view and
 * uploading data are in the workspace's File menu.
 */
import { Home as HomeIcon } from "@mui/icons-material";
import { LockIcon, LockOpenIcon } from "lucide-react";
import { observer } from "mobx-react-lite";
import { useProject } from "@/modules/ProjectContext";
import ChatButtons from "@/react/components/ChatButtons";
import CustomTooltip from "@/react/components/CustomTooltip";
import DebugButton from "@/react/components/DebugButton";
import IconWithTooltip from "@/react/components/IconWithTooltip";
import { useChartManager } from "@/react/hooks";
import { buildDashboardUrl, getApiRootFromDir } from "@/utils/mdvRouting";

/** Before the project's name: back to the catalog. */
export const LegacyAppStart = observer(() => {
    const { mainApiRoute, root } = useProject();
    const homeHref = buildDashboardUrl(mainApiRoute === "/" ? getApiRootFromDir(root) : mainApiRoute);
    return (
        <div className="workspace-app-actions">
            <IconWithTooltip
                tooltipText="Back to Catalog"
                href={homeHref}
                iconButtonProps={{ size: "small", "aria-label": "Back to Catalog" }}
            >
                <HomeIcon fontSize="small" />
            </IconWithTooltip>
        </div>
    );
});

/** At the end of the app bar: editing rights, chat and settings. */
export const LegacyAppEnd = observer(() => {
    const { config } = useChartManager();
    const editable = config.permission === "edit";
    return (
        <div className="workspace-app-actions">
            <CustomTooltip
                tooltipText={editable ? "You can edit views and add data." : "You can only view, editing is disabled."}
            >
                <span className="workspace-permission" role="img" aria-label={editable ? "editable" : "view only"}>
                    {editable ? <LockOpenIcon size={16} aria-hidden /> : <LockIcon size={16} aria-hidden />}
                </span>
            </CustomTooltip>
            <ChatButtons />
            <DebugButton />
        </div>
    );
});
