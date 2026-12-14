/**
 * PROTOTYPE — what stays of the old menu bar, which the workspace covers, in the workspace's app
 * bar: back to the catalog, chat and settings. Saving, deleting a view and uploading data are in
 * the workspace's File menu, and editing rights are shown by the project's name.
 */
import { Home as HomeIcon } from "@mui/icons-material";
import { observer } from "mobx-react-lite";
import { useProject } from "@/modules/ProjectContext";
import ChatButtons from "@/react/components/ChatButtons";
import DebugButton from "@/react/components/DebugButton";
import IconWithTooltip from "@/react/components/IconWithTooltip";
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

/** At the end of the app bar: chat and settings. */
export const LegacyAppEnd = observer(() => (
    <div className="workspace-app-actions">
        <ChatButtons />
        <DebugButton />
    </div>
));
