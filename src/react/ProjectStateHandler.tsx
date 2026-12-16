import { useCallback, useEffect, useState } from "react";
import AlertErrorComponent from "@/charts/dialogs/AlertErrorComponent";
import DebugErrorComponent, { type DebugErrorComponentProps } from "@/charts/dialogs/DebugErrorComponent";
import ReusableAlertDialog from "@/charts/dialogs/ReusableAlertDialog";
import type { SaveResult } from "@/computed/analysisStore";
import { getPostData } from "@/dataloaders/DataLoaderUtil";
import { useChartManager } from "./hooks";

export type ProjectStateHandlerType = {
    root: string;
    data: any;
    staticFolder: boolean;
    permission: boolean;
};

const ProjectStateHandler = ({ root, data, staticFolder, permission }: ProjectStateHandlerType) => {
    const [error, setError] = useState<DebugErrorComponentProps["error"] | null>(null);
    const [errorDialogOpen, setErrorDialogOpen] = useState(false);
    const [confirmSave, setConfirmSave] = useState(false);
    const [permissionDenied, setPermissionDenied] = useState(false);
    /** Analyses someone else changed since they were loaded, when a save stopped on them. */
    const [conflict, setConflict] = useState<{ documents: string[]; reason: string } | null>(null);
    const cm = useChartManager();

    /** Explain a failed commit of the analyses. Returns false when the save must stop. */
    const analysesSaved = useCallback(
        (result: SaveResult | undefined) => {
            if (!result || result.ok) return true;
            switch (result.kind) {
                case "conflict":
                    setConflict({ documents: result.documents, reason: result.reason });
                    return false;
                case "clock-skew":
                    cm.createInfoAlert(
                        result.minutes !== undefined
                            ? `Not saved: this computer's clock is ${Math.abs(result.minutes)} minutes ` +
                                  `${result.minutes > 0 ? "behind" : "ahead of"} the server's. Correct it and save again.`
                            : "Not saved: this computer's clock is too far from the server's. Correct it and save again.",
                        { type: "danger", duration: 15000 },
                    );
                    return false;
                case "unconfirmed":
                    cm.createInfoAlert("Couldn't confirm the save; reload to check.", {
                        type: "danger",
                        duration: 15000,
                    });
                    return false;
                case "error":
                    throw new Error(`The analyses could not be saved: ${result.message}`);
            }
        },
        [cm],
    );

    const showError = useCallback((err: unknown) => {
        setError(
            err instanceof Error
                ? { message: err.message, stack: err.stack }
                : { message: "An error occurred while saving state. Please try again later.", stack: `${err}` },
        );
        setErrorDialogOpen(true);
    }, []);

    const saveState = useCallback(async () => {
        if (staticFolder) return;
        try {
            // analyses first: the view may use them, and isn't saved if they aren't
            if (!analysesSaved(await cm.computed?.saveAnalyses())) return;
            const resp = await getPostData(`${root}/save_state`, data);
            if (resp.success) {
                cm.createInfoAlert("State saved", { duration: 2000 });
                cm.setAllColumnsClean();
            } else {
                throw new Error("An error occurred while saving state. Please try again later.");
            }
        } catch (err) {
            showError(err);
        }
    }, [cm, staticFolder, data, root, analysesSaved, showError]);

    useEffect(() => {
        setError(null);
        setErrorDialogOpen(false);
        setConfirmSave(false);
        setPermissionDenied(false);

        // check for permission
        if (!permission) {
            setPermissionDenied(true);
            return;
        }

        if (data.chartErrors && !Array.isArray(data.chartErrors)) {
            setConfirmSave(true);
            return;
        }

        saveState();
    }, [data, permission, saveState]);

    const handleConfirmProceed = () => {
        setConfirmSave(false);
        saveState();
    };

    return (
        <>
            <ReusableAlertDialog
                open={permissionDenied}
                handleClose={() => setPermissionDenied(false)}
                component={
                    <AlertErrorComponent title="Forbidden" message="You do not have permission to save this project." />
                }
            />

            <ReusableAlertDialog
                open={confirmSave}
                handleClose={() => setConfirmSave(false)}
                component={
                    <AlertErrorComponent
                        title="Proceed with Errors"
                        message={"There are currently errors in your current view. Would you like to proceed anyway?"}
                    />
                }
                isAlertErrorComponent
                isConfirmButton
                confirmText="Proceed"
                onConfirmClick={handleConfirmProceed}
            />

            <ReusableAlertDialog
                open={conflict !== null}
                handleClose={() => setConflict(null)}
                component={
                    <AlertErrorComponent
                        title="Not saved: changed by someone else"
                        message={
                            `${conflict?.reason ?? ""}. Reloading their version discards your changes to ` +
                            "those analyses; then save again."
                        }
                    />
                }
                isAlertErrorComponent
                isConfirmButton
                confirmText="Reload their version"
                onConfirmClick={async () => {
                    const documents = conflict?.documents ?? [];
                    setConflict(null);
                    try {
                        const reloaded = await cm.computed?.reloadAnalyses(documents);
                        if (reloaded && !reloaded.ok)
                            showError(new Error(`Their version wasn't loaded: ${reloaded.message}`));
                    } catch (e) {
                        showError(e);
                    }
                }}
            />

            <ReusableAlertDialog
                open={errorDialogOpen}
                handleClose={() => setErrorDialogOpen(false)}
                component={<DebugErrorComponent error={{ message: error?.message as string, stack: error?.stack }} />}
            />
        </>
    );
};

const ProjectStateHandlerWrapper = ({ root, data, staticFolder, permission }: ProjectStateHandlerType) => {
    return <ProjectStateHandler root={root} data={data} staticFolder={staticFolder} permission={permission} />;
};

export default ProjectStateHandlerWrapper;
