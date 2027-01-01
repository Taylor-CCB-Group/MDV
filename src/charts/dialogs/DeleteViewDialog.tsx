import { Button, Dialog, DialogActions, DialogContent, DialogTitle, Typography } from "@mui/material";
import type { FormEvent } from "react";

/**
 * Deleting the view some other way than `ViewManager`'s (the workspace runtime's), which deletes both
 * its workspace copy and its pane view: the dialog names the view and says so.
 */
export type DeleteViewOptions = { viewId: string; remove(): Promise<void> };

const DeleteViewDialogComponent = (props: { open: boolean; onClose: () => void; options?: DeleteViewOptions }) => {
    const { viewManager } = window.mdv.chartManager;

    const onDelete = () => {
        if (props.options) void props.options.remove();
        else viewManager.deleteView();
        props.onClose();
    };

    const handleSubmit = (event: FormEvent<HTMLFormElement>) => {
        event.preventDefault();
        onDelete();
    };

    return (
        <Dialog
            open={props.open}
            onClose={props.onClose}
            fullWidth
            maxWidth="xs"
            PaperProps={{
                component: "form",
                onSubmit: handleSubmit,
            }}
        >
            <DialogTitle>{props.options ? `Delete "${props.options.viewId}"?` : "Delete View"}</DialogTitle>
            <DialogContent dividers>
                <Typography>
                    {props.options
                        ? "It will be deleted for everyone using this project, and from the old layout too if it is there. This can't be undone."
                        : "Do you want to delete the current view?"}
                </Typography>
            </DialogContent>
            <DialogActions>
                <Button color="primary" type="submit" autoFocus>
                    Yes
                </Button>
                <Button color="error" onClick={props.onClose}>
                    No
                </Button>
            </DialogActions>
        </Dialog>
    );
};

export default DeleteViewDialogComponent;
