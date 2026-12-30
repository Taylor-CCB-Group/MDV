import { Button, Dialog, DialogActions, DialogContent, DialogTitle, TextField } from "@mui/material";
import { type FormEvent, useCallback, useState } from "react";

/** Saving under a new name some other way than `ViewManager`'s (the workspace runtime's): the names taken, and how to save. */
export type SaveAsOptions = {
    taken: readonly string[];
    save(viewName: string): Promise<void>;
};

const SaveAsViewDialogComponent = (props: { open: boolean; onClose: () => void; options?: SaveAsOptions }) => {
    const { viewManager } = window.mdv.chartManager;
    const [viewName, setViewName] = useState("");

    // a name given some other way is trimmed when it is saved, so it is checked trimmed
    const checkInvalidName = (name: string) => {
        return props.options ? props.options.taken.includes(name.trim()) : viewManager.all_views.includes(name);
    };

    const onSaveAs = useCallback(async () => {
        if (props.options) await props.options.save(viewName);
        else await viewManager.saveAsView(viewName);
        props.onClose();
    }, [viewManager, viewName, props]);

    const isSaveDisabled = !(props.options ? viewName.trim() : viewName) || checkInvalidName(viewName);

    // Allow enter-to-submit behaviour
    const handleSubmit = (event: FormEvent<HTMLFormElement>) => {
        event.preventDefault();
        if (isSaveDisabled) return;
        onSaveAs();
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
            <DialogTitle>Save View As...</DialogTitle>
            <DialogContent dividers>
                {/* todo consider adding thumbnail here */}
                <TextField
                    label="Enter New View Name"
                    variant="outlined"
                    fullWidth
                    margin="normal"
                    value={viewName}
                    onChange={(e) => setViewName(e.target.value)}
                    error={checkInvalidName(viewName)}
                    helperText={checkInvalidName(viewName) && "Name already exists"}
                />
            </DialogContent>
            <DialogActions>
                <Button type="submit" disabled={isSaveDisabled}>
                    Save As
                </Button>
                <Button
                    color="error"
                    onClick={() => {
                        props.onClose();
                    }}
                >
                    Cancel
                </Button>
            </DialogActions>
        </Dialog>
    );
};

export default SaveAsViewDialogComponent;
