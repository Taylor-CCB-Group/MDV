import {
    Button,
    Checkbox,
    Dialog,
    DialogActions,
    DialogContent,
    DialogTitle,
    FormControlLabel,
    FormGroup,
    TextField,
} from "@mui/material";
import { type FormEvent, useEffect, useMemo, useState } from "react";
import { getDataSourceDisplayName } from "@/datastore/dataSourceDisplayName";
import { useDataSources } from "@/react/hooks";

/**
 * What makes the view, in place of `ViewManager.addView`, and the datasources it can show: given
 * while the workspace builds its own charts, which offers every datasource the project has.
 */
export type AddViewOptions = {
    dataSources: readonly { name: string; label: string }[];
    /** the datasources of the view shown, ticked to begin with, as `ChartManager`'s view's are without these options */
    current: readonly string[];
    create(viewName: string, checkedDs: { [name: string]: boolean }, isCloneView: boolean): Promise<void>;
};

const AddViewDialogComponent = (props: { open: boolean; onClose: () => void; options?: AddViewOptions }) => {
    const [viewName, setViewName] = useState("");
    const [isCloneView, setIsCloneView] = useState(false);
    const [checkedDs, setCheckedDs] = useState<{ [name: string]: boolean }>({});
    //must be a better way than using the window object
    const { viewManager, viewData } = window.mdv.chartManager;
    const registered = useDataSources();
    const dataSources = useMemo(
        () =>
            props.options?.dataSources ??
            registered.map(({ name, dataStore }) => ({ name, label: getDataSourceDisplayName(dataStore) })),
        [props.options, registered],
    );
    const currentDataSources = useMemo(
        () => props.options?.current ?? Object.keys(viewData.dataSources),
        [props.options, viewData.dataSources],
    );

    useEffect(() => {
        // Initialising the checkedDs with the data sources inside the view
        const tempDs: { [name: string]: boolean } = {};
        dataSources.forEach?.(({ name: ds }: { name: string }) => {
            tempDs[ds] = currentDataSources.indexOf(ds) !== -1;
        });
        setCheckedDs(tempDs);
    }, [dataSources, currentDataSources]);

    const handleCheckboxChange = (ds: string) => {
        setCheckedDs((prevDs) => ({ ...prevDs, [ds]: !prevDs[ds] }));
    };

    // a name given some other way is trimmed when it is saved, so it is checked trimmed
    const checkInvalidName = (name: string) => {
        return viewManager.all_views.includes(props.options ? name.trim() : name);
    };

    const checkDsSelected = () => {
        if (dataSources.length < 2) return true;
        const checkedDsArray = Object.values(checkedDs)?.filter?.((ds) => ds === true);
        return checkedDsArray.length > 0;
    };

    const onCreate = async () => {
        if (props.options) await props.options.create(viewName, checkedDs, isCloneView);
        else await viewManager.addView(viewName, checkedDs, isCloneView);
        props.onClose();
    };

    const isCreateDisabled =
        checkInvalidName(viewName) ||
        !(props.options ? viewName.trim() : viewName) ||
        (!checkDsSelected() && !isCloneView);

    // Allow enter-to-submit behaviour
    const handleSubmit = (event: FormEvent<HTMLFormElement>) => {
        event.preventDefault();
        if (isCreateDisabled) return;
        onCreate();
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
            <DialogTitle>Add New View</DialogTitle>
            <DialogContent dividers>
                <FormControlLabel
                    control={<Checkbox checked={isCloneView} onChange={(e) => setIsCloneView(e.target.checked)} />}
                    label="Clone current view"
                />

                <TextField
                    label="Name"
                    variant="outlined"
                    fullWidth
                    margin="normal"
                    value={viewName}
                    onChange={(e) => setViewName(e.target.value)}
                    error={checkInvalidName(viewName)}
                    helperText={checkInvalidName(viewName) && "Name already exists"}
                />

                {dataSources.length > 1 && (
                    <FormGroup sx={{ mt: 2 }}>
                        {dataSources?.map?.(({ name: ds, label }) => (
                            <FormControlLabel
                                key={ds}
                                control={
                                    <Checkbox
                                        // This !! is to ensure that the component is controlled and only boolean value is accepted
                                        checked={!!checkedDs[ds]}
                                        onChange={() => handleCheckboxChange(ds)}
                                        disabled={isCloneView}
                                    />
                                }
                                label={`Include ${label}`}
                            />
                        ))}
                    </FormGroup>
                )}
            </DialogContent>
            <DialogActions>
                <Button color="primary" type="submit" disabled={isCreateDisabled}>
                    Create View
                </Button>
                <Button color="error" onClick={props.onClose}>
                    Cancel
                </Button>
            </DialogActions>
        </Dialog>
    );
};

export default AddViewDialogComponent;
