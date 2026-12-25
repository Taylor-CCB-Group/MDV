import { useState } from "react";
import { ErrorBoundary } from "react-error-boundary";
import { createMdvPortal } from "@/react/react_utils";
import { BaseDialog } from "@/utilities/Dialog";
import AddViewDialogComponent, { type AddViewOptions } from "./AddViewDialog";
import DebugErrorComponent from "./DebugErrorComponent";
import DeleteViewDialogComponent, { type DeleteViewOptions } from "./DeleteViewDialog";
import SaveAsViewDialogComponent, { type SaveAsOptions } from "./SaveAsViewDialog";
import SaveViewDialogComponent from "./SaveViewDialog";

const Wrapper = (props: {
    onDone: () => void;
    dialogType: DialogType;
    saveDialogAction?: () => void;
    saveDialogContent?: string;
    addViewOptions?: AddViewOptions;
    viewOptions?: ViewOptions;
}) => {
    const [open, setOpen] = useState(true);

    const getDialogComponent = () => {
        switch (props.dialogType) {
            case "save":
                return (
                    <SaveViewDialogComponent
                        open={open}
                        onClose={() => {
                            setOpen(false);
                            props.onDone();
                        }}
                        action={props?.saveDialogAction}
                        content={props?.saveDialogContent}
                    />
                );
            case "add":
                return (
                    <AddViewDialogComponent
                        open={open}
                        options={props.addViewOptions}
                        onClose={() => {
                            setOpen(false);
                            props.onDone();
                        }}
                    />
                );
            case "delete":
                return (
                    <DeleteViewDialogComponent
                        open={open}
                        options={props.viewOptions?.delete}
                        onClose={() => {
                            setOpen(false);
                            props.onDone();
                        }}
                    />
                );
            case "save_as":
                return (
                    <SaveAsViewDialogComponent
                        open={open}
                        options={props.viewOptions?.saveAs}
                        onClose={() => {
                            setOpen(false);
                            props.onDone();
                        }}
                    />
                );
        }
    };

    return (
        <ErrorBoundary
            FallbackComponent={({ error }) => (
                <DebugErrorComponent error={error} title="Unexpected Error: please report to developers." />
            )}
        >
            {getDialogComponent()}
        </ErrorBoundary>
    );
};

type DialogType = "save" | "add" | "delete" | "save_as";
/** How the "save_as" and "delete" dialogs save and delete, if not through `ViewManager`. */
type ViewOptions = { saveAs?: SaveAsOptions; delete?: DeleteViewOptions };

class ViewDialogWrapper extends BaseDialog {
    root: ReturnType<typeof createMdvPortal>;
    constructor(
        dialogType: DialogType,
        saveDialogAction?: () => void,
        saveDialogContent?: string,
        addViewOptions?: AddViewOptions,
        viewOptions?: ViewOptions,
    ) {
        super(
            {
                // title: `Add View'`,
                // width: 300,
                // height: 220,
            },
            null,
        );
        this.root = createMdvPortal(
            <Wrapper
                onDone={() => this.close()}
                dialogType={dialogType}
                saveDialogAction={saveDialogAction}
                saveDialogContent={saveDialogContent}
                addViewOptions={addViewOptions}
                viewOptions={viewOptions}
            />,
            this.dialog,
            this,
        );
        this.outer.style.display = "none";
    }
    close(): void {
        super.close();
        this.root.unmount();
    }
}

// mercifully, this isn't necessary
// BaseDialog.experiment["ViewDialogWrapper"] = ViewDialogWrapper;
export default ViewDialogWrapper;
