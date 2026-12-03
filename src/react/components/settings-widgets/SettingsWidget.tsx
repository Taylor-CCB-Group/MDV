import RestartAltIcon from "@mui/icons-material/RestartAlt";
import { Box, Button, Typography } from "@mui/material";
import type { ReactNode } from "react";

/**
 * A settings widget's card: one control over an object of related settings (a `GuiSpec` whose
 * `current_value` is that object), with a title, an optional summary of the current values, and
 * a reset to the defaults. It spans the settings list's label and control columns.
 */
export function SettingsWidget({
    title,
    summary,
    onReset,
    canReset = true,
    children,
}: {
    title: string;
    /** A few words on the current values, beside the title. */
    summary?: ReactNode;
    /** Back to the defaults; no button without it. */
    onReset?: () => void;
    /** Whether anything differs from the defaults. */
    canReset?: boolean;
    children: ReactNode;
}) {
    return (
        <Box
            className="col-span-2 w-full"
            sx={{
                border: 1,
                borderColor: "divider",
                borderRadius: 1,
                padding: 1.5,
                display: "flex",
                flexDirection: "column",
                gap: 1,
            }}
        >
            <Box sx={{ display: "flex", alignItems: "center", gap: 1, minHeight: 28 }}>
                <Typography variant="subtitle2" component="h4">
                    {title}
                </Typography>
                {summary && (
                    <Typography variant="caption" color="text.secondary" sx={{ flex: 1, textAlign: "right" }} noWrap>
                        {summary}
                    </Typography>
                )}
                {onReset && (
                    <Button
                        size="small"
                        onClick={onReset}
                        disabled={!canReset}
                        startIcon={<RestartAltIcon fontSize="small" />}
                        sx={{ marginLeft: summary ? 0 : "auto", minWidth: 0, textTransform: "none" }}
                    >
                        Reset
                    </Button>
                )}
            </Box>
            {children}
        </Box>
    );
}

/** A labelled row of a settings widget: the label, the control, and its value or unit to the right. */
export function SettingsWidgetRow({
    label,
    htmlFor,
    value,
    children,
}: {
    label: string;
    /** The id of the control the label names, when it is one element. */
    htmlFor?: string;
    /** The current value, as text, shown after the control. */
    value?: ReactNode;
    children: ReactNode;
}) {
    return (
        <Box
            sx={{
                display: "grid",
                // the value's column only where there is one, so a wide control can have its room
                gridTemplateColumns: value === undefined ? "5.5rem minmax(0, 1fr)" : "5.5rem minmax(0, 1fr) 3.5rem",
                alignItems: "center",
                columnGap: 1.5,
                minHeight: 32,
            }}
        >
            <Typography variant="body2" color="text.secondary" component={htmlFor ? "label" : "span"} htmlFor={htmlFor}>
                {label}
            </Typography>
            <Box sx={{ display: "flex", alignItems: "center", gap: 1, minWidth: 0 }}>{children}</Box>
            {value !== undefined && (
                <Typography variant="caption" color="text.secondary" sx={{ textAlign: "right" }}>
                    {value}
                </Typography>
            )}
        </Box>
    );
}
