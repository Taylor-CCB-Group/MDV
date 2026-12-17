import { Button, Paper, type SxProps, type Theme, Typography } from "@mui/material";
import { observer } from "mobx-react-lite";
import type { SamplePulls } from "@/computed/samplePulls";

const seconds = (ms: number) =>
    ms < 60_000 ? `${Math.max(1, Math.round(ms / 1000))} s` : `${Math.round(ms / 60_000)} min`;

/**
 * The go-ahead for computing the samples a view shows, when they would take longer than its
 * budget (`SamplePulls.ask`). Declined, it shrinks to a reminder until the params change.
 */
export const SamplePullsBanner = observer(function SamplePullsBanner({
    pulls,
    sx,
}: {
    pulls: SamplePulls | undefined;
    /** Placement over the default (bottom left of the nearest positioned ancestor). */
    sx?: SxProps<Theme>;
}) {
    const ask = pulls?.ask;
    if (!pulls || !ask) return null;
    const what = ask.samples === 1 ? "1 sample" : `${ask.samples} samples`;
    return (
        <Paper
            elevation={3}
            role="status"
            sx={{
                position: "absolute",
                left: 8,
                bottom: 8,
                zIndex: 5,
                px: 1.5,
                py: ask.declined ? 0.25 : 1,
                display: "flex",
                alignItems: "center",
                gap: 1,
                maxWidth: "calc(100% - 16px)",
                opacity: ask.declined ? 0.85 : 1,
                ...sx,
            }}
        >
            <Typography variant="body2">
                {ask.declined
                    ? `${what} in view not computed`
                    : `${what} in view of ${ask.tables.join(", ")} aren't computed yet: about ${seconds(ask.estimateMs)}.`}
            </Typography>
            <Button size="small" variant={ask.declined ? "text" : "contained"} onClick={() => pulls.confirm()}>
                Compute
            </Button>
            {!ask.declined && (
                <Button size="small" onClick={() => pulls.dismiss()}>
                    Not now
                </Button>
            )}
        </Paper>
    );
});

/**
 * The same go-ahead, inline beside a table's name (the old pane's datasource bar), when the
 * samples the view asks about include that table's.
 */
export const TablePullsAsk = observer(function TablePullsAsk({
    pulls,
    table,
}: {
    pulls: SamplePulls | undefined;
    table: string;
}) {
    const ask = pulls?.ask;
    if (!pulls || !ask?.tables.includes(table)) return null;
    const what = ask.samples === 1 ? "1 sample" : `${ask.samples} samples`;
    const label = `${what} in view aren't computed yet: about ${seconds(ask.estimateMs)}. Compute them`;
    return (
        <span role="tooltip" aria-label={label} data-microtip-size="medium" data-microtip-position="bottom">
            <button
                type="button"
                className="mdv-ds-menu-button mdv-ds-pull-ask"
                aria-label={label}
                onClick={() => pulls.confirm()}
            >
                <i className="fas fa-hourglass-half" aria-hidden="true" /> Compute {what}
            </button>
        </span>
    );
});
