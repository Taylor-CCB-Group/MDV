import { Alert, Box, Button, Stack, Typography } from "@mui/material";
import { observer } from "mobx-react-lite";
import { useState } from "react";
import type { AnalysisEntry } from "../analysisStore";
import type { ProjectComputed } from "../derivedDataSources";

const describe = (a: AnalysisEntry) => a.label ?? (a.nodes.length ? a.nodes.join(", ") : `analysis ${a.id}`);

function InvalidAnalysis({ computed, analysis }: { computed: ProjectComputed; analysis: AnalysisEntry }) {
    const [busy, setBusy] = useState(false);
    const [outcome, setOutcome] = useState<string>();
    if (analysis.state !== "invalid") return null;
    const revert = async () => {
        setBusy(true);
        try {
            const result = await computed.revertAnalysis(analysis.id);
            if (result && !result.ok) setOutcome("message" in result ? result.message : result.reason);
        } catch (e) {
            setOutcome(e instanceof Error ? e.message : String(e));
        } finally {
            setBusy(false);
        }
    };
    return (
        <Stack direction="row" spacing={1} alignItems="center">
            <Typography variant="body2" sx={{ flex: 1 }}>
                <strong>{describe(analysis)}</strong> is invalid and isn't loaded: {analysis.reason}
                {outcome && ` (${outcome})`}
            </Typography>
            <Button size="small" variant="outlined" disabled={busy} onClick={revert}>
                Revert to last valid version
            </Button>
        </Stack>
    );
}

/**
 * What the project's analyses need the user to know: invalid ones (each with its one action, revert
 * to the last valid version), ones saved by a newer MDV, a failed load, and the one-line notice for
 * projects whose computed nodes are still in `computed_graph.json`.
 */
export const AnalysesNotice = observer(function AnalysesNotice({ computed }: { computed: ProjectComputed }) {
    const [dismissed, setDismissed] = useState(false);
    const { analyses, legacyNotice, error } = computed.analysisNotices;
    const invalid = analyses.filter((a) => a.state === "invalid");
    const newer = analyses.filter((a) => a.state === "newer");
    if (dismissed || (!legacyNotice && !error && invalid.length === 0 && newer.length === 0)) return null;
    return (
        <Box sx={{ position: "fixed", left: 12, bottom: 12, maxWidth: 560, zIndex: 1300 }}>
            <Alert severity={error || invalid.length ? "warning" : "info"} onClose={() => setDismissed(true)}>
                <Stack spacing={1}>
                    {legacyNotice && (
                        <Typography variant="body2">
                            Computed layers and tables saved by an earlier version of MDV aren't loaded.
                        </Typography>
                    )}
                    {error && (
                        <Typography variant="body2">{error}. Computed layers and tables won't be saved.</Typography>
                    )}
                    {invalid.map((a) => (
                        <InvalidAnalysis key={a.id} computed={computed} analysis={a} />
                    ))}
                    {newer.map((a) => (
                        <Typography key={a.id} variant="body2">
                            <strong>{describe(a)}</strong> was saved by a newer version of MDV and isn't loaded.
                        </Typography>
                    ))}
                </Stack>
            </Alert>
        </Box>
    );
});
