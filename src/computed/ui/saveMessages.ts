import type { SaveResult } from "../analysisStore";

type SaveFailure = Extract<SaveResult, { ok: false }>;

/** What to tell someone whose analyses weren't saved, and so whose view wasn't either. */
export function saveFailureMessage(result: SaveFailure): string {
    switch (result.kind) {
        case "conflict":
            return `Not saved: changed by someone else. ${result.reason}. Reload the project to take their version.`;
        case "clock-skew":
            return result.minutes !== undefined
                ? `Not saved: this computer's clock is ${Math.abs(result.minutes)} minutes ` +
                      `${result.minutes > 0 ? "behind" : "ahead of"} the server's. Correct it and save again.`
                : "Not saved: this computer's clock is too far from the server's. Correct it and save again.";
        case "unconfirmed":
            return "Couldn't confirm the save; reload to check.";
        case "error":
            return `The analyses could not be saved: ${result.message}`;
    }
}
