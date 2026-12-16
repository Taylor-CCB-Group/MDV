import { useCallback, useEffect, useRef } from "react";

/**
 * Guards the answers to an effect that asks again whenever its inputs change, e.g. a chart asking
 * a {@link WorkerPool} for its stats on every filter change.
 *
 * Call the returned `ask()` once per run of the effect; it gives that run an `apply(update)` to
 * call with its answer. `update` runs only if no later run's answer has been applied yet, and
 * not once the component has unmounted. So, with queries sent with `finishIfRunning`, a
 * superseded answer that lands is still drawn when it is the newest there is, and one that lands
 * after a newer answer (several workers can finish out of order) is dropped. While the inputs
 * change faster than answers come back, the chart keeps updating instead of showing nothing
 * until they stop.
 *
 * @returns `ask`, stable for the component's lifetime.
 */
export function useNewestAnswer() {
    const runs = useRef({ asked: 0, applied: 0, mounted: true });
    useEffect(() => {
        const state = runs.current;
        state.mounted = true;
        return () => {
            state.mounted = false;
        };
    }, []);
    return useCallback(() => {
        const state = runs.current;
        const run = ++state.asked;
        return (update: () => void) => {
            if (!state.mounted || run <= state.applied) return;
            state.applied = run;
            update();
        };
    }, []);
}
