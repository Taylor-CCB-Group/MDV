/** PROTOTYPE — the page in the browser's full screen. */
import { useCallback, useEffect, useMemo, useState } from "react";

/**
 * The body itself goes full screen, because that is where menus, dropdowns and dialogs are put: in
 * anything smaller they would not be seen. What is shown is up to the caller's styles.
 */
export function useFullscreen() {
    const [active, setActive] = useState(false);
    useEffect(() => {
        const onChange = () => setActive(document.fullscreenElement === document.body);
        document.addEventListener("fullscreenchange", onChange);
        return () => document.removeEventListener("fullscreenchange", onChange);
    }, []);
    const enter = useCallback(() => {
        // before the window grows, so that nothing is laid out for the larger window first
        setActive(true);
        document.body.requestFullscreen().catch((error) => {
            console.error("Could not go full screen", error);
            setActive(false);
        });
    }, []);
    const exit = useCallback(() => {
        if (document.fullscreenElement) void document.exitFullscreen();
    }, []);
    return useMemo(() => ({ active, enter, exit }), [active, enter, exit]);
}
