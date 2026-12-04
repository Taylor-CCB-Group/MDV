import { useEffect, useRef } from "react";

/** Whether a key goes to a control that uses it itself: a text field or a menu, say. */
function isControlKey(target: EventTarget | null) {
    if (!target || typeof target !== "object" || !("tagName" in target)) return false;
    const { tagName } = target;
    if (tagName === "INPUT" || tagName === "TEXTAREA" || tagName === "SELECT") return true;
    return "isContentEditable" in target && target.isContentEditable === true;
}

/** The chart panel an element is in, if any. */
function chartPanelOf(element: Element | null) {
    return element?.closest(".ciview-chart-panel") ?? null;
}

/**
 * Keys for a region selector, while focus is in its chart, or the pointer is over it and focus
 * isn't in another chart (whose keys they are). `onKey`
 * returns whether it used the key, which then goes no further: the canvas doesn't pan with the
 * arrow keys. Listens in the capture phase, so it hears keys before the canvas does, and on the
 * chart's own window, for a chart popped out into another.
 */
export function useRegionSelectorKeys(
    chartElement: HTMLElement,
    onKey: ((event: KeyboardEvent) => boolean) | undefined,
) {
    const handler = useRef(onKey);
    handler.current = onKey;
    const enabled = onKey !== undefined;
    useEffect(() => {
        const view = chartElement.ownerDocument.defaultView;
        if (!enabled || !view) return;
        const keydown = (event: KeyboardEvent) => {
            if (event.defaultPrevented || event.altKey || event.ctrlKey || event.metaKey) return;
            const { activeElement } = chartElement.ownerDocument;
            const ownPanel = chartPanelOf(chartElement) ?? chartElement;
            const focusPanel = chartPanelOf(activeElement);
            const focused = ownPanel.contains(activeElement);
            if (!focused && (focusPanel !== null || !chartElement.matches(":hover"))) return;
            if (isControlKey(event.target)) return;
            if (!handler.current?.(event)) return;
            event.preventDefault();
            event.stopPropagation();
        };
        view.addEventListener("keydown", keydown, { capture: true });
        return () => {
            view.removeEventListener("keydown", keydown, { capture: true });
        };
    }, [chartElement, enabled]);
}
