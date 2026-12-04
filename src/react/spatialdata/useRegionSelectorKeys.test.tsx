import { cleanup, renderHook } from "@testing-library/react";
import { afterEach, describe, expect, test, vi } from "vitest";
import { useRegionSelectorKeys } from "./useRegionSelectorKeys";

afterEach(() => {
    cleanup();
    document.body.innerHTML = "";
});

/** A chart with a focusable button inside, and one outside it. */
function setUp() {
    const chart = document.createElement("div");
    const inside = document.createElement("button");
    const outside = document.createElement("button");
    chart.append(inside);
    document.body.append(chart, outside);
    return { chart, inside, outside };
}

const press = (target: HTMLElement, key: string) => {
    const event = new KeyboardEvent("keydown", { key, bubbles: true, cancelable: true });
    target.dispatchEvent(event);
    return event;
};

describe("useRegionSelectorKeys", () => {
    test("takes keys while focus is in the chart, and stops those it uses", () => {
        const { chart, inside } = setUp();
        const onKey = vi.fn((event: KeyboardEvent) => event.key === "ArrowRight");
        const parent = vi.fn();
        chart.addEventListener("keydown", parent);
        renderHook(() => useRegionSelectorKeys(chart, onKey));
        inside.focus();
        expect(press(inside, "ArrowRight").defaultPrevented).toBe(true);
        expect(parent).not.toHaveBeenCalled();
        expect(press(inside, "a").defaultPrevented).toBe(false);
        expect(parent).toHaveBeenCalledTimes(1);
    });

    test("leaves keys alone outside the chart, in menus and when turned off", () => {
        const { chart, outside } = setUp();
        const onKey = vi.fn(() => true);
        const { rerender } = renderHook(({ on }) => useRegionSelectorKeys(chart, on ? onKey : undefined), {
            initialProps: { on: true },
        });
        outside.focus();
        press(outside, "ArrowRight");
        const select = document.createElement("select");
        chart.append(select);
        select.focus();
        press(select, "ArrowRight");
        expect(onKey).not.toHaveBeenCalled();
        rerender({ on: false });
        chart.querySelector("button")?.focus();
        press(chart, "ArrowRight");
        expect(onKey).not.toHaveBeenCalled();
    });
});
