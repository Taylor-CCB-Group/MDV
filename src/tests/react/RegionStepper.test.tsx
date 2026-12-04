import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, describe, expect, test, vi } from "vitest";
import RegionStepper from "@/react/components/RegionStepper";

afterEach(cleanup);

describe("RegionStepper", () => {
    test("steps to the previous and next region, wrapping round", () => {
        const onRegion = vi.fn();
        render(<RegionStepper label="sample" regionKeys={["a", "b", "c"]} region="a" onRegion={onRegion} />);
        fireEvent.click(screen.getByRole("button", { name: "Next sample" }));
        expect(onRegion).toHaveBeenLastCalledWith("b");
        fireEvent.click(screen.getByRole("button", { name: "Previous sample" }));
        expect(onRegion).toHaveBeenLastCalledWith("c");
    });

    test("picks a region from the menu", () => {
        const onRegion = vi.fn();
        render(<RegionStepper label="sample" regionKeys={["a", "b", "c"]} region="a" onRegion={onRegion} />);
        fireEvent.change(screen.getByRole("combobox", { name: "sample" }), { target: { value: "c" } });
        expect(onRegion).toHaveBeenLastCalledWith("c");
    });

    test("with one region there is nowhere to step", () => {
        render(<RegionStepper label="sample" regionKeys={["a"]} region="a" onRegion={vi.fn()} />);
        expect(screen.getByRole("button", { name: "Next sample" })).toHaveProperty("disabled", true);
    });
});
