import { act, cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, describe, expect, test } from "vitest";
import { regionFocusStore } from "@/links/regionFocus";
import RegionFocusControl, { regionFocusSource } from "@/react/components/RegionFocusControl";

let nextName = 0;

function setUp(focus: string[] = []) {
    const source = { dataSource: `cells-${nextName++}`, label: "region", regionKeys: ["r1", "r2", "r3"] };
    const store = regionFocusStore();
    const release = store.addFollower(source.dataSource);
    act(() => store.set(source.dataSource, focus));
    render(<RegionFocusControl source={source} />);
    return { source, store, release };
}

afterEach(cleanup);

describe("regionFocusSource", () => {
    test("names the regions by the region column, and is undefined without regions", () => {
        const dataStore = {
            name: "cells",
            regions: { region_field: "roi", all_regions: { a: {}, b: {} } },
            getColumnName: (field: string) => (field === "roi" ? "ROI" : null),
        };
        expect(regionFocusSource(dataStore)).toEqual({ dataSource: "cells", label: "ROI", regionKeys: ["a", "b"] });
        expect(regionFocusSource({ ...dataStore, regions: undefined })).toBeUndefined();
    });
});

describe("RegionFocusControl", () => {
    test("is hidden while no chart follows the focus", () => {
        const { release } = setUp(["r1"]);
        expect(screen.getByRole("group", { name: "Focused region" })).toBeTruthy();
        act(() => release());
        expect(screen.queryByRole("group", { name: "Focused region" })).toBeNull();
    });

    test("previous and next step the region, wrapping round", () => {
        const { source, store, release } = setUp(["r1"]);
        fireEvent.click(screen.getByRole("button", { name: "Next region" }));
        expect(store.get(source.dataSource)).toEqual(["r2"]);
        fireEvent.click(screen.getByRole("button", { name: "Previous region" }));
        fireEvent.click(screen.getByRole("button", { name: "Previous region" }));
        expect(store.get(source.dataSource)).toEqual(["r3"]);
        release();
    });

    test("an empty focus offers a region to choose", () => {
        const { source, store, release } = setUp([]);
        const select = screen.getByRole("combobox", { name: "Focused region" }) as HTMLSelectElement;
        expect(select.value).toBe("");
        fireEvent.change(select, { target: { value: "r2" } });
        expect(store.get(source.dataSource)).toEqual(["r2"]);
        release();
    });

    test("adds and removes slots for a comparison", () => {
        const { source, store, release } = setUp(["r2"]);
        fireEvent.click(screen.getByRole("button", { name: "Compare another region" }));
        expect(store.get(source.dataSource)).toEqual(["r2", "r1"]);
        fireEvent.click(screen.getByRole("button", { name: "Next region 2" }));
        // r2 is in the other slot: they swap
        expect(store.get(source.dataSource)).toEqual(["r1", "r2"]);
        fireEvent.click(screen.getByRole("button", { name: "Stop focusing region 1" }));
        expect(store.get(source.dataSource)).toEqual(["r2"]);
        release();
    });
});
