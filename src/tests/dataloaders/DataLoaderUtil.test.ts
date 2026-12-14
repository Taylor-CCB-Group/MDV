import { afterEach, describe, expect, test } from "vitest";
import { getProjectURL, setProjectRoot } from "../../dataloaders/DataLoaderUtil";

describe("getProjectURL", () => {
    afterEach(() => setProjectRoot(""));

    test("joins a ./ path onto an absolute root without a double slash", () => {
        setProjectRoot("http://localhost:5174");
        expect(getProjectURL("./images/thumbs/")).toBe("http://localhost:5174/images/thumbs/");
    });

    test("joins a ./ path onto a path root", () => {
        setProjectRoot("/project/7");
        expect(getProjectURL("./images/thumbs/", false)).toBe(`${window.location.origin}/project/7/images/thumbs`);
    });
});
