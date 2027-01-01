import { cleanup, fireEvent, render, screen } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, test, vi } from "vitest";
import DeleteViewDialogComponent from "@/charts/dialogs/DeleteViewDialog";

const deleteView = vi.fn();

beforeEach(() => vi.stubGlobal("mdv", { chartManager: { viewManager: { deleteView } } }));
afterEach(() => {
    cleanup();
    vi.unstubAllGlobals();
    deleteView.mockClear();
});

describe("DeleteViewDialog", () => {
    test("in the workspace, names the view and warns that the old layout loses it too", () => {
        const remove = vi.fn(async () => {});
        render(<DeleteViewDialogComponent open onClose={() => {}} options={{ viewId: "main", remove }} />);
        expect(screen.getByText('Delete "main"?')).toBeTruthy();
        expect(screen.getByText(/everyone using this project, and from the old layout too/)).toBeTruthy();
        fireEvent.click(screen.getByRole("button", { name: "Yes" }));
        expect(remove).toHaveBeenCalledTimes(1);
        expect(deleteView).not.toHaveBeenCalled();
    });

    test("without options, asks and deletes as before", () => {
        render(<DeleteViewDialogComponent open onClose={() => {}} />);
        expect(screen.getByText("Delete View")).toBeTruthy();
        expect(screen.getByText("Do you want to delete the current view?")).toBeTruthy();
        fireEvent.click(screen.getByRole("button", { name: "Yes" }));
        expect(deleteView).toHaveBeenCalledTimes(1);
    });
});
