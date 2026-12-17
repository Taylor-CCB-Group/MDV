import { describe, expect, test } from "vitest";
import DataStore from "@/datastore/DataStore";

describe("DataStore.setColumnsSaved", () => {
    test("keeps changes made after the saved state was taken", () => {
        const store = Object.assign(Object.create(DataStore.prototype), {
            dirtyColumns: {
                added: { sent: true, later: true },
                removed: { sent_removed: true, later_removed: true },
                data_changed: { sent_edited: true, later_edited: true },
                colors_changed: { sent_colors: true, later_colors: true },
            },
            dirtyMetadata: new Set(["regions", "columns"]),
        });

        store.setColumnsSaved(
            {
                columns: [{ metadata: { field: "sent" } }, { metadata: { field: "sent_edited" } }],
                added: ["sent"],
                removed: ["sent_removed"],
                colors_changed: [{ column: "sent_colors" }],
            },
            { regions: {} },
        );

        expect(store.dirtyColumns).toEqual({
            added: { later: true },
            removed: { later_removed: true },
            data_changed: { later_edited: true },
            colors_changed: { later_colors: true },
        });
        expect([...store.dirtyMetadata]).toEqual(["columns"]);
    });
});
