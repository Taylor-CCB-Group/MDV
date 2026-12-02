import { afterEach, describe, expect, test } from "vitest";
import BaseChart from "@/charts/BaseChart";
import "@/spatial_stats/CrossPcfChart";
import type { DerivedDataSourceHost } from "@/computed/derivedDataSources";
import { createProjectComputed } from "@/computed/projectComputedApp";
import { canMakePatchGrid } from "@/computed/ui/patchGridControls";
import DataStore from "@/datastore/DataStore";
import {
    convertLegacyChartsSetting,
    featurePreviewsSetting,
    isSettingListed,
    showFeaturePreviews,
} from "@/lib/browserSettings";

describe("feature previews", () => {
    afterEach(() => {
        featurePreviewsSetting.set("hide");
        convertLegacyChartsSetting.set("off");
    });

    test("are hidden by default", () => {
        expect(showFeaturePreviews()).toBe(false);
    });

    test("the cross-PCF chart is a preview, named without a qualifier", () => {
        const type = BaseChart.types.cross_pcf;
        expect(type.preview).toBe(true);
        expect(type.name).toBe("Cross-PCF matrix");
    });

    test("a preview setting is listed only while previews show, unless it has been changed", () => {
        expect(isSettingListed(featurePreviewsSetting)).toBe(true);
        expect(isSettingListed(convertLegacyChartsSetting)).toBe(false);
        featurePreviewsSetting.set("show");
        expect(isSettingListed(convertLegacyChartsSetting)).toBe(true);
        convertLegacyChartsSetting.set("on");
        featurePreviewsSetting.set("hide");
        // still listed, so it can be turned back off
        expect(isSettingListed(convertLegacyChartsSetting)).toBe(true);
    });
});

describe("patch grids are a feature preview", () => {
    afterEach(() => featurePreviewsSetting.set("hide"));

    const host: DerivedDataSourceHost = {
        derivedDataStore: () => undefined,
        addDerivedDataSource: () => {},
        replaceDataStore: async () => {},
        removeDerivedDataSource: () => {},
    };
    const cells = () => {
        const store = DataStore.fromColumns("cells", 2, [
            { field: "x", name: "x", datatype: "double", data: [0, 1] },
            { field: "y", name: "y", datatype: "double", data: [0, 1] },
        ]);
        store.regions = { position_fields: ["x", "y"] };
        return store;
    };

    test("a new patch grid is offered only while previews show", () => {
        const computed = createProjectComputed(host);
        const stores = [cells()];
        expect(canMakePatchGrid(computed, stores)).toBe(false);
        featurePreviewsSetting.set("show");
        expect(canMakePatchGrid(computed, stores)).toBe(true);
        expect(canMakePatchGrid(undefined, stores)).toBe(false);
        computed.dispose();
    });
});
