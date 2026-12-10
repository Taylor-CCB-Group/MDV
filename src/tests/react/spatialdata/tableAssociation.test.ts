import type { ShapesRenderData } from "@spatialdata/core";
import { describe, expect, test } from "vitest";
import {
    buildAssociatedFeatureStateFromRowMap,
    type DataSourceAssociationCandidate,
    getShapesTableAssociation,
    obsColumnNamesForElement,
    resolveAssociatedElementTable,
    withPreservedFillColorsWhileLoading,
} from "@/react/spatialdata/table_association";
import { getTableRowResolver, planRegionTableRows, type TableRowSource } from "@/react/spatialdata/table_rows";

type AssociatedTableElementMock = {
    getObsColumnNames?: () => string[];
    getTableKeys?: () => { instanceKey: string };
};

function shapesRenderData(featureIds: string[], rowIndexByFeatureIndex: number[]): ShapesRenderData {
    return {
        kind: "js-polygons",
        geometryKind: "polygon",
        elementKey: "cells",
        featureIds,
        polygons: [],
        rowIndexByFeatureIndex: Int32Array.from(rowIndexByFeatureIndex),
    };
}

describe("SpatialData table association", () => {
    test("reports resolved shape associations when features map to current rows", () => {
        const association = getShapesTableAssociation(
            shapesRenderData(["a", "b", "c"], [0, -1, 2]),
            3,
            "cells",
            "cell_datasource",
        );

        expect(association).toEqual({
            status: "resolved",
            tableName: "cells",
            dataSourceName: "cell_datasource",
            matchedFeatureCount: 2,
            featureCount: 3,
        });
    });

    test("counts shapes through the row plan, not by table row, once its columns load", () => {
        // the store's table puts these ten shapes at rows 90–99; the datasource holds only them,
        // in another order, with the table's instance ids
        const ids = Array.from({ length: 10 }, (_, i) => String(100 + i));
        const instances = [...ids].reverse();
        const source: TableRowSource = {
            size: 10,
            columnsWithData: ["roi", "instance_id"],
            columnIndex: {
                roi: { getValue: () => "a" },
                instance_id: { getValue: (i) => instances[i] ?? "" },
            },
        };
        const plan = planRegionTableRows({ regionColumn: "roi", regions: ["a"] }, "instance_id", [
            "roi",
            "instance_id",
        ]);
        const resolver = getTableRowResolver(source, plan);
        if (!resolver) throw new Error("no resolver");
        const renderData = shapesRenderData(
            ids,
            ids.map((_, i) => 90 + i),
        );

        // by table row, none of 90–99 is a datasource row
        expect(getShapesTableAssociation(renderData, 10, "table", "cells")).toEqual({ status: "none" });
        expect(
            getShapesTableAssociation(renderData, 10, "table", "cells", { resolver, elementKey: "cells" }),
        ).toMatchObject({ status: "resolved", matchedFeatureCount: 10, featureCount: 10 });
    });

    test("leaves unmatched shapes unassociated", () => {
        expect(
            getShapesTableAssociation(shapesRenderData(["a", "b"], [-1, 12]), 2, "cells", "cell_datasource"),
        ).toEqual({ status: "none" });
    });

    test("resolves an associated shapes element through SpatialData table provenance", () => {
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "shapes" ? [["cells", {}]] : [],
        };
        const cellsDataStore = {
            name: "cells_by_region",
            config: {
                columns: [{ field: "spatialdata_table_id" }],
                spatialdata_tables: {
                    tables: [{ table_name: "cells" }],
                },
            },
        };
        const dataSources: DataSourceAssociationCandidate[] = [
            {
                name: "grid",
                dataStore: { name: "grid", config: {} },
            },
            {
                name: "cells_by_region",
                dataStore: cellsDataStore,
            },
        ];

        expect(
            resolveAssociatedElementTable({
                spatialData,
                elementType: "shapes",
                elementKey: "cell_boundaries",
                dataSources,
            }),
        ).toMatchObject({
            status: "resolved",
            tableName: "cells",
            dataSourceName: "cells_by_region",
        });
    });

    test("resolves labels through the same element association path", () => {
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "labels" ? [["segmentation_table", {}]] : [],
        };
        const dataSources: DataSourceAssociationCandidate[] = [
            {
                name: "segmentation",
                dataStore: {
                    config: {
                        columns: [{ field: "spatialdata_table_id" }],
                        spatialdata_tables: {
                            tables: [{ table_name: "segmentation_table" }],
                        },
                    },
                },
            },
        ];

        expect(
            resolveAssociatedElementTable({
                spatialData,
                elementType: "labels",
                elementKey: "cell_labels",
                dataSources,
            }),
        ).toMatchObject({
            status: "resolved",
            tableName: "segmentation_table",
            dataSourceName: "segmentation",
        });
    });

    test("finds a datasource with no provenance through the regions drawn from the store", () => {
        // a project MDV did not convert: one store per region, each table annotating `cells`
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "labels" ? [["table", { getTableKeys: () => ({ instanceKey: "instance_id" }) }]] : [],
        };
        const regions = {
            region_field: "sample_id",
            all_regions: {
                roi_a: { spatial: { file: "roi_a.zarr", coordinate_system: "global" } },
                roi_b: { spatial: { file: "roi_b.zarr", coordinate_system: "global" } },
            },
        };
        const dataSources: DataSourceAssociationCandidate[] = [
            { name: "stats", dataStore: { config: { columns: [] } } },
            { name: "cells", dataStore: { config: { columns: [], regions } } },
        ];
        const resolve = (spatialDataName?: string) =>
            resolveAssociatedElementTable({
                spatialData,
                elementType: "labels",
                elementKey: "cells",
                dataSources,
                spatialDataName,
            });

        expect(resolve("roi_b.zarr")).toMatchObject({
            status: "resolved",
            tableName: "table",
            dataSourceName: "cells",
            regionLink: { regionColumn: "sample_id", regions: ["roi_b"] },
            instanceKey: "instance_id",
        });
        // without knowing which store is on the canvas there is nothing to go on
        expect(resolve(undefined)).toEqual({ status: "none" });
        expect(resolve("elsewhere.zarr")).toEqual({ status: "none" });
    });

    test("ignores the genes datasource the converter also stamps with table provenance", () => {
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "labels" ? [["table", {}]] : [],
        };
        const provenance = { tables: [{ table_name: "table", table_id: "sample.zarr/table" }] };
        const dataSources: DataSourceAssociationCandidate[] = [
            {
                name: "blobs_labels",
                dataStore: {
                    config: { columns: [{ field: "spatialdata_table_id" }], spatialdata_tables: provenance },
                },
            },
            {
                name: "blobs_labels_genes",
                dataStore: { config: { columns: [{ field: "name" }], spatialdata_tables: provenance } },
            },
        ];

        expect(
            resolveAssociatedElementTable({
                spatialData,
                elementType: "labels",
                elementKey: "blobs_labels",
                dataSources,
            }),
        ).toMatchObject({ status: "resolved", dataSourceName: "blobs_labels" });
    });

    test("resolves labels from MDV table_name column metadata", () => {
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "labels" ? [["cell_binned", {}]] : [],
        };
        const dataSources: DataSourceAssociationCandidate[] = [
            {
                name: "cells",
                dataStore: {
                    config: {
                        columns: [
                            {
                                field: "region",
                                values: ["cell_labels"],
                            },
                            {
                                field: "table_name",
                                values: ["cell_binned"],
                            },
                        ],
                    },
                },
            },
        ];

        expect(
            resolveAssociatedElementTable({
                spatialData,
                elementType: "labels",
                elementKey: "cell_labels",
                dataSources,
            }),
        ).toMatchObject({
            status: "resolved",
            tableName: "cell_binned",
            dataSourceName: "cells",
        });
    });

    test("builds feature-id keyed colors and hidden feature ids from row state", () => {
        const featureState = buildAssociatedFeatureStateFromRowMap({
            rowIndexByFeatureId: new Map([
                ["a", 0],
                ["b", 1],
            ]),
            visibleRows: Uint32Array.from([0]),
            rowCount: 2,
            alpha: 123,
            colorForRow: (rowIndex) => (rowIndex === 0 ? [10, 20, 30] : [40, 50, 60]),
        });

        expect(featureState).toEqual({
            fillColorByFeatureId: {
                a: [10, 20, 30, 123],
                b: [40, 50, 60, 123],
            },
            hiddenFeatureIds: ["b"],
        });
    });

    test("fades visible rows outside the emphasised ones, and still hides filtered-out rows", () => {
        const featureState = buildAssociatedFeatureStateFromRowMap({
            rowIndexByFeatureId: new Map([
                ["a", 0],
                ["b", 1],
                ["c", 2],
            ]),
            visibleRows: Uint32Array.from([0, 1]),
            emphasisedRows: Uint32Array.from([0]),
            rowCount: 3,
            alpha: 255,
        });

        expect(featureState?.hiddenFeatureIds).toEqual(["c"]);
        expect(featureState?.fadedFeatureIds).toEqual(["b"]);
    });

    test("preserves explicit feature state while adding table filter state", () => {
        const featureState = buildAssociatedFeatureStateFromRowMap({
            rowIndexByFeatureId: new Map([
                ["a", 0],
                ["b", 1],
            ]),
            visibleRows: Uint32Array.from([1]),
            rowCount: 2,
            alpha: 255,
            baseFeatureState: {
                hiddenFeatureIds: ["manual"],
                fillColorByFeatureId: {
                    manual: [1, 2, 3, 4],
                },
            },
        });

        expect(featureState).toEqual({
            fillColorByFeatureId: {
                manual: [1, 2, 3, 4],
            },
            hiddenFeatureIds: ["manual", "a"],
        });
    });

    test("builds label feature colours from a feature-id row map", () => {
        const featureState = buildAssociatedFeatureStateFromRowMap({
            rowIndexByFeatureId: new Map([
                ["1", 0],
                ["2", 1],
            ]),
            visibleRows: Uint32Array.from([0, 1]),
            rowCount: 2,
            alpha: 255,
            colorForRow: (rowIndex) => (rowIndex === 0 ? [9, 8, 7] : [6, 5, 4]),
        });

        expect(featureState).toEqual({
            fillColorByFeatureId: {
                "1": [9, 8, 7, 255],
                "2": [6, 5, 4, 255],
            },
        });
    });

    test("reports the obs columns the viewer is able to colour by", () => {
        const spatialData = {
            getAssociatedTables: (kind: string): Array<[string, AssociatedTableElementMock]> =>
                kind === "shapes" ? [["cells", { getObsColumnNames: () => ["Leiden", "area"] }]] : [],
        };

        expect(obsColumnNamesForElement(spatialData, "shapes", "cell_circles")).toEqual(new Set(["Leiden", "area"]));
        // This is the routing decision: a gene score or `mdv_cell_id` is in MDV's
        // picker but not in obs, and the viewer cannot read it.
        expect(obsColumnNamesForElement(spatialData, "shapes", "cell_circles")?.has("EPCAM")).toBe(false);
    });

    test("has no answer when the annotating table is absent or ambiguous", () => {
        // Two tables and no table are both "we cannot say which obs applies", and
        // guessing would route a column to a viewer that will fail to read it.
        const ambiguous = {
            getAssociatedTables: (): Array<[string, AssociatedTableElementMock]> => [
                ["a", { getObsColumnNames: () => ["Leiden"] }],
                ["b", { getObsColumnNames: () => ["Leiden"] }],
            ],
        };
        const none = {
            getAssociatedTables: (): Array<[string, AssociatedTableElementMock]> => [],
        };

        expect(obsColumnNamesForElement(ambiguous, "shapes", "cell_circles")).toBeUndefined();
        expect(obsColumnNamesForElement(none, "shapes", "cell_circles")).toBeUndefined();
        expect(obsColumnNamesForElement(undefined, "shapes", "cell_circles")).toBeUndefined();
    });

    test("keeps previous fill colours while a newly selected column is still loading", () => {
        const previous = {
            a: [10, 20, 30, 180] as [number, number, number, number],
        };

        expect(
            withPreservedFillColorsWhileLoading({
                featureState: { hiddenFeatureIds: ["b"] },
                fillColumnName: "Leiden",
                colorReady: false,
                previousFillColorByFeatureId: previous,
            }),
        ).toEqual({
            hiddenFeatureIds: ["b"],
            fillColorByFeatureId: previous,
        });

        expect(
            withPreservedFillColorsWhileLoading({
                featureState: {
                    fillColorByFeatureId: {
                        a: [1, 2, 3, 180],
                    },
                },
                fillColumnName: "Leiden",
                colorReady: true,
                previousFillColorByFeatureId: previous,
            }),
        ).toEqual({
            fillColorByFeatureId: {
                a: [1, 2, 3, 180],
            },
        });
    });
});
