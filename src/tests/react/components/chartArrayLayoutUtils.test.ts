import { describe, expect, test } from "vitest";
import {
    arrangeChartArray,
    CHART_ARRAY_LAYOUT_DEFAULT_SIZING,
    chartArrayCellSize,
    chartArraySizingFor,
    chooseChartArrayGrid,
    estimateGridColumnCount,
    getChartArrayLayoutMode,
    getPreferredGridColumnCount,
} from "../../../react/components/chartArrayLayoutUtils";

const sizing = CHART_ARRAY_LAYOUT_DEFAULT_SIZING;

describe("getChartArrayLayoutMode", () => {
    test("uses single layout for zero or one cell", () => {
        expect(getChartArrayLayoutMode(0)).toBe("single");
        expect(getChartArrayLayoutMode(1)).toBe("single");
    });

    test("uses grid layout for two or more cells", () => {
        expect(getChartArrayLayoutMode(2)).toBe("grid");
        expect(getChartArrayLayoutMode(12)).toBe("grid");
    });
});

describe("getPreferredGridColumnCount", () => {
    test("uses one row when every item can meet the minimum width", () => {
        expect(getPreferredGridColumnCount(4, 1200, sizing)).toBe(4);
    });

    test("wraps to fewer columns when a single-row share would be too narrow", () => {
        expect(getPreferredGridColumnCount(4, 800, sizing)).toBe(2);
        expect(estimateGridColumnCount(800, sizing)).toBe(3);
    });

    test("estimates max column count from min cell width", () => {
        expect(estimateGridColumnCount(500, sizing)).toBe(1);
        expect(estimateGridColumnCount(800, sizing)).toBe(3);
    });
});

describe("chooseChartArrayGrid", () => {
    test("a wide, short panel puts the cells in one row", () => {
        expect(chooseChartArrayGrid(4, 1400, 320, sizing)).toEqual({ columns: 4, fillsViewport: true });
    });

    test("a tall panel stacks two cells rather than splitting it into two tall columns", () => {
        expect(chooseChartArrayGrid(2, 600, 1000, sizing)).toEqual({ columns: 1, fillsViewport: true });
        expect(chooseChartArrayGrid(2, 1000, 600, sizing)).toEqual({ columns: 2, fillsViewport: true });
    });

    test("a square panel makes a grid, not a row of tall columns", () => {
        // one row would be 287px wide and 876px tall
        expect(chooseChartArrayGrid(3, 876, 876, sizing)).toEqual({ columns: 2, fillsViewport: true });
        expect(chooseChartArrayGrid(4, 1200, 1200, sizing)).toEqual({ columns: 2, fillsViewport: true });
    });

    test("prefers no empty slots when the cells come out about the same size", () => {
        // 2 columns: 596 x 392; 3 columns: 394 x 392 with two empty slots
        expect(chooseChartArrayGrid(4, 1200, 792, sizing).columns).toBe(2);
    });

    test("scrolls square cells when they cannot all fit at the minimum size", () => {
        expect(chooseChartArrayGrid(40, 1200, 800, sizing)).toEqual({
            columns: getPreferredGridColumnCount(40, 1200, sizing),
            fillsViewport: false,
        });
        expect(chooseChartArrayGrid(4, 800, 400, sizing).fillsViewport).toBe(false);
    });

    test("no cells, or no width yet, is one column that fills", () => {
        expect(chooseChartArrayGrid(0, 800, 800, sizing)).toEqual({ columns: 1, fillsViewport: true });
        expect(chooseChartArrayGrid(4, 0, 800, sizing)).toEqual({ columns: 1, fillsViewport: true });
    });
});

describe("chartArrayCellSize", () => {
    test("rounds a filling cell down to whole device pixels each way", () => {
        // (1117 - 8) / 2 = 554.5 CSS px, 1109 device px at 2x; (563 - 8) / 2 = 277.5
        const size = chartArrayCellSize(4, { columns: 2, fillsViewport: true }, 1117, 563, 2, sizing);
        expect(size).toEqual({ width: 554.5, height: 277.5 });
        const odd = chartArrayCellSize(3, { columns: 3, fillsViewport: true }, 1000, 600, 1.5, sizing);
        expect(odd.width * 1.5).toBe(Math.floor(((1000 - 16) / 3) * 1.5));
        expect(Number.isInteger(odd.height * 1.5)).toBe(true);
    });

    test("makes a scrolling cell square", () => {
        const size = chartArrayCellSize(9, { columns: 2, fillsViewport: false }, 601, 300, 1, sizing);
        expect(size).toEqual({ width: 296, height: 296 });
    });

    test("treats a missing pixel ratio as 1", () => {
        expect(chartArrayCellSize(2, { columns: 2, fillsViewport: true }, 601, 400, 0, sizing)).toEqual({
            width: 296,
            height: 400,
        });
    });
});

describe("chartArraySizingFor", () => {
    test("takes the gap and smallest cell from the layout, where set", () => {
        expect(chartArraySizingFor(sizing, { gap: 0, min_size: 120 })).toEqual({ ...sizing, gap: 0, minCell: 120 });
        expect(chartArraySizingFor(sizing, null)).toEqual(sizing);
        expect(chartArraySizingFor(sizing, { columns: 3 })).toEqual(sizing);
    });
});

describe("chooseChartArrayGrid with layout options", () => {
    test("fixed columns fill the panel when the rows are tall enough", () => {
        expect(chooseChartArrayGrid(6, 1200, 800, sizing, { columns: 3 })).toEqual({
            columns: 3,
            fillsViewport: true,
        });
    });

    test("fixed columns are no more than the cells", () => {
        expect(chooseChartArrayGrid(2, 1200, 800, sizing, { columns: 5 }).columns).toBe(2);
    });

    test("fixed columns are no more than leave every cell a positive width", () => {
        // 64 columns of 400px with 8px gaps would leave each cell negative
        const layout = { columns: 64, gap: 8 };
        const arrangement = arrangeChartArray(64, 400, 800, 1, sizing, layout);
        expect(arrangement.columns).toBe(45);
        expect(arrangement.cellSize.width).toBeGreaterThan(0);
        expect(arrangement.cellSize.height).toBeGreaterThan(0);
    });

    test("a wide fixed shape that must scroll keeps its height to the smallest cell", () => {
        // one row of 4 would be 294 x 147; two columns are 596 x 298
        const arrangement = arrangeChartArray(4, 1200, 400, 1, sizing, { aspect_ratio: 2 });
        expect(arrangement).toMatchObject({ columns: 2, fillsViewport: false });
        expect(arrangement.cellSize).toEqual({ width: 596, height: 298 });
    });

    test("fixed columns scroll when the rows would be shorter than the smallest cell", () => {
        // 12 rows of one column in 800px are 59px each
        expect(chooseChartArrayGrid(12, 1200, 800, sizing, { columns: 1 })).toEqual({
            columns: 1,
            fillsViewport: false,
        });
    });

    test("fixed narrow columns fill when their rows are at least as tall as the cells are wide", () => {
        // 6 columns of 194px in 1200px; 2 rows of 396px
        expect(chooseChartArrayGrid(12, 1200, 800, sizing, { columns: 6 }).fillsViewport).toBe(true);
    });

    test("fixed columns with a fixed shape fit only when every row does", () => {
        // 3 columns of 394px; square cells, 2 rows: 796px
        expect(chooseChartArrayGrid(6, 1198, 800, sizing, { columns: 3, aspect_ratio: 1 }).fillsViewport).toBe(true);
        expect(chooseChartArrayGrid(9, 1198, 800, sizing, { columns: 3, aspect_ratio: 1 }).fillsViewport).toBe(false);
    });

    test("a fixed shape picks the columns that make the largest cells that fit", () => {
        // wide cells in a tall panel stack; in a wide one they make a row
        expect(chooseChartArrayGrid(3, 800, 1200, sizing, { aspect_ratio: 2 }).columns).toBe(1);
        expect(chooseChartArrayGrid(3, 2400, 400, sizing, { aspect_ratio: 1 }).columns).toBe(3);
    });

    test("a fixed shape scrolls when the cells cannot fit at the smallest size", () => {
        expect(chooseChartArrayGrid(40, 1200, 800, sizing, { aspect_ratio: 1 }).fillsViewport).toBe(false);
    });

    test("a smaller smallest cell lets more cells fit without scrolling", () => {
        // 4 x 4 cells of 294 x 194px
        expect(chooseChartArrayGrid(16, 1200, 800, sizing).fillsViewport).toBe(false);
        const small = chartArraySizingFor(sizing, { min_size: 150 });
        expect(chooseChartArrayGrid(16, 1200, 800, small)).toEqual({ columns: 4, fillsViewport: true });
    });
});

describe("chartArrayCellSize with a fixed shape", () => {
    test("a fitting cell is as large as fits both ways, keeping its shape", () => {
        // one row of 3 in 2400 x 400: 533.3 x 400px, rounded down from the width
        const size = chartArrayCellSize(3, { columns: 3, fillsViewport: true }, 2400, 400, 1, sizing, {
            aspect_ratio: 4 / 3,
        });
        expect(size).toEqual({ width: 533, height: 399 });
    });

    test("a scrolling cell is its share of the width, keeping its shape", () => {
        const size = chartArrayCellSize(9, { columns: 2, fillsViewport: false }, 608, 300, 1, sizing, {
            aspect_ratio: 2,
        });
        expect(size).toEqual({ width: 300, height: 150 });
    });
});

describe("arrangeChartArray", () => {
    test("applies the layout's gap and reports the rows", () => {
        const arrangement = arrangeChartArray(6, 1200, 800, 1, sizing, { columns: 3, gap: 0 });
        expect(arrangement).toEqual({
            columns: 3,
            rows: 2,
            fillsViewport: true,
            cellSize: { width: 400, height: 400 },
        });
    });

    test("chooses as if no scrollbar took any width, and sizes the cells to the width left", () => {
        // one column of six wide cells: 183 wide they overflow, the 168 a scrollbar leaves they fit
        const layout = { columns: 1, aspect_ratio: 16 / 9, min_size: 120, gap: 4 };
        expect(arrangeChartArray(6, 183, 588, 1, sizing, layout).fillsViewport).toBe(false);
        expect(arrangeChartArray(6, 168, 588, 1, sizing, layout).fillsViewport).toBe(true);
        const withScrollbar = arrangeChartArray(6, 168, 588, 1, sizing, layout, 15);
        expect(withScrollbar.fillsViewport).toBe(false);
        expect(withScrollbar.cellSize).toEqual({ width: 168, height: 94 });
    });

    test("has no more columns than the width the scrollbar leaves has room for", () => {
        // 47 columns fit 415 wide, but leave cells less than a pixel of the 400 there is
        const arrangement = arrangeChartArray(64, 400, 8, 1, sizing, { columns: 64, gap: 8 }, 15);
        expect(arrangement.columns).toBe(45);
        expect(arrangement.cellSize).toEqual({ width: 1, height: 1 });
    });

    test("rechecks whether the cells fit once the width without the scrollbar costs them a column", () => {
        // two columns fit 75 wide; the 60 there is takes one, and two rows don't fit
        const tall = arrangeChartArray(2, 60, 55, 1, sizing, { columns: 2, gap: 64, aspect_ratio: 0.1 }, 15);
        expect(tall).toMatchObject({ columns: 1, fillsViewport: false, cellSize: { width: 60, height: 600 } });
        const square = arrangeChartArray(10, 575, 40, 1, sizing, { columns: 10, gap: 64, aspect_ratio: 1 }, 15);
        expect(square).toMatchObject({ columns: 9, fillsViewport: false, cellSize: { width: 7, height: 7 } });
    });
});
