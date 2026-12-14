"""Add a Q1 view to an existing TAURUS MDV project.

Question: Where is my gene of interest expressed across cell populations?

Interactive gene selection (RowsAsColsQuery on the cells↔genes ``gs`` link)
drives a UMAP, DotPlot, and Heatmap. Plain-language markdown guides a
non-technical user. Clinical / disease filters are intentionally omitted
(those belong on later question views).

Usage:
  python q1_gene_expression_across_populations.py
  python q1_gene_expression_across_populations.py /path/to/TAURUS_restored
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from mdvtools.charts.dot_plot import DotPlot
from mdvtools.charts.heatmap_plot import HeatmapPlot
from mdvtools.charts.row_chart import RowChart
from mdvtools.charts.scatter_plot import ScatterPlot
from mdvtools.charts.selection_dialog_plot import SelectionDialogPlot
from mdvtools.charts.text_box_plot import TextBox
from mdvtools.mdvproject import MDVProject

VIEW_NAME = "Where is my gene expressed?"
DEFAULT_PROJECT = Path("/app/mdv/TAURUS_restored")

GUIDANCE = """## Where is my gene expressed?

This page shows **where a gene is turned on** across cell types in the TAURUS atlas.

### How to use it

1. In the **right panel**, type a gene symbol (for example `TNF`) and click it to select.
2. The **UMAP** colours by that gene — brighter / warmer areas have higher expression.
3. The **DotPlot** compares expression across major cell types (size ≈ how often it is on; colour ≈ how strong).
4. The **Heatmap** shows the same genes across finer cell groups.
5. Optionally use the **cell type filters** on the left to focus on populations of interest.

You can select **up to 10 genes** to compare a small panel or signature at once. The UMAP colours by the first selected gene.
"""


def gene_query(max_items: int) -> dict[str, Any]:
    return {
        "linkedDsName": "genes",
        "maxItems": max_items,
        "type": "RowsAsColsQuery",
        "subgroupName": "gs",
    }


def with_grid(plot_data: dict[str, Any], gsposition: list[int], gssize: list[int]) -> dict[str, Any]:
    plot_data = dict(plot_data)
    plot_data["gsposition"] = gsposition
    plot_data["gssize"] = gssize
    return plot_data


def build_view() -> dict[str, Any]:
    # --- markdown instructions (full width, top) ---
    text = TextBox(
        title="About this view",
        param=[],
        size=[1200, 180],
        position=[0, 0],
    )
    text.set_text(GUIDANCE)

    # --- filters (left column) ---
    cell_filters = SelectionDialogPlot(
        title="Filter cell types",
        params=["major", "bucket"],
        size=[280, 320],
        position=[0, 200],
    )

    # --- composition ---
    row = RowChart(
        title="Cells per major type",
        param="major",
        size=[280, 280],
        position=[0, 540],
    )
    row.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    row.set_axis_properties("y", {"label": "", "textSize": 13, "tickfont": 10})

    # --- UMAP coloured by selected gene ---
    umap = ScatterPlot(
        title="Gene expression on UMAP",
        params=["UMAP_1", "UMAP_2"],
        size=[480, 420],
        position=[300, 200],
    )
    umap.set_axis_properties(
        "x", {"size": 30, "label": "UMAP 1", "textsize": 13, "tickfont": 10}
    )
    umap.set_axis_properties(
        "y",
        {
            "size": 45,
            "label": "UMAP 2",
            "textsize": 13,
            "tickfont": 10,
            "rotate_labels": False,
        },
    )
    umap.set_color_by(gene_query(1))
    umap.set_color_legend(True, [0, 0])
    umap.set_radius(2)
    umap.set_opacity(0.8)
    umap.plot_data["tooltip"] = {"show": True, "column": gene_query(1)}

    # --- DotPlot by major cell type ---
    dot = DotPlot(
        title="Expression across major cell types",
        params=["major", gene_query(10)],
        size=[480, 420],
        position=[800, 200],
    )
    dot.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    dot.set_axis_properties("y", {"label": "", "textSize": 13, "tickfont": 10})
    dot.set_color_scale(log_scale=False)
    dot.set_color_legend(True, [40, 10])
    dot.set_fraction_legend(True, [0, 0])

    # --- Heatmap by finer bucket ---
    heat = HeatmapPlot(
        title="Expression across cell groups",
        params=["bucket", gene_query(10)],
        size=[980, 360],
        position=[300, 640],
    )
    heat.set_tooltip(True)

    # --- gene picker (right panel) ---
    gene_picker = SelectionDialogPlot(
        title="Search genes",
        params=["gene_symbol"],
        size=[280, 600],
        position=[0, 0],
    )

    cells_charts = [
        with_grid(text.plot_data, [0, 0], [12, 3]),
        with_grid(cell_filters.plot_data, [0, 3], [3, 5]),
        with_grid(row.plot_data, [0, 8], [3, 4]),
        with_grid(umap.plot_data, [3, 3], [5, 5]),
        with_grid(dot.plot_data, [8, 3], [4, 5]),
        with_grid(heat.plot_data, [3, 8], [9, 4]),
    ]
    genes_charts = [
        with_grid(gene_picker.plot_data, [0, 0], [12, 12]),
    ]

    return {
        "dataSources": {
            "cells": {"layout": "gridstack", "panelWidth": 75},
            "genes": {"layout": "gridstack", "panelWidth": 25},
        },
        "initialCharts": {
            "cells": cells_charts,
            "genes": genes_charts,
        },
        "links": [],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "project",
        nargs="?",
        default=str(DEFAULT_PROJECT),
        help=f"Path to MDV project (default: {DEFAULT_PROJECT})",
    )
    args = parser.parse_args()
    project_path = Path(args.project).expanduser().resolve()
    if not (project_path / "datasources.json").exists():
        raise SystemExit(f"Not an MDV project (missing datasources.json): {project_path}")

    project = MDVProject(str(project_path))
    view = build_view()
    project.set_view(VIEW_NAME, view)
    print(f"Wrote view {VIEW_NAME!r} to {project_path}")
    print(json.dumps({"charts": {ds: [c["type"] for c in charts] for ds, charts in view["initialCharts"].items()}}, indent=2))


if __name__ == "__main__":
    main()
