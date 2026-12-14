"""Add a Q2 view to an existing TAURUS MDV project.

Question: Is the expression different between disease stages / patient
groups / tissue types?

Interactive gene selection (RowsAsColsQuery on the cells↔genes ``gs`` link)
drives box plots and a DotPlot/Heatmap across Disease, biopsy Site, and
Inflammation. Plain-language markdown guides a non-technical user.
Cell-population exploration belongs on the Q1 view.

Usage:
  python q2_expression_by_disease_tissue.py
  python q2_expression_by_disease_tissue.py /path/to/TAURUS_restored
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from mdvtools.charts.box_plot import BoxPlot
from mdvtools.charts.dot_plot import DotPlot
from mdvtools.charts.heatmap_plot import HeatmapPlot
from mdvtools.charts.row_chart import RowChart
from mdvtools.charts.selection_dialog_plot import SelectionDialogPlot
from mdvtools.charts.text_box_plot import TextBox
from mdvtools.mdvproject import MDVProject

VIEW_NAME = "Is expression different by disease or tissue?"
DEFAULT_PROJECT = Path("/app/mdv/TAURUS_restored")

GUIDANCE = """## Is expression different by disease or tissue?

This page compares **how strongly a gene is expressed** across disease groups, biopsy sites (tissue), and inflammation status in the TAURUS atlas.

### How to use it

1. In the **right panel**, type a gene symbol (for example `TNF`) and click it to select.
2. Compare the **box plots**: Disease (CD / UC / Healthy), Site (biopsy location), and Inflammation.
3. Use the **DotPlot** or **Heatmap** to compare several genes at once (a small panel or signature).
4. Optionally filter on the left — for example pick one major cell type first, so disease differences are not mixed across unrelated cells.
5. Patient ID is available as a filter if you need to check a specific donor.

Tips: taller boxes / higher medians mean higher expression in that group. Overlapping boxes often mean little difference.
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


def make_box(title: str, category: str) -> BoxPlot:
    plot = BoxPlot(
        title=title,
        params=[category, gene_query(1)],
        size=[400, 320],
        position=[0, 0],
    )
    plot.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    plot.set_axis_properties("y", {"label": "Expression", "textSize": 13, "tickfont": 10})
    plot.set_tooltip(False)
    return plot


def build_view() -> dict[str, Any]:
    text = TextBox(
        title="About this view",
        param=[],
        size=[1200, 180],
        position=[0, 0],
    )
    text.set_text(GUIDANCE)

    filters = SelectionDialogPlot(
        title="Filter groups",
        params=[
            "Disease",
            "Site",
            "Inflammation",
            "Remission_status",
            "major",
            "Patient",
        ],
        size=[280, 420],
        position=[0, 200],
    )

    row_disease = RowChart(
        title="Cells by disease",
        param="Disease",
        size=[280, 200],
        position=[0, 640],
    )
    row_disease.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    row_disease.set_axis_properties("y", {"label": "", "textSize": 13, "tickfont": 10})

    row_site = RowChart(
        title="Cells by biopsy site",
        param="Site",
        size=[280, 200],
        position=[0, 860],
    )
    row_site.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    row_site.set_axis_properties("y", {"label": "", "textSize": 13, "tickfont": 10})

    box_disease = make_box("Expression by disease", "Disease")
    box_site = make_box("Expression by biopsy site", "Site")
    box_inflam = make_box("Expression by inflammation", "Inflammation")

    dot = DotPlot(
        title="Multi-gene comparison by disease",
        params=["Disease", gene_query(10)],
        size=[480, 360],
        position=[300, 640],
    )
    dot.set_axis_properties("x", {"label": "", "textSize": 13, "tickfont": 10})
    dot.set_axis_properties("y", {"label": "", "textSize": 13, "tickfont": 10})
    dot.set_color_scale(log_scale=False)
    dot.set_color_legend(True, [40, 10])
    dot.set_fraction_legend(True, [0, 0])

    heat = HeatmapPlot(
        title="Multi-gene comparison by tissue (ileum vs colon)",
        params=["Ileum_vs_Colon", gene_query(10)],
        size=[480, 360],
        position=[800, 640],
    )
    heat.set_tooltip(True)

    gene_picker = SelectionDialogPlot(
        title="Search genes",
        params=["gene_symbol"],
        size=[280, 600],
        position=[0, 0],
    )

    cells_charts = [
        with_grid(text.plot_data, [0, 0], [12, 3]),
        with_grid(filters.plot_data, [0, 3], [3, 6]),
        with_grid(row_disease.plot_data, [0, 9], [3, 3]),
        with_grid(box_disease.plot_data, [3, 3], [3, 5]),
        with_grid(box_site.plot_data, [6, 3], [3, 5]),
        with_grid(box_inflam.plot_data, [9, 3], [3, 5]),
        with_grid(dot.plot_data, [3, 8], [5, 4]),
        with_grid(heat.plot_data, [8, 8], [4, 4]),
        with_grid(row_site.plot_data, [0, 12], [3, 3]),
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
    print(
        json.dumps(
            {
                "charts": {
                    ds: [c["type"] for c in charts]
                    for ds, charts in view["initialCharts"].items()
                }
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
