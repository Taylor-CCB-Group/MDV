from __future__ import annotations

import json
import os
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mdvtools.mdvproject import MDVProject


def build_spatial_regions_metadata(
    all_regions: dict[str, dict],
    region_field: str,
    scale: float = 1.0,
) -> dict:
    """Region metadata for one datasource.

    ``scale`` takes the written x/y pixel coordinates into the coordinate system
    the image is drawn in. A SpatialData image scale of 0.325 µm/px belongs here.
    """
    return {
        "position_fields": ["x", "y"],
        "region_field": region_field,
        "default_color": "x",
        "scale_unit": "µm",
        "scale": scale,
        "avivator": {
            "default_channels": [],
            "base_url": "spatial/",
        },
        "all_regions": all_regions,
    }


def set_default_spatial_image_view(
    mdv: "MDVProject",
    template_path: str,
    density: bool,
    emit,
    obs_datasource_name: str = "cells",
    var_datasource_name: str = "genes",
    view_name: str = "default",
    make_default: bool = True,
) -> None:
    regions = mdv.get_datasource_metadata(obs_datasource_name)["regions"]
    for region_name, region_data in regions["all_regions"].items():
        if "spatial" in region_data:
            break
    else:
        raise ValueError("No region with spatial metadata found")

    emit(f"Using region '{region_name}' for view '{view_name}'", verbose_only=True)
    with open(template_path, "r") as f:
        view_str = f.read()
        view_str = view_str.replace('"<SPATIAL_REGION_NAME>"', json.dumps(region_name))
        view_str = view_str.replace('"cells"', '"__OBS_DS__"')
        view_str = view_str.replace('"genes"', '"__VAR_DS__"')
        density_block = (
            json.dumps(
                {
                    "linkedDsName": var_datasource_name,
                    "maxItems": 15,
                    "type": "RowsAsColsQuery",
                }
            )
            if density
            else ""
        )
        view_str = view_str.replace('"<DENSITY_FIELDS>"', density_block)
        view_str = view_str.replace('"__OBS_DS__"', json.dumps(obs_datasource_name))
        view_str = view_str.replace('"__VAR_DS__"', json.dumps(var_datasource_name))
    view = json.loads(view_str)
    # The template's filter column is the converter's region field; other projects name theirs.
    for chart in view["initialCharts"].get(obs_datasource_name, []):
        if isinstance(chart.get("background_filter"), dict):
            chart["background_filter"]["column"] = regions["region_field"]
    mdv.set_view(view_name, view, make_default)


def create_empty_spatial_mdv_project(
    output_folder: str,
    delete_existing: bool,
    region_field: str,
    obs_datasource_name: str = "cells",
    var_datasource_name: str = "genes",
) -> "MDVProject":
    import pandas
    from mdvtools.mdvproject import MDVProject

    mdv = MDVProject(output_folder, delete_existing=delete_existing)

    cells_df = pandas.DataFrame(
        {
            "x": pandas.Series(dtype="float64"),
            "y": pandas.Series(dtype="float64"),
            region_field: pandas.Series(dtype="object"),
        }
    )
    mdv.add_datasource(
        obs_datasource_name,
        cells_df,
        columns=[
            {"name": "x", "field": "x", "datatype": "double"},
            {"name": "y", "field": "y", "datatype": "double"},
            {"name": region_field, "field": region_field, "datatype": "text"},
        ],
        supplied_columns_only=True,
    )

    genes_df = pandas.DataFrame(
        {
            "name": pandas.Series(dtype="object"),
            "object_source": pandas.Series(dtype="object"),
        }
    )
    mdv.add_datasource(
        var_datasource_name,
        genes_df,
        columns=[
            {"name": "name", "field": "name", "datatype": "text"},
            {"name": "object_source", "field": "object_source", "datatype": "multitext", "delimiter": "|"},
        ],
        supplied_columns_only=True,
    )

    return mdv
