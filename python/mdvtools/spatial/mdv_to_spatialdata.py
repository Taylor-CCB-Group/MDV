"""Export an MDV project to one SpatialData store per image region.

Each store has the same element names: ``images/morphology``,
``shapes/cell_boundaries``, and ``tables/table``. Marker column groups become
the table's variables and layers. Image channels are pyramided until the
longest side of the coarsest level is at most 1024 px.

``export_converted_project`` writes those stores into a new MDV project whose
marker columns are a ``markers`` datasource. Other datasources are copied as
they are. Views can be copied, with rows-as-columns fields in cell charts; Viv
charts are not converted.
"""

from __future__ import annotations

import json
import os
import re
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from mdvtools.mdvproject import MDVProject

IMAGE_NAME = "morphology"
SHAPES_NAME = "cell_boundaries"
TABLE_NAME = "table"
REGION_KEY = "region"
INSTANCE_KEY = "cell_id"
OBJECT_ID_FIELD = "Object Id"
SEGMENTATION_PARTS = "segmentation_parts"
PRIMARY_LAYER_NAME = "log2"
MARKERS_DATASOURCE = "markers"
MARKERS_NAME_COLUMN = "name"
SPATIAL_VIEW_NAME = "Spatial"
SPATIAL_CHART_TYPE = "SpatialDataMdvRegionReact"
_NUMERIC_SUFFIX = re.compile(r"^[0-9]+$")
_WHOLE_NUMBER_TOLERANCE = 1e-3


@dataclass(frozen=True)
class ColumnLayout:
    """How datasource columns land in one AnnData table."""

    var_names: list[str]
    layers: dict[str, list[str]]
    primary_layer: str
    obsm: dict[str, list[str]]
    obs_columns: list[str]


def parse_channel_renames(pairs: Sequence[str]) -> dict[str, str]:
    """Parse ``OLD=NEW`` channel rename pairs. Later pairs do not override earlier ones."""
    renames: dict[str, str] = {}
    for pair in pairs:
        if pair.count("=") != 1:
            raise ValueError(f"Channel rename must be OLD=NEW, got {pair!r}")
        old, new = (part.strip() for part in pair.split("=", 1))
        if not old or not new:
            raise ValueError(f"Channel rename must be OLD=NEW, got {pair!r}")
        if old in renames:
            raise ValueError(f"Duplicate channel rename for {old!r}")
        renames[old] = new
    return renames


def export_mdv_to_spatialdata(
    project_dir: str | Path,
    output_dir: str | Path,
    *,
    datasource: str = "cells",
    channel_renames: Mapping[str, str] | None = None,
    segmentation_parts: bool = False,
    regions: Sequence[str] | None = None,
    skip_existing: bool = False,
    omit_missing_images: bool = False,
) -> list[Path]:
    """Write one SpatialData zarr per region in ``datasource``.

    ``channel_renames`` maps image channel names (for example ``DAPI_FINAL`` to
    ``DAPI``) before the image is written. Table variable names are unchanged.
    A relative region ``json`` path is joined to the project directory. A path
    that does not exist raises ``FileNotFoundError``.

    ``regions`` limits the export to those regions, in the datasource's order.
    Each store is written beside its destination and renamed into place, so a
    store that exists is complete. ``skip_existing`` leaves those alone, which
    resumes an interrupted export; otherwise an existing store is an error.
    Every region's files are checked before any store is written, and all
    missing ones are reported together. With ``omit_missing_images`` a region
    whose image file is missing gets a store with shapes and a table only.
    Returns the stores written by this call.
    """
    project_path = Path(project_dir)
    destination_root = Path(output_dir)
    renames = dict(channel_renames or {})
    project = MDVProject(str(project_path))
    metadata = project.get_datasource_metadata(datasource)
    region_metadata, selected = _source_regions(metadata, datasource, regions)
    all_regions: dict[str, Any] = region_metadata["all_regions"]
    pending = [name for name in selected if not (destination_root / f"{name}.zarr").exists()]
    if not skip_existing and len(pending) != len(selected):
        existing = next(name for name in selected if name not in pending)
        raise FileExistsError(f"SpatialData store already exists: {destination_root / f'{existing}.zarr'}")
    for region_name in selected:
        if region_name not in pending:
            print(f"Skipped {destination_root / f'{region_name}.zarr'} (exists)", flush=True)
    if not pending:
        return []
    _check_region_files(project_path, region_metadata, pending, omit_missing_images=omit_missing_images)

    position_fields = [str(field) for field in region_metadata["position_fields"]]
    region_field = str(region_metadata["region_field"])
    project_scale = float(region_metadata.get("scale", 1.0))
    frame = project.get_datasource_as_dataframe(datasource)
    layout = classify_columns(
        frame,
        list(metadata.get("columnGroups") or []),
        position_fields,
    )

    destination_root.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for index, region_name in enumerate(pending, start=1):
        destination = destination_root / f"{region_name}.zarr"
        partial = destination_root / f".{region_name}.zarr.partial"
        if partial.exists():
            # Left by an interrupted run of this exporter; never a finished store.
            shutil.rmtree(partial)
        _write_region(
            project_path,
            partial,
            frame,
            layout,
            region_metadata,
            region_name,
            all_regions[region_name],
            region_field=region_field,
            project_scale=project_scale,
            channel_renames=renames,
            segmentation_parts=segmentation_parts,
            omit_missing_image=omit_missing_images,
        )
        os.replace(partial, destination)
        written.append(destination)
        print(f"Wrote {destination} ({index}/{len(pending)})", flush=True)
    return written


def export_converted_project(
    project_dir: str | Path,
    output_dir: str | Path,
    *,
    datasource: str = "cells",
    markers_datasource: str = MARKERS_DATASOURCE,
    channel_renames: Mapping[str, str] | None = None,
    segmentation_parts: bool = False,
    regions: Sequence[str] | None = None,
    resume: bool = False,
    copy_views: bool = True,
    omit_missing_images: bool = False,
) -> Path:
    """Write an MDV project whose marker columns are a ``markers`` datasource.

    SpatialData stores are written under ``output_dir/spatial``, one zarr per
    region. The cell table keeps its other columns and gains ``cell_id``, the
    tables' instance key, so its rows join to table rows by value rather than
    by order (the tables are sorted by cell id). Each marker layer is a
    rows-as-columns subgroup. Other datasources are copied as they are, with
    their links and image sets. ``images`` and ``json`` are symlinked from the
    source project. Segmentation and image files outside those directories are
    linked too.

    With ``copy_views``, views are copied and marker fields such as
    ``log2_CD3`` in cell charts become link fields; Viv charts are not
    converted. A ``Spatial`` view with one SpatialData chart is always added,
    and is the default when no copied view is.

    ``regions`` limits which stores are written. A region gets
    ``spatial`` metadata, which is what SpatialData charts read, only once its
    store exists. ``resume`` continues an export whose project was written but
    whose stores were not all finished: it writes only the missing stores.
    """
    source_path = Path(project_dir)
    output_path = Path(output_dir)
    if markers_datasource == datasource:
        raise ValueError("The markers datasource must be a different name from the cell datasource")
    if resume:
        if not (output_path / "datasources.json").is_file():
            raise FileNotFoundError(f"Nothing to resume: {output_path} is not an MDV project")
        project = MDVProject(str(output_path))
    else:
        if output_path.exists() and any(output_path.iterdir()):
            raise FileExistsError(f"Output project already exists: {output_path}")
        # Check the regions before writing the project, so a bad selection or a missing
        # file leaves no output behind to block the next attempt.
        region_metadata, selected = _source_regions(
            MDVProject(str(source_path)).get_datasource_metadata(datasource), datasource, regions
        )
        _check_region_files(source_path, region_metadata, selected, omit_missing_images=omit_missing_images)
        project = _write_converted_project(
            source_path,
            output_path,
            datasource=datasource,
            markers_datasource=markers_datasource,
            copy_views=copy_views,
        )

    export_mdv_to_spatialdata(
        source_path,
        output_path / "spatial",
        datasource=datasource,
        channel_renames=channel_renames,
        segmentation_parts=segmentation_parts,
        regions=regions,
        skip_existing=resume,
        omit_missing_images=omit_missing_images,
    )
    _mark_spatial_regions(project, datasource, output_path / "spatial")
    if not _has_spatial_chart(project.views or {}, datasource):
        _add_spatial_view(project, datasource, markers_datasource)
    return output_path


def _write_converted_project(
    source_path: Path,
    output_path: Path,
    *,
    datasource: str,
    markers_datasource: str,
    copy_views: bool,
) -> MDVProject:
    """Everything in a converted project except its SpatialData stores."""
    source = MDVProject(str(source_path))
    metadata = source.get_datasource_metadata(datasource)
    regions = metadata.get("regions")
    if not isinstance(regions, dict) or not regions.get("all_regions"):
        raise ValueError(f"Datasource {datasource!r} has no regions")
    others = [name for name in source.get_datasource_names() if name != datasource]
    if markers_datasource in others:
        raise ValueError(
            f"The project already has a datasource named {markers_datasource!r}; choose another markers name"
        )
    position_fields = [str(field) for field in regions["position_fields"]]
    frame = source.get_datasource_as_dataframe(datasource)
    column_groups = list(metadata.get("columnGroups") or [])
    layout = classify_columns(frame, column_groups, position_fields)
    # classify_columns refuses a kept column of this name, but not one it consumed (a position field)
    if INSTANCE_KEY in frame.columns:
        raise ValueError(f"Column {INSTANCE_KEY!r} clashes with the join key the converted datasource gains")
    instance_ids = _instance_ids(frame[OBJECT_ID_FIELD].tolist())

    project = MDVProject(str(output_path), delete_existing=False)
    kept = _columns_except_markers(frame, layout)
    cells = frame.loc[:, kept].copy()
    cells[INSTANCE_KEY] = instance_ids
    project.add_datasource(datasource, cells, add_to_view=None)
    for name, columns in _groups_among(column_groups, set(kept)):
        project.set_column_group(datasource, name, columns)
    _attach_regions(project, datasource, regions)
    _symlink_project_dir(source_path, output_path, "images")
    _symlink_project_dir(source_path, output_path, "json")
    _link_referenced_assets(source_path, output_path, project, datasource)
    _copy_datasources(source, project, others)
    _carry_links(metadata, project, datasource, set(others))

    markers = pd.DataFrame({MARKERS_NAME_COLUMN: layout.var_names})
    project.add_datasource(markers_datasource, markers, add_to_view=None)
    project.add_rows_as_columns_link(datasource, markers_datasource, MARKERS_NAME_COLUMN, markers_datasource)
    for layer, columns in layout.layers.items():
        project.add_rows_as_columns_subgroup(
            datasource,
            markers_datasource,
            layer,
            _matrix(frame, columns),
            sparse=False,
        )
    if copy_views:
        _copy_views(source, project, datasource, expression_field_map(layout))
    return project


def expression_field(layer: str, marker: str, index: int) -> str:
    """Rows-as-columns field string, ``layer|marker (layer)|index``."""
    return f"{layer}|{marker} ({layer})|{index}"


def expression_field_map(layout: ColumnLayout) -> dict[str, str]:
    """Map each flat marker column (``log2_CD3``) to its rows-as-columns field."""
    mapping: dict[str, str] = {}
    for layer, columns in layout.layers.items():
        for index, column in enumerate(columns):
            mapping[column] = expression_field(layer, layout.var_names[index], index)
    return mapping


def rewrite_expression_fields(value: Any, mapping: Mapping[str, str]) -> Any:
    """Replace marker column names anywhere they appear as a whole string in ``value``."""
    if isinstance(value, str):
        return mapping.get(value, value)
    if isinstance(value, list):
        return [rewrite_expression_fields(item, mapping) for item in value]
    if isinstance(value, dict):
        return {key: rewrite_expression_fields(item, mapping) for key, item in value.items()}
    return value


def classify_columns(
    frame: pd.DataFrame,
    column_groups: Sequence[Mapping[str, object]],
    position_fields: Sequence[str],
) -> ColumnLayout:
    """Split columns into marker layers, embeddings, and observation columns.

    Marker groups are column groups whose columns are ``{group}_{marker}`` and
    whose markers are not plain integers. Every marker group must name the same
    set of markers. ``log2`` is the primary matrix when that group exists.
    Integer suffixes (``X_pca_1``) become ``obsm``. ``position_fields`` become
    ``obsm['spatial']``. A group named ``spatial`` is the same coordinates when
    its values match ``position_fields``, and stays in ``obs`` when they do not.
    """
    fields = [str(field) for field in position_fields]
    if len(fields) != 2:
        raise ValueError("regions.position_fields must be two columns, x then y")
    missing = [field for field in fields if field not in frame.columns]
    if missing:
        raise ValueError(f"Position fields missing from the datasource: {', '.join(missing)}")
    if OBJECT_ID_FIELD not in frame.columns:
        raise ValueError(f"Datasource has no {OBJECT_ID_FIELD!r} column")

    consumed = set(fields)
    obsm: dict[str, list[str]] = {"spatial": list(fields)}
    marker_groups: list[tuple[str, list[str], list[str]]] = []

    for group in column_groups:
        name = str(group["name"])
        raw_columns = group.get("columns")
        if isinstance(raw_columns, str) or not isinstance(raw_columns, Sequence):
            raise ValueError(f"Column group {name!r} has no columns list")
        group_columns = [str(column) for column in raw_columns]
        if not group_columns:
            continue
        if name == "spatial" or group_columns == fields:
            if _columns_match(frame, group_columns, fields):
                consumed.update(group_columns)
            continue
        suffixes = _group_suffixes(name, group_columns)
        if suffixes is None:
            continue
        if all(_NUMERIC_SUFFIX.fullmatch(suffix) for suffix in suffixes):
            ordered = [
                column
                for _suffix, column in sorted(zip(suffixes, group_columns), key=lambda item: int(item[0]))
            ]
            _claim(consumed, ordered, name)
            obsm[name] = ordered
            continue
        if any(_NUMERIC_SUFFIX.fullmatch(suffix) for suffix in suffixes):
            continue
        if len(suffixes) != len(set(suffixes)):
            raise ValueError(f"Column group {name!r} repeats a marker")
        marker_groups.append((name, suffixes, group_columns))

    if not marker_groups:
        raise ValueError("No marker column groups found")

    var_names = marker_groups[0][1]
    var_set = set(var_names)
    layers: dict[str, list[str]] = {}
    for name, suffixes, group_columns in marker_groups:
        if set(suffixes) != var_set:
            raise ValueError(
                "Marker column groups do not share a marker set: "
                f"{marker_groups[0][0]} ({', '.join(var_names)}), "
                f"{name} ({', '.join(suffixes)})"
            )
        by_marker = dict(zip(suffixes, group_columns))
        ordered = [by_marker[marker] for marker in var_names]
        _claim(consumed, ordered, name)
        layers[name] = ordered

    consumed.add(OBJECT_ID_FIELD)
    obs_columns: list[str] = []
    for column in frame.columns:
        if column in consumed:
            continue
        if column in {INSTANCE_KEY, REGION_KEY}:
            raise ValueError(
                f"Column {column!r} clashes with the table annotation column of the same name"
            )
        obs_columns.append(str(column))

    primary = PRIMARY_LAYER_NAME if PRIMARY_LAYER_NAME in layers else marker_groups[0][0]
    return ColumnLayout(var_names, layers, primary, obsm, obs_columns)


def _write_region(
    project_path: Path,
    destination: Path,
    frame: pd.DataFrame,
    layout: ColumnLayout,
    regions: Mapping[str, object],
    region_name: str,
    region: Mapping[str, object],
    *,
    region_field: str,
    project_scale: float,
    channel_renames: Mapping[str, str],
    segmentation_parts: bool,
    omit_missing_image: bool = False,
) -> None:
    from spatialdata import SpatialData
    from spatialdata.models import Image2DModel, ShapesModel, TableModel
    from spatialdata_js_util import ensure_pyramids

    json_path = resolve_project_file(project_path, _region_json(region_name, region))
    try:
        image_path: Path | None = resolve_project_file(project_path, _region_image(regions, region_name, region))
    except FileNotFoundError:
        if not omit_missing_image:
            raise
        image_path = None
        print(f"Region {region_name!r} has no image file; its store has shapes and a table only", flush=True)
    region_rows = frame.loc[frame[region_field].astype(str) == region_name].copy()
    if region_rows.empty:
        raise ValueError(f"Region {region_name!r} has no cells in {region_field!r}")
    cell_ids = _cell_ids(region_rows[OBJECT_ID_FIELD], region_name)
    order = np.argsort(cell_ids, kind="mergesort")
    cell_ids = cell_ids[order]
    region_rows = region_rows.iloc[order]
    polygons = _read_segmentation(json_path)
    _check_id_join(region_name, cell_ids, polygons)
    part_counts = [polygons[int(cell_id)].parts for cell_id in cell_ids]

    images: dict[str, Any] = {}
    scale_x = scale_y = project_scale
    if image_path is not None:
        image = _read_morphology(image_path)
        scale_x = image.scale_x if image.scale_x is not None else project_scale
        scale_y = image.scale_y if image.scale_y is not None else project_scale
        channel_names = _rename_channels(image.channel_names, channel_renames, image_path)
        images[IMAGE_NAME] = Image2DModel.parse(
            image.array,
            dims=("c", "y", "x"),
            c_coords=channel_names,
            transformations=_pixel_scale(scale_x, scale_y),
        )
    shapes = ShapesModel.parse(_shapes_frame(cell_ids, polygons), transformations=_pixel_scale(scale_x, scale_y))
    table = TableModel.parse(
        _region_table(
            region_rows,
            layout,
            cell_ids,
            part_counts,
            segmentation_parts=segmentation_parts,
        ),
        region=SHAPES_NAME,
        region_key=REGION_KEY,
        instance_key=INSTANCE_KEY,
    )
    spatial = SpatialData(
        images=images,
        shapes={SHAPES_NAME: shapes},
        tables={TABLE_NAME: table},
    )
    if images:
        ensure_pyramids(spatial, image_keys=[IMAGE_NAME])
    # One channel plane is one chunk. A synchronous scheduler keeps a single plane in memory.
    import dask.config

    with dask.config.set(scheduler="synchronous"):
        spatial.write(destination)


def resolve_project_file(project_dir: Path, raw: str) -> Path:
    """Resolve ``raw`` against the project when it is relative, and require the file."""
    path = Path(raw)
    resolved = path if path.is_absolute() else project_dir / path
    if not resolved.is_file():
        raise FileNotFoundError(f"Project file not found: {resolved}")
    return resolved


@dataclass(frozen=True)
class _Morphology:
    array: Any
    channel_names: list[str]
    scale_x: float | None
    scale_y: float | None


def _read_morphology(path: Path) -> _Morphology:
    """Read an OME-TIFF as a lazy ``(c, y, x)`` array.

    tifffile's zarr store does not import against the zarr installed here, so
    each channel plane is a delayed read of that page.
    """
    import dask.array as da
    import tifffile

    with tifffile.TiffFile(path) as tiff:
        series = tiff.series[0]
        axes = series.axes.upper()
        sizes = dict(zip(axes, (int(size) for size in series.shape)))
        for axis in ("T", "Z"):
            if sizes.get(axis, 1) != 1:
                raise ValueError(
                    f"{path} has {axis} size {sizes[axis]}; only a single 2D plane is supported"
                )
        if "Y" not in sizes or "X" not in sizes:
            raise ValueError(f"{path} series axes {series.axes!r} have no Y and X")
        n_channels = sizes.get("C", 1)
        height = sizes["Y"]
        width = sizes["X"]
        series_pages = series.pages
        if series_pages is None:
            raise ValueError(f"{path} has no TIFF pages")
        pages = [page for page in series_pages if page is not None]
        if len(pages) != len(series_pages):
            raise ValueError(f"{path} has a missing TIFF page")
        page_shapes = [tuple(int(dim) for dim in page.shape) for page in pages]
        dtype = np.dtype(series.dtype)
        channel_names, scale_x, scale_y = _ome_image_metadata(tiff.ome_metadata, n_channels, path)

    path_str = str(path)
    if len(pages) == n_channels and all(shape == (height, width) for shape in page_shapes):
        planes = [
            da.from_delayed(
                _delayed_page(path_str, index),
                shape=(height, width),
                dtype=dtype,
            )
            for index in range(n_channels)
        ]
    elif len(pages) == 1 and page_shapes[0] == (n_channels, height, width):
        planes = [
            da.from_delayed(
                _delayed_channel(path_str, index),
                shape=(height, width),
                dtype=dtype,
            )
            for index in range(n_channels)
        ]
    else:
        raise ValueError(
            f"Cannot read {path} as (c, y, x); series axes {axes} shape {_series_shape_text(sizes)}, "
            f"{len(pages)} pages"
        )
    return _Morphology(da.stack(planes, axis=0), channel_names, scale_x, scale_y)


def _series_shape_text(sizes: Mapping[str, int]) -> str:
    return "(" + ", ".join(f"{axis}={size}" for axis, size in sizes.items()) + ")"


def _read_series_page(path: str, page_index: int) -> np.ndarray:
    import tifffile

    with tifffile.TiffFile(path) as tiff:
        pages = tiff.series[0].pages
        if pages is None:
            raise ValueError(f"{path} has no TIFF pages")
        page = pages[page_index]
        if page is None:
            raise ValueError(f"{path} is missing page {page_index}")
        return np.asarray(page.asarray())


def _delayed_page(path: str, page_index: int):
    from dask.delayed import delayed

    @delayed
    def read() -> np.ndarray:
        array = _read_series_page(path, page_index)
        if array.ndim != 2:
            raise ValueError(f"Expected a 2D plane from {path} page {page_index}, got shape {array.shape}")
        return array

    return read()


def _delayed_channel(path: str, channel_index: int):
    from dask.delayed import delayed

    @delayed
    def read() -> np.ndarray:
        array = _read_series_page(path, 0)
        if array.ndim != 3:
            raise ValueError(f"Expected a channel stack from {path}, got shape {array.shape}")
        return array[channel_index]

    return read()


def _ome_image_metadata(
    ome_xml: str | None,
    n_channels: int,
    path: Path,
) -> tuple[list[str], float | None, float | None]:
    if not ome_xml:
        return [f"channel_{index}" for index in range(n_channels)], None, None
    import xml.etree.ElementTree as ET

    root = ET.fromstring(ome_xml)
    namespace = root.tag[root.tag.find("{") + 1 : root.tag.find("}")] if root.tag.startswith("{") else ""
    prefix = f"{{{namespace}}}" if namespace else ""
    pixels = root.find(f".//{prefix}Pixels")
    channels = [] if pixels is None else list(pixels.findall(f"{prefix}Channel"))
    names = [channel.attrib.get("Name", f"channel_{index}") for index, channel in enumerate(channels)]
    if len(names) != n_channels:
        raise ValueError(
            f"{path} OME metadata lists {len(names)} channels and the image has {n_channels}"
        )
    scale_x = _optional_float(None if pixels is None else pixels.attrib.get("PhysicalSizeX"))
    scale_y = _optional_float(None if pixels is None else pixels.attrib.get("PhysicalSizeY"))
    if scale_x is None:
        scale_x = scale_y
    elif scale_y is None:
        scale_y = scale_x
    return names, scale_x, scale_y


def _optional_float(value: str | None) -> float | None:
    if value is None or value == "":
        return None
    return float(value)


def _rename_channels(names: list[str], renames: Mapping[str, str], path: Path) -> list[str]:
    missing = [old for old in renames if old not in names]
    if missing:
        raise ValueError(
            f"{path} has no channel {missing[0]!r} to rename. Channels: {', '.join(names)}"
        )
    renamed = [renames.get(name, name) for name in names]
    if len(set(renamed)) != len(renamed):
        raise ValueError(f"Channel names are not unique after renaming {path}: {renamed}")
    return renamed


def _pixel_scale(scale_x: float, scale_y: float) -> dict[str, Any]:
    from spatialdata.transformations import Scale

    if scale_x <= 0 or scale_y <= 0:
        raise ValueError(f"Pixel scale must be positive, got x={scale_x}, y={scale_y}")
    # Declared as Any values so the dict matches Image2DModel's transformation mapping.
    transforms: dict[str, Any] = {"global": Scale([scale_x, scale_y], axes=("x", "y"))}
    return transforms


def _shapes_frame(cell_ids: np.ndarray, polygons: Mapping[int, _CellBoundary]):
    import geopandas as gpd

    instance_ids = [str(int(cell_id)) for cell_id in cell_ids]
    geometries = [polygons[int(cell_id)].geometry for cell_id in cell_ids]
    return gpd.GeoDataFrame({"geometry": geometries}, index=pd.Index(instance_ids))


def _region_table(
    frame: pd.DataFrame,
    layout: ColumnLayout,
    cell_ids: np.ndarray,
    part_counts: Sequence[int],
    *,
    segmentation_parts: bool,
):
    from anndata import AnnData

    instance_ids = [str(int(cell_id)) for cell_id in cell_ids]
    obs = frame.loc[:, layout.obs_columns].copy()
    for column in obs.columns:
        if obs[column].dtype == object:
            obs[column] = obs[column].astype(str)
    obs.insert(0, REGION_KEY, pd.Categorical([SHAPES_NAME] * len(obs)))
    obs.insert(0, INSTANCE_KEY, instance_ids)
    if segmentation_parts:
        if SEGMENTATION_PARTS in obs.columns:
            raise ValueError(
                f"Column {SEGMENTATION_PARTS!r} clashes with the table annotation column of the same name"
            )
        obs.insert(2, SEGMENTATION_PARTS, np.asarray(part_counts, dtype=np.int32))
    obs.index = pd.Index(instance_ids)
    table = AnnData(
        X=_matrix(frame, layout.layers[layout.primary_layer]),
        obs=obs,
        var=pd.DataFrame(index=pd.Index(layout.var_names, dtype=str)),
        layers={name: _matrix(frame, columns) for name, columns in layout.layers.items()},
    )
    for name, columns in layout.obsm.items():
        table.obsm[name] = _matrix(frame, columns)
    return table


def _matrix(frame: pd.DataFrame, columns: Sequence[str]) -> np.ndarray:
    array = frame.loc[:, list(columns)].to_numpy(dtype=np.float32, copy=True)
    if array.ndim == 1:
        return array.reshape(-1, 1)
    return array


@dataclass(frozen=True)
class _CellBoundary:
    geometry: object
    parts: int


def _read_segmentation(path: Path) -> dict[int, _CellBoundary]:
    """Read cell polygons. Features that share a DN become one MultiPolygon.

    Traced outlines can self-intersect. Such a piece is repaired with
    ``make_valid``, and pieces that overlap are merged with a union, so every
    boundary written is valid; the number repaired is printed.
    """
    from shapely.geometry import MultiPolygon, Polygon, shape
    from shapely.ops import unary_union

    payload = json.loads(path.read_text())
    features = payload.get("features") if isinstance(payload, dict) else None
    if not isinstance(features, list):
        raise ValueError(f"{path} has no GeoJSON features")
    pieces_by_dn: dict[int, list[Polygon]] = {}
    feature_counts: dict[int, int] = {}
    for feature in features:
        if not isinstance(feature, dict):
            raise ValueError(f"{path} has a feature that is not an object")
        properties = feature.get("properties")
        if not isinstance(properties, dict) or "DN" not in properties:
            raise ValueError(f"{path} has a feature without DN")
        dn = _whole_number(properties["DN"], f"DN in {path.name}")
        raw_geometry = feature.get("geometry")
        if not isinstance(raw_geometry, dict):
            raise ValueError(f"{path} feature DN {dn} has no geometry")
        geometry = shape(raw_geometry)
        if geometry.is_empty:
            raise ValueError(f"{path} has an empty geometry for DN {dn}")
        feature_counts[dn] = feature_counts.get(dn, 0) + 1
        pieces_by_dn.setdefault(dn, []).extend(_polygon_parts(geometry, path, dn))
    polygons: dict[int, _CellBoundary] = {}
    repaired = 0
    for dn, raw_pieces in pieces_by_dn.items():
        feature_count = feature_counts[dn]
        pieces = [part for piece in raw_pieces for part in _valid_parts(piece)]
        changed = len(pieces) != len(raw_pieces) or any(not piece.is_valid for piece in raw_pieces)
        if len(pieces) == 1:
            polygons[dn] = _CellBoundary(pieces[0], feature_count)
            repaired += changed
            continue
        merged: Any = MultiPolygon(pieces) if pieces else MultiPolygon()
        if not merged.is_empty and not merged.is_valid:
            merged = unary_union(pieces)
            changed = True
        if merged.is_empty or not isinstance(merged, (Polygon, MultiPolygon)) or not merged.is_valid:
            raise ValueError(
                f"{path} cannot combine {feature_count} features with DN {dn} into a MultiPolygon"
            )
        polygons[dn] = _CellBoundary(merged, feature_count)
        repaired += changed
    if repaired:
        print(f"{path.name}: repaired {repaired} invalid cell boundaries", flush=True)
    return polygons


def _valid_parts(polygon: Any) -> list[Any]:
    """The polygons of ``polygon`` made valid; lines and points left by the repair are dropped."""
    from shapely.geometry import MultiPolygon, Polygon
    from shapely.validation import make_valid

    if polygon.is_valid:
        return [polygon]
    fixed = make_valid(polygon)
    if isinstance(fixed, Polygon):
        return [fixed] if not fixed.is_empty else []
    if isinstance(fixed, MultiPolygon):
        return list(fixed.geoms)
    return [part for part in getattr(fixed, "geoms", []) if isinstance(part, Polygon) and not part.is_empty]


def _polygon_parts(geometry: object, path: Path, dn: int) -> list[Any]:
    from shapely.geometry import MultiPolygon, Polygon

    if isinstance(geometry, Polygon):
        return [geometry]
    if isinstance(geometry, MultiPolygon):
        return list(geometry.geoms)
    kind = getattr(geometry, "geom_type", type(geometry).__name__)
    raise ValueError(f"{path} feature DN {dn} has geometry {kind}, expected Polygon")


def _check_id_join(region_name: str, cell_ids: np.ndarray, polygons: Mapping[int, _CellBoundary]) -> None:
    table_ids = {int(cell_id) for cell_id in cell_ids}
    segmentation_ids = set(polygons)
    if table_ids == segmentation_ids:
        return
    raise ValueError(
        f"Region {region_name!r}: GeoJSON DN and Object Id differ "
        f"({len(table_ids - segmentation_ids)} cells only in the table, "
        f"{len(segmentation_ids - table_ids)} only in the GeoJSON)"
    )


def _cell_ids(values: pd.Series, region_name: str) -> np.ndarray:
    ids = np.array(
        [_whole_number(value, f"Object Id in region {region_name!r}") for value in values.tolist()],
        dtype=np.int64,
    )
    if len(set(ids.tolist())) != len(ids):
        raise ValueError(f"Object Id values are not unique within region {region_name!r}")
    return ids


def _instance_ids(values: Sequence[object]) -> np.ndarray:
    """``Object Id`` as the datasource's copy of the tables' instance key.

    int32, which MDV stores exactly (wider integers become float32), so every value still
    equals its instance id. Ids outside int32 are refused rather than rounded.
    """
    ids = np.array([_whole_number(value, OBJECT_ID_FIELD) for value in values], dtype=np.int64)
    bounds = np.iinfo(np.int32)
    if ids.size and (ids.min() < bounds.min or ids.max() > bounds.max):
        raise ValueError(f"{OBJECT_ID_FIELD} values must fit int32 to be stored exactly as {INSTANCE_KEY!r}")
    return ids.astype(np.int32)


def _whole_number(value: object, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, (int, float, str, np.integer, np.floating)):
        raise ValueError(f"{label} is not a whole number: {value!r}")
    try:
        number = float(value)
    except ValueError as exc:
        raise ValueError(f"{label} is not a whole number: {value!r}") from exc
    if not np.isfinite(number):
        raise ValueError(f"{label} is not a whole number: {value!r}")
    rounded = round(number)
    if abs(number - rounded) > _WHOLE_NUMBER_TOLERANCE:
        raise ValueError(f"{label} is not a whole number: {value!r}")
    return int(rounded)


def _region_json(region_name: str, region: Mapping[str, object]) -> str:
    raw = region.get("json")
    if not isinstance(raw, str) or not raw:
        raise ValueError(f"Region {region_name!r} has no json segmentation path")
    return raw


def _region_image(regions: Mapping[str, object], region_name: str, region: Mapping[str, object]) -> str:
    avivator = regions.get("avivator")
    if not isinstance(avivator, dict) or not isinstance(avivator.get("base_url"), str):
        raise ValueError("regions.avivator.base_url is required to locate images")
    viv_image = region.get("viv_image")
    if not isinstance(viv_image, dict) or not isinstance(viv_image.get("file"), str) or not viv_image["file"]:
        raise ValueError(f"Region {region_name!r} has no viv_image.file")
    return str(Path(avivator["base_url"]) / viv_image["file"])


def _check_region_name(region_name: str) -> None:
    if not region_name or region_name in {".", ".."} or region_name != Path(region_name).name:
        raise ValueError(f"Region name {region_name!r} cannot be used as a store directory")


def _group_suffixes(group_name: str, columns: Sequence[str]) -> list[str] | None:
    prefix = group_name + "_"
    suffixes: list[str] = []
    for column in columns:
        if not column.startswith(prefix) or column[len(prefix) :] == "":
            return None
        suffixes.append(column[len(prefix) :])
    return suffixes


def _claim(consumed: set[str], columns: Sequence[str], group_name: str) -> None:
    overlap = [column for column in columns if column in consumed]
    if overlap:
        raise ValueError(
            f"Column group {group_name!r} uses columns already assigned: {', '.join(overlap)}"
        )
    consumed.update(columns)


def _columns_match(frame: pd.DataFrame, left: Sequence[str], right: Sequence[str]) -> bool:
    if len(left) != len(right):
        return False
    for source, target in zip(left, right):
        if source == target:
            continue
        source_values = np.asarray(pd.to_numeric(frame[source], errors="coerce"), dtype=np.float64)
        target_values = np.asarray(pd.to_numeric(frame[target], errors="coerce"), dtype=np.float64)
        if source_values.shape != target_values.shape or not np.allclose(
            source_values, target_values, equal_nan=True, rtol=0, atol=_WHOLE_NUMBER_TOLERANCE
        ):
            return False
    return True


def _columns_except_markers(frame: pd.DataFrame, layout: ColumnLayout) -> list[str]:
    marker_columns = {column for columns in layout.layers.values() for column in columns}
    return [column for column in frame.columns if column not in marker_columns]


def _groups_among(
    column_groups: Sequence[Mapping[str, object]],
    kept: set[str],
) -> list[tuple[str, list[str]]]:
    groups: list[tuple[str, list[str]]] = []
    for group in column_groups:
        name = str(group["name"])
        raw_columns = group.get("columns")
        if isinstance(raw_columns, str) or not isinstance(raw_columns, Sequence):
            continue
        columns = [str(column) for column in raw_columns]
        if columns and all(column in kept for column in columns):
            groups.append((name, columns))
    return groups


def _check_region_files(
    project_path: Path,
    regions: Mapping[str, Any],
    names: Sequence[str],
    *,
    omit_missing_images: bool,
) -> None:
    missing: list[str] = []
    for name in names:
        region = regions["all_regions"][name]
        try:
            resolve_project_file(project_path, _region_json(name, region))
        except FileNotFoundError as exc:
            missing.append(f"{name}: {exc}")
        if omit_missing_images:
            continue
        try:
            resolve_project_file(project_path, _region_image(regions, name, region))
        except FileNotFoundError as exc:
            missing.append(f"{name}: {exc}")
    if missing:
        hint = "" if omit_missing_images else " (--missing-image omit writes image-less stores instead)"
        raise FileNotFoundError(f"{len(missing)} region file(s) missing{hint}:\n" + "\n".join(missing))


def _source_regions(
    metadata: Mapping[str, Any], datasource: str, wanted: Sequence[str] | None
) -> tuple[dict[str, Any], list[str]]:
    """The datasource's region metadata and the names selected from it, in its order."""
    region_metadata = metadata.get("regions")
    if not isinstance(region_metadata, dict) or not region_metadata.get("all_regions"):
        raise ValueError(f"Datasource {datasource!r} has no regions")
    selected = _select_regions(region_metadata["all_regions"], wanted)
    for region_name in selected:
        _check_region_name(region_name)
    return region_metadata, selected


def _select_regions(all_regions: Mapping[str, object], wanted: Sequence[str] | None) -> list[str]:
    names = [str(name) for name in all_regions]
    if wanted is None:
        return names
    unknown = [name for name in wanted if name not in all_regions]
    if unknown:
        raise ValueError(f"Unknown region: {', '.join(unknown)}")
    chosen = set(wanted)
    return [name for name in names if name in chosen]


def _attach_regions(project: MDVProject, datasource: str, regions: Mapping[str, object]) -> None:
    import copy

    metadata = project.get_datasource_metadata(datasource)
    metadata["regions"] = copy.deepcopy(regions)
    project.set_datasource_metadata(metadata)


def _mark_spatial_regions(project: MDVProject, datasource: str, spatial_dir: Path) -> None:
    """Give each region whose store exists the ``spatial`` metadata SpatialData charts read."""
    metadata = project.get_datasource_metadata(datasource)
    regions = metadata.get("regions")
    all_regions = regions.get("all_regions") if isinstance(regions, dict) else None
    if not isinstance(all_regions, dict):
        return
    for name, region in all_regions.items():
        if not isinstance(region, dict):
            continue
        if (spatial_dir / f"{name}.zarr").is_dir():
            region["spatial"] = {"coordinate_system": "global", "file": f"{name}.zarr"}
        else:
            region.pop("spatial", None)
    project.set_datasource_metadata(metadata)


def _has_spatial_chart(views: Mapping[str, Any], datasource: str) -> bool:
    """Whether any view already has a SpatialData chart on ``datasource``."""
    for view in views.values():
        charts = view.get("initialCharts", {}).get(datasource, []) if isinstance(view, dict) else []
        if any(isinstance(chart, dict) and chart.get("type") == SPATIAL_CHART_TYPE for chart in charts):
            return True
    return False


def _unused_view_name(views: Mapping[str, Any], name: str) -> str:
    candidate, number = name, 1
    while candidate in views:
        number += 1
        candidate = f"{name} {number}"
    return candidate


def _add_spatial_view(project: MDVProject, datasource: str, markers_datasource: str) -> None:
    """A view with one SpatialData chart on the first exported region; the default if none is.

    A copied view that happens to be called ``Spatial`` is kept; the new view takes the next
    free name.
    """
    from mdvtools.spatial.project_helpers import set_default_spatial_image_view

    regions = project.get_datasource_metadata(datasource).get("regions") or {}
    if not any(isinstance(region, dict) and "spatial" in region for region in regions.get("all_regions", {}).values()):
        return
    state = project.state if isinstance(project.state, dict) else {}
    set_default_spatial_image_view(
        project,
        str(Path(__file__).with_name("spatial_view_template.json")),
        False,
        lambda *_args, **_kwargs: None,
        obs_datasource_name=datasource,
        var_datasource_name=markers_datasource,
        view_name=_unused_view_name(project.views or {}, SPATIAL_VIEW_NAME),
        make_default=not state.get("initial_view"),
    )


def _copy_datasources(source: MDVProject, project: MDVProject, names: Sequence[str]) -> None:
    """Copy datasources unchanged: their h5 groups and their datasources.json entries."""
    import copy

    import h5py

    if not names:
        return
    with h5py.File(source.h5file, "r") as source_h5, h5py.File(project.h5file, "a") as output_h5:
        for name in names:
            if name in output_h5:
                raise ValueError(f"Datasource {name!r} is already in the output project")
            source_h5.copy(source_h5[name], output_h5, name=name)
    for name in names:
        project.set_datasource_metadata(copy.deepcopy(source.get_datasource_metadata(name)))


def _carry_links(
    source_metadata: Mapping[str, Any],
    project: MDVProject,
    datasource: str,
    copied: set[str],
) -> None:
    """Keep the cell datasource's links to datasources that were copied with it."""
    import copy

    links = source_metadata.get("links")
    if not isinstance(links, dict):
        return
    kept = {target: copy.deepcopy(link) for target, link in links.items() if target in copied}
    if not kept:
        return
    metadata = project.get_datasource_metadata(datasource)
    metadata.setdefault("links", {}).update(kept)
    project.set_datasource_metadata(metadata)


def _symlink_project_dir(source: Path, output: Path, name: str) -> None:
    src = source / name
    if not src.is_dir():
        return
    os.symlink(src.resolve(), output / name, target_is_directory=True)


def _copy_views(
    source: MDVProject,
    project: MDVProject,
    datasource: str,
    mapping: Mapping[str, str],
) -> None:
    """Copy views, rewriting marker fields in the cell datasource's charts.

    Charts for datasources the output project lacks are omitted. Viv chart
    types are left unchanged.
    """
    views = source.views
    if not isinstance(views, dict) or not views:
        return
    available = set(project.get_datasource_names())
    state = source.state if isinstance(source.state, dict) else {}
    initial = state.get("initial_view")
    ordered = [name for name in (state.get("all_views") or []) if name in views]
    seen: set[str] = set()
    for name in [*ordered, *[name for name in views if name not in ordered]]:
        if name in seen:
            continue
        seen.add(name)
        copied = _view_for_datasources(views[name], datasource, available, mapping)
        if copied is None:
            continue
        project.set_view(name, copied, make_default=name == initial)


def _view_for_datasources(
    view: object,
    datasource: str,
    available: set[str],
    mapping: Mapping[str, str],
) -> dict | None:
    if not isinstance(view, dict):
        return None
    charts = view.get("initialCharts")
    if not isinstance(charts, dict):
        return None
    kept = {
        name: rewrite_expression_fields(ds_charts, mapping) if name == datasource else ds_charts
        for name, ds_charts in charts.items()
        if name in available
    }
    if not kept:
        return None
    copied = {key: value for key, value in view.items() if key != "initialCharts"}
    copied["initialCharts"] = kept
    return copied


def _link_referenced_assets(source: Path, output: Path, project: MDVProject, datasource: str) -> None:
    """Link segmentation and image files that are not under images/ or json/."""
    metadata = project.get_datasource_metadata(datasource)
    regions = metadata.get("regions")
    if not isinstance(regions, dict):
        return
    all_regions = regions.get("all_regions")
    if not isinstance(all_regions, dict):
        return
    for region in all_regions.values():
        if isinstance(region, dict) and isinstance(region.get("json"), str):
            region["json"] = _relocate_asset(source, output, region["json"])
    avivator = regions.get("avivator")
    base_url = avivator.get("base_url") if isinstance(avivator, dict) else None
    if isinstance(base_url, str):
        for region in all_regions.values():
            if not isinstance(region, dict):
                continue
            viv_image = region.get("viv_image")
            if not isinstance(viv_image, dict) or not isinstance(viv_image.get("file"), str):
                continue
            combined = str(Path(base_url) / viv_image["file"])
            placed = _relocate_asset(source, output, combined)
            if placed == combined:
                continue
            viv_image["file"] = os.path.relpath(placed, base_url)
    project.set_datasource_metadata(metadata)


def _relocate_asset(source: Path, output: Path, raw: str) -> str:
    """Return a project-relative path, linking the file into the output when needed."""
    path = Path(raw)
    if not path.is_absolute():
        top = path.parts[0] if path.parts else ""
        if top in {"images", "json"} and (source / path).is_file():
            return raw
        local = source / path
        if local.is_file():
            _symlink_file(local.resolve(), output / path)
            return path.as_posix()
        return raw
    resolved = path.resolve()
    try:
        relative = resolved.relative_to(source.resolve())
    except ValueError:
        relative = Path("region-assets") / resolved.name
    else:
        if relative.parts and relative.parts[0] in {"images", "json"}:
            return relative.as_posix()
    _symlink_file(resolved, output / relative)
    return relative.as_posix()


def _symlink_file(src: Path, dest: Path) -> None:
    if dest.is_symlink() or dest.exists():
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    os.symlink(src, dest)
