import argparse
import contextlib
import io
import logging
import os
import re
import warnings
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Mapping, Optional
import numpy as np
from ..serverlite import serve_project
from ..telemetry import operation
from .browser_store import (
    BrowserStoreOptions,
    check_browser_store_encoders,
    write_spatialdata_store,
)
from .conversion_options import (
    DEFAULT_POINT_TRANSFORM,
    DEFAULT_TABLE_HANDLING,
    POINT_TRANSFORM_CHOICES,
    TABLE_HANDLING_CHOICES,
)
# nb, main spatialdata import should happen lazily
# so user doesn't have to wait and see lots of scary unrelated output if they input bad arguments.
if TYPE_CHECKING:
    # import spatialdata as sd
    from anndata import AnnData
    from spatialdata.transformations import BaseTransformation
    from spatialdata import SpatialData
    from spatialdata.models import SpatialElement
    from mdvtools.mdvproject import MDVProject
    from geopandas import GeoDataFrame

@dataclass
class SpatialDataConversionArgs:
    spatialdata_path: str
    output_folder: str
    temp_folder: str
    batch: bool = False
    preserve_existing: bool = False
    output_geojson: bool = True
    serve: bool = False
    link: bool = False
    density: bool = False
    point_transform: str = DEFAULT_POINT_TRANSFORM
    verbose: bool = False
    obs_datasource_name: str = "cells"
    var_datasource_name: str = "genes"
    link_name_column: str | None = None
    compute_x_umap: bool = False
    leiden_resolution: float = 1.0
    table_handling: str = DEFAULT_TABLE_HANDLING
    browser_store: BrowserStoreOptions = field(default_factory=BrowserStoreOptions)
    spatial_url: str | None = None


REGION_FIELD = "spatial_region"
_VERBOSE_OUTPUT = True


@dataclass
class SpatialTableRecord:
    adata: "AnnData"
    sdata_name: str
    sdata_path: str
    table_name: str
    region: str | list[str] | None
    region_key: str | None
    instance_key: str | None
    is_spatial: bool
    table_id: str


@dataclass
class SpatialTableGroup:
    key: str
    label: str
    obs_datasource_name: str
    var_datasource_name: str
    records: list[SpatialTableRecord]
    regions: dict[str, dict]


def _set_verbose_output(verbose: bool) -> None:
    global _VERBOSE_OUTPUT
    _VERBOSE_OUTPUT = verbose


def _emit(message: str, *, verbose_only: bool = False) -> None:
    if verbose_only and not _VERBOSE_OUTPUT:
        return
    print(message)


def _progress(message: str) -> None:
    print(message, flush=True)


def _call_with_optional_stdout_suppressed(func, *args, **kwargs):
    if _VERBOSE_OUTPUT:
        return func(*args, **kwargs)

    original_levels: dict[str, int] = {}
    quiet_loggers = {
        "mdvtools.mdvproject": logging.WARNING,
        "mdvtools.conversions": logging.WARNING,
        "ome_zarr.reader": logging.ERROR,
    }

    for logger_name, quiet_level in quiet_loggers.items():
        logger = logging.getLogger(logger_name)
        original_levels[logger_name] = logger.level
        logger.setLevel(quiet_level)

    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return func(*args, **kwargs)
    finally:
        for logger_name, original_level in original_levels.items():
            logging.getLogger(logger_name).setLevel(original_level)


def _discover_spatialdata_paths(spatialdata_path: str, batch: bool = False) -> list[str]:
    source_path = os.path.abspath(spatialdata_path)

    if not os.path.exists(source_path):
        raise FileNotFoundError(f"SpatialData source does not exist: '{spatialdata_path}'")

    try:
        root_sdata = _try_read_zarr(source_path, emit_warning=False, raise_on_error=True)
    except Exception as error:
        try:
            from zarr.errors import GroupNotFoundError
        except Exception:
            GroupNotFoundError = None  # type: ignore

        if not os.path.isdir(source_path) or (
            GroupNotFoundError is not None and not isinstance(error, GroupNotFoundError)
        ):
            raise ValueError(
                f"Failed to read SpatialData source '{spatialdata_path}' at '{source_path}': {error}"
            ) from error
        root_sdata = None

    if root_sdata is not None:
        return [source_path]

    if not os.path.isdir(source_path):
        raise ValueError(
            f"SpatialData source '{spatialdata_path}' is neither a readable SpatialData store nor a directory of stores."
        )

    if not batch:
        raise ValueError(
            f"SpatialData source '{spatialdata_path}' is a directory. Pass --batch to convert all child SpatialData stores."
        )

    sdata_paths = [
        os.path.join(source_path, child)
        for child in os.listdir(source_path)
        if not child.startswith(".")
    ]
    sdata_paths = sorted(sdata_paths)
    if len(sdata_paths) == 0:
        raise ValueError(f"No SpatialData objects found in the folder '{spatialdata_path}'")
    return sdata_paths


def _is_single_spatialdata_source(spatialdata_path: str, sdata_paths: list[str]) -> bool:
    source_path = os.path.abspath(spatialdata_path)
    return len(sdata_paths) == 1 and os.path.abspath(sdata_paths[0]) == source_path


def _validate_spatial_url(args: SpatialDataConversionArgs) -> None:
    if args.spatial_url is None:
        return
    if not args.spatial_url.strip():
        raise ValueError("--spatial-url must not be empty.")
    if args.batch:
        # A project referring to several objects needs a location per object; not supported yet.
        raise ValueError("--spatial-url applies to a single store and cannot be combined with --batch.")
    if args.link:
        raise ValueError(
            "--spatial-url and --link cannot be combined: with --spatial-url the store is "
            "neither copied nor linked."
        )
    if args.browser_store.enabled:
        raise ValueError(
            f"Browser store rewrites ({args.browser_store.describe()}) apply to the project's "
            "copy of the store and cannot be combined with --spatial-url."
        )


def _set_region_spatial_urls(regions: dict[str, dict], spatial_url: str) -> None:
    """Point each region's `spatial.url` at where its (single) store is served from."""
    for region in regions.values():
        if "spatial" in region:
            region["spatial"]["url"] = spatial_url


@dataclass
class ImageEntry:
    """
    A single image that is associated with a region in an AnnData table.
    Local helper, not part of the public API or set in stone.
    """
    path: str
    transform_to_image: "BaseTransformation"
    extent_px: tuple[int, int]
    is_primary: bool
    region_id: str

def add_readme_to_project(mdv: "MDVProject", adata: Optional["AnnData"], conversion_args: Optional["SpatialDataConversionArgs"] = None, initial_markdown = ""):
    """
    Add a README.md file to the project.

    We may consider adding more configuration options etc.
    """
    from mdvtools.spatial.mermaid import format_shared_structures
    from mdvtools.markdown_utils import create_project_markdown
    from mdvtools.charts.text_box_plot import TextBox
    from mdvtools.build_info import get_build_info_markdown
    markdown = initial_markdown
    markdown += "# SpatialData conversion information:\n\n"
    
    # Add build information
    markdown += get_build_info_markdown()
    
    # Add conversion arguments summary
    if conversion_args is not None:
        markdown += "### Conversion arguments:\n\n"
        markdown += f"- **Point transform mode**: `{conversion_args.point_transform}`\n"
        markdown += f"- **Preserve existing**: {conversion_args.preserve_existing}\n"
        markdown += f"- **Output GeoJSON**: {conversion_args.output_geojson}\n"
        markdown += f"- **Link spatial data**: {conversion_args.link}\n"
        markdown += f"- **Spatial store URL**: `{conversion_args.spatial_url}`\n"
        markdown += f"- **Batch mode**: {conversion_args.batch}\n"
        markdown += f"- **SpatialData source**: `{conversion_args.spatialdata_path}`\n"
        markdown += f"- **Obs datasource name**: `{conversion_args.obs_datasource_name}`\n"
        markdown += f"- **Var datasource name**: `{conversion_args.var_datasource_name}`\n"
        markdown += f"- **rows_as_columns name column**: `{conversion_args.link_name_column}`\n"
        markdown += f"- **Compute X UMAP/Leiden**: {conversion_args.compute_x_umap}\n"
        markdown += f"- **Leiden resolution**: {conversion_args.leiden_resolution}\n"
        markdown += f"- **Table handling**: `{conversion_args.table_handling}`\n"
        markdown += f"- **Browser store rewrites**: {conversion_args.browser_store.describe()}\n"
        markdown += "\n"
        if conversion_args.compute_x_umap:
            markdown += (
                "Per-table X-based UMAP/Leiden annotations were computed before table merging. "
                "These helper embeddings are not globally comparable across tables.\n\n"
            )
    
    markdown += "## SpatialData objects:\n\n"
    spatial_dir = os.path.join(mdv.dir, "spatial")

    if not os.path.isdir(spatial_dir):
        # With --spatial-url the store is served from elsewhere and nothing is under spatial/.
        sdata_candidates = []
    elif _try_read_zarr(spatial_dir, emit_warning=False) is not None:
        sdata_candidates = [(os.path.basename(os.path.normpath(spatial_dir)), spatial_dir)]
    else:
        sdata_candidates = [
            (sdata_name, os.path.join(spatial_dir, sdata_name))
            for sdata_name in sorted(os.listdir(spatial_dir))
            if not sdata_name.startswith(".")
        ]

    loaded: list[tuple[str, SpatialData]] = []
    for sdata_name, sdata_path in sdata_candidates:
        if sdata_name.startswith("."):
            continue
        if not os.path.exists(sdata_path):
            continue
        sdata = _try_read_zarr(sdata_path)
        if sdata is None:
            continue
        loaded.append((sdata_name, sdata))

    if loaded:
        markdown += "### Structure\n\n"
        markdown += format_shared_structures(loaded)
        markdown += "\n\n"

    for sdata_name, sdata in loaded:
        markdown += f"### {sdata_name}:\n\n```\n{sdata}\n```\n\n"
    
    # Add point transform strategy section
    if adata is not None and "mdv" in adata.uns and "point_transform" in adata.uns["mdv"]:
        markdown += "\n\n---\n\n## Point transform strategy:\n\n"
        markdown += "The following point transform strategies were used for coordinate conversion:\n\n"
        
        point_transform_info = adata.uns["mdv"]["point_transform"]
        if isinstance(point_transform_info, dict):
            for region_id, transform_meta in point_transform_info.items():
                xenium_note = " (Xenium detected)" if transform_meta.get("xenium_detected", False) else ""
                markdown += f"- **{region_id}**:\n"
                markdown += f"  - Mode: `{transform_meta['mode']}`{xenium_note}\n"
                markdown += f"  - Source element: `{transform_meta['source_element']}`\n"
                markdown += f"  - Target element: `{transform_meta['target_element']}`\n"
                markdown += f"  - Transform type: `{transform_meta['transform_type']}`\n"
        
        markdown += "\n"
    
    markdown += "\n\n---\n\n## Project DataSource summary:\n\n"
    markdown += create_project_markdown(mdv, False, 3)
    # todo - add anndata markdown here
    # if adata is not None:
    #     markdown += f"\n{create_anndata_markdown(adata)}"
    with open(os.path.join(mdv.dir, "README.md"), "w") as f:
        f.write(markdown)
    _emit(f"README.md written to {os.path.join(mdv.dir, 'README.md')}", verbose_only=True)
    textbox = TextBox(title="SpatialData conversion information", param=[], size=[792, 472], position=[10, 10])
    textbox.set_text(markdown)
    obs_ds_name = conversion_args.obs_datasource_name if conversion_args is not None else "cells"
    mdv.set_view("Data summary", {"initialCharts": {obs_ds_name: [textbox.plot_data]}})

def _shape_to_geojson(shape: "GeoDataFrame", transform_to_image: "BaseTransformation") -> str:
    """
    Convert a spatial element to a GeoJSON object, with the coordinates transformed by the provided transformation.
    """
    axes = ("x", "y")
    T = transform_to_image.to_affine_matrix(input_axes=axes, output_axes=axes)
    # The affine matrix T is a 3x3 matrix.
    # The affine_transform function from geopandas takes a 6-element tuple or list of coefficients:
    # [a, b, d, e, xoff, yoff]
    # which correspond to the transformation matrix:
    # | a  b  xoff |
    # | d  e  yoff |
    # | 0  0  1    |
    # We extract these coefficients from the matrix T.
    matrix = [T[0, 0], T[0, 1], T[1, 0], T[1, 1], T[0, 2], T[1, 2]]
    transformed_shape = shape.affine_transform(matrix)
    return f"{transformed_shape.to_json()}"

def _get_transformation_between_coordinate_systems_safe(
    sdata: "SpatialData",
    source_coordinate_system: "SpatialElement | str",
    target_coordinate_system: "SpatialElement | str",
) -> Optional["BaseTransformation"]:
    """
    Safely get transformation between coordinate systems, handling multiple equal paths.
    
    When multiple equal-length shortest paths are found, this function automatically
    selects the first path and logs an informational message, rather than raising an error.
    
    Args:
        sdata: SpatialData object
        source_coordinate_system: Source coordinate system (element or string)
        target_coordinate_system: Target coordinate system (element or string)
        
    Returns:
        Transformation between the coordinate systems, or None if no path exists
    """
    from spatialdata.transformations import get_transformation_between_coordinate_systems
    from spatialdata.transformations import get_transformation, Identity, Sequence
    from spatialdata.models._utils import has_type_spatial_element
    import networkx as nx
    import contextlib
    
    try:
        return get_transformation_between_coordinate_systems(
            sdata, source_coordinate_system, target_coordinate_system
        )
    except RuntimeError as e:
        error_msg = str(e)
        if "Multiple equal paths found" not in error_msg:
            # Re-raise if it's a different error
            raise
        
        # This is benign for current behavior: we only need one shortest path.
        _emit(
            "INFO: Multiple equal transformation paths found. "
            f"Automatically selecting the first shortest path. Details: {error_msg}",
            verbose_only=True,
        )
        
        # Manually build graph and select first shortest path
        # Replicate _build_transformations_graph logic
        g = nx.DiGraph()
        gen = sdata._gen_spatial_element_values()
        for cs in sdata.coordinate_systems:
            g.add_node(cs)
        for e in gen:
            g.add_node(id(e))
            transformations = get_transformation(e, get_all=True)
            if not isinstance(transformations, dict):
                raise ValueError("Expected transformations to be a dict")
            for cs, t in transformations.items():
                g.add_edge(id(e), cs, transformation=t)
                with contextlib.suppress(np.linalg.LinAlgError):
                    g.add_edge(cs, id(e), transformation=t.inverse())
        
        # Determine source and target nodes
        if has_type_spatial_element(source_coordinate_system):
            src_node = id(source_coordinate_system)
        else:
            assert isinstance(source_coordinate_system, str)
            src_node = source_coordinate_system
        
        if has_type_spatial_element(target_coordinate_system):
            tgt_node = id(target_coordinate_system)
        else:
            assert isinstance(target_coordinate_system, str)
            tgt_node = target_coordinate_system
        
        # Check for identity case
        if src_node == tgt_node:
            return Identity()
        
        try:
            path = nx.shortest_path(g, source=src_node, target=tgt_node)
            
            # Build transformation sequence from path
            transformations_list = [
                g[path[i]][path[i + 1]]["transformation"] 
                for i in range(len(path) - 1)
            ]
            sequence = Sequence(transformations_list)
            return sequence
        
        # - not expected as we call this with nodes previously established to be connected
        except nx.NetworkXNoPath:
            # No path exists between source and target 
            return None
        except Exception as e:
            # Re-raise all other exceptions as unexpected errors
            raise RuntimeError(
                f"Unexpected error while computing transformation path: {e}"
            ) from e


def _transform_table_coordinates(adata: "AnnData", region_to_image: dict[str, ImageEntry]):
    """
    Transform the coordinates of an AnnData table to the coordinates of the images associated with the regions.
    """
    from spatialdata.models import get_table_keys
    from spatialdata.transformations import Identity
    if "spatial" not in adata.obsm:
        # todo: proper support for non-spatial tables, add tests.
        _emit("WARNING: No spatial coordinates found in obsm['spatial']")
        _emit(
            "WARNING: This table is being treated as non-spatial for now; "
            "results may be incomplete.",
        )
        return adata
    # todo: support non-2d cases...
    axes = ("x", "y")
    # Convert coordinates to homogeneous coordinates (add 1s for translation)
    coords_homogeneous = np.column_stack([adata.obsm["spatial"], np.ones(adata.obsm["spatial"].shape[0], dtype=float)])
    _r, region_element, _instance_key = get_table_keys(adata)

    transformed_coords = np.full(adata.obsm["spatial"].shape, fill_value=np.nan, dtype=float)
    region_ids = np.empty(adata.n_obs, dtype=object)

    for r, entry in region_to_image.items():
        if region_element is None:
            mask = np.ones(adata.n_obs, dtype=bool)
        else:
            mask = (adata.obs[region_element] == r).values
        if not np.any(mask):
            continue

        # Handle Identity transform specially (just copy coordinates)
        if isinstance(entry.transform_to_image, Identity):
            transformed_coords[mask, :] = adata.obsm["spatial"][mask, :]
        else:
            T = entry.transform_to_image.to_affine_matrix(input_axes=axes, output_axes=axes)
            transformed_coords_homogeneous = coords_homogeneous[mask] @ T.T
            transformed_coords[mask, :] = transformed_coords_homogeneous[:, :-1]
        
        region_ids[mask] = entry.region_id

    adata.obs["x"] = transformed_coords[:, 0]
    adata.obs["y"] = transformed_coords[:, 1]
    adata.obs[REGION_FIELD] = region_ids
    return adata

def _get_transform_keys(e: "SpatialElement") -> list[str]:
    """
    Returns a list of coordinate system names that are defined for the given element.
    """
    from spatialdata.transformations import get_transformation
    transformations = get_transformation(e, get_all=True)
    if not isinstance(transformations, dict):
        raise ValueError("This should be unreachable, get_transformation with get_all=True should always return a dict")
    return list(transformations.keys())


def _is_xenium_like(sdata: "SpatialData") -> bool:
    """
    Check if SpatialData object appears to be Xenium data.
    
    Detection is based on presence of 'morphology_focus' image, which is
    a robust indicator of Xenium data.
    """
    return "morphology_focus" in sdata.images


def _find_xenium_shape(sdata: "SpatialData") -> Optional[tuple[str, "SpatialElement"]]:
    """
    Find a Xenium shape element (cell_circles, cell_boundaries, or nucleus_boundaries).
    
    Returns:
        Tuple of (name, element) if found, None otherwise.
    """
    xenium_shapes = ["cell_circles", "cell_boundaries", "nucleus_boundaries"]
    for shape_name in xenium_shapes:
        if shape_name in sdata.shapes:
            return (shape_name, sdata.shapes[shape_name])
    return None


def _describe_transform_type(transform: "BaseTransformation") -> str:
    """
    Get a human-readable description of a transformation.
    
    Args:
        transform: The transformation to describe
        
    Returns:
        String description of the transform type
    """
    from spatialdata.transformations import Identity, Scale
    
    if isinstance(transform, Identity):
        return "Identity"
    elif isinstance(transform, Scale):
        scale = transform.scale
        if len(scale) == 2:
            if scale[0] == scale[1]:
                return f"Scale({scale[0]:.2f})"
            else:
                return f"Scale({scale[0]:.2f}, {scale[1]:.2f})"
    return type(transform).__name__


def _get_xenium_transform(
    sdata: "SpatialData",
    img_obj: "SpatialElement",
    img_name: str,
    sdata_name: str,
    require: bool = False
) -> Optional[tuple["BaseTransformation", str]]:
    """
    Get transform from Xenium shape to image, if Xenium data is detected.
    
    Args:
        sdata: SpatialData object
        img_obj: Image element to transform to
        img_name: Name of the image element
        sdata_name: Optional name for error messages
        require: If True, raise errors if Xenium not found; if False, return None
        
    Returns:
        Tuple of (transform, shape_name) if found, None otherwise
    """
    if not _is_xenium_like(sdata):
        if require:
            context = f" in '{sdata_name}'" if sdata_name else ""
            raise ValueError(
                f"Xenium mode specified but 'morphology_focus' image not found{context}. "
                f"This mode requires Xenium data structure."
            )
        return None
    
    xenium_shape = _find_xenium_shape(sdata)
    if xenium_shape is None:
        if require:
            context = f" in '{sdata_name}'" if sdata_name else ""
            raise ValueError(
                f"Xenium mode specified but no Xenium shapes (cell_circles, cell_boundaries, "
                f"nucleus_boundaries) found{context}."
            )
        return None
    
    shape_name, shape_element = xenium_shape
    transform = _get_transformation_between_coordinate_systems_safe(sdata, shape_element, img_obj)
    if transform is None:
        if require:
            context = f" in '{sdata_name}'" if sdata_name else ""
            raise ValueError(
                f"Could not compute transform from Xenium shape '{shape_name}' to image '{img_name}'{context}."
            )
        return None
    
    return (transform, shape_name)


def _get_xy_extent(element: "SpatialElement") -> tuple[float, float] | None:
    sizes = getattr(element, "sizes", None)
    if sizes is not None and "x" in sizes and "y" in sizes:
        return float(sizes["x"]), float(sizes["y"])

    try:
        scale0 = element["scale0"]
    except Exception:
        return None

    sizes = getattr(scale0, "sizes", None)
    if sizes is None or "x" not in sizes or "y" not in sizes:
        return None
    return float(sizes["x"]), float(sizes["y"])


def _table_spatial_exceeds_extent(
    adata: "AnnData",
    extent_xy: tuple[float, float],
    tolerance: float = 1.05,
) -> bool:
    if "spatial" not in adata.obsm:
        return False

    coords = np.asarray(adata.obsm["spatial"])
    if coords.ndim != 2 or coords.shape[1] < 2:
        return False

    finite_coords = coords[np.all(np.isfinite(coords[:, :2]), axis=1), :2]
    if finite_coords.size == 0:
        return False

    max_xy = finite_coords.max(axis=0)
    min_xy = finite_coords.min(axis=0)
    extent_x, extent_y = extent_xy
    return bool(
        max_xy[0] > extent_x * tolerance
        or max_xy[1] > extent_y * tolerance
        or min_xy[0] < -extent_x * (tolerance - 1)
        or min_xy[1] < -extent_y * (tolerance - 1)
    )


def _table_uses_global_spatial_coordinates(
    adata: "AnnData",
    annotated_element: "SpatialElement",
) -> bool:
    extent_xy = _get_xy_extent(annotated_element)
    if extent_xy is None:
        return False
    return _table_spatial_exceeds_extent(adata, extent_xy)


def _choose_point_transform(
    sdata: "SpatialData",
    annotated_element: "SpatialElement",
    annotated_name: str,
    img_obj: "SpatialElement",
    img_name: str,
    mode: str,
    sdata_name: str = ""
) -> tuple[Optional["BaseTransformation"], dict]:
    """
    Choose the appropriate point transform based on the specified mode.
    
    Args:
        sdata: SpatialData object
        annotated_element: The element annotated by the table
        annotated_name: Name of the annotated element
        img_obj: Image element to transform to
        img_name: Name of the image element
        mode: Transform mode ('image', 'auto', 'xenium', 'identity', 'annotated-element')
        sdata_name: Optional name of the SpatialData object (for error messages)
        
    Returns:
        Tuple of (transform, metadata_dict) where metadata contains:
        - mode: the strategy used
        - source_element: name of element used
        - target_element: name of image used
        - transform_type: brief description
        - xenium_detected: boolean if auto-mode detected Xenium
    """
    metadata = {
        "mode": mode,
        "source_element": annotated_name,
        "target_element": img_name,
        "transform_type": None,
        "xenium_detected": False
    }
    
    # Handle identity mode
    if mode == "identity":
        metadata["transform_type"] = "Identity"
        return None, metadata
    
    # Handle xenium mode (explicit)
    if mode == "xenium":
        result = _get_xenium_transform(sdata, img_obj, img_name, sdata_name, require=True)
        if result is None:
            raise ValueError("Unexpected: _get_xenium_transform returned None with require=True")
        transform, shape_name = result
        metadata.update({
            "source_element": shape_name,
            "transform_type": _describe_transform_type(transform),
            "xenium_detected": True
        })
        return transform, metadata
    
    # Handle auto mode (detect Xenium, fallback to image)
    if mode == "auto":
        result = _get_xenium_transform(sdata, img_obj, img_name, sdata_name, require=False)
        if result is not None:
            transform, shape_name = result
            metadata.update({
                "mode": "auto (xenium)",
                "source_element": shape_name,
                "transform_type": _describe_transform_type(transform),
                "xenium_detected": True
            })
            return transform, metadata
        # Fallback to image mode
        mode = "image"
        metadata["mode"] = "auto (image)"
    
    # Handle annotated-element mode
    if mode == "annotated-element":
        # Note: This transform is from the element's coordinate system, not to image
        # We still need to get the transform to the image
        transform = _get_transformation_between_coordinate_systems_safe(sdata, annotated_element, img_obj)
        if transform is None:
            metadata["transform_type"] = "None (no transform to image found)"
        else:
            metadata["transform_type"] = _describe_transform_type(transform)
        return transform, metadata
    
    # Handle image mode (default)
    if mode == "image":
        transform = _get_transformation_between_coordinate_systems_safe(sdata, annotated_element, img_obj)
        if transform is None:
            metadata["transform_type"] = "None (no transform found)"
        else:
            metadata["transform_type"] = _describe_transform_type(transform)
        return transform, metadata
    
    raise ValueError(f"Unknown point_transform mode: '{mode}'")

# ---- region resolution ----
def _resolve_regions_for_table(sdata: "SpatialData", table_name: str, sdata_name: str, conversion_args: "SpatialDataConversionArgs"):
    """
    Internal processing of a table with various side-effects on the provided adata object:
    - the annotated elements for each region (which may be shapes etc) is used to establish an 'image' that should be appropriate for the region.
    - a new set of spatial coordinates are added to obs[x, y], with the obs['spatial'] coordinates transformed to the image coordinates.
      (this is so that current MDV - which isn't able to process transformation from spatialdata - can display the data. The original data is preserved)
    - metadata is added to uns["mdv"]["regions"] in a form that resembles what will be needed for mdv regions
      this is used later to set the region metadata for the mdv project.
    If conversion_args.output_geojson is True, geojson should be saved to the output folder as <mdv.dir>/spatial/region_id.geojson
    """
    from spatialdata.transformations import get_transformation
    from spatialdata.models import get_table_keys
    from anndata import AnnData
    adata = sdata.tables[table_name]
    if not isinstance(adata, AnnData):
        # if you hit this, it is likely because an invalid table_name was passed to this function.
        raise ValueError(f"Invalid table_name? '{table_name}' is not a table in '{sdata_name}':\n{sdata}")

    adata.uns.setdefault("mdv", {})
    # Early return for non-spatial tables
    if "spatial" not in adata.obsm:
        _emit(
            f"INFO: Skipping region resolution for non-spatial table '{table_name}' in '{sdata_name}'",
            verbose_only=True,
        )
        # Mark as non-spatial for downstream handling
        adata.uns["mdv"]["is_spatial"] = False
        return adata

    # Mark as spatial
    adata.uns["mdv"]["is_spatial"] = True

    
    region, _obs_region_col, _instance_key = get_table_keys(adata)

    regions = region if isinstance(region, list) else [region]
    if not regions:
        raise ValueError(f"No region for table '{table_name}'")

    all_regions: dict[str, dict] = {}

    region_to_image: dict[str, ImageEntry] = {}
    transform_provenance: dict[str, dict] = {}  # region_id -> provenance metadata
    
    for r in regions:
        annotated = sdata[r]  # shapes/points/labels/image ... probably shapes, but we need to find an appropriate image.
        if isinstance(annotated, AnnData):
            raise ValueError(f"This should be unreachable - '{r}' is not a table in '{sdata_name}':\n{sdata}")
        transformations = get_transformation(annotated, get_all=True)
        if not isinstance(transformations, dict):
            raise ValueError("This should be unreachable, get_transformation with get_all=True should always return a dict")
        cs_names = list(transformations.keys())
        if not cs_names:
            raise ValueError(f"Annotated element '{r}' has no coordinate system definitions")

        # Heuristic: prefer a CS literally named like the region, else the first
        cs = r if r in cs_names else cs_names[0]

        # images that are likely compatible
        img_candidates = [img for img in sdata.images.items() if cs in _get_transform_keys(img[1])]

        # Sort to prioritize morphology_focus images (especially for xenium datasets)
        # note - there is some dead code below that would interact badly with this if it was actually doing anything
        img_candidates.sort(key=lambda img: (0 if 'morphology_focus' in str(img[0]) else 1, img[0]))

        img_entries: list[ImageEntry] = []
        best_idx = 0
        best_transform_metadata = None
        
        for i, (img_path, img_obj) in enumerate(img_candidates):
            # Use the chosen transform strategy
            T, transform_metadata = _choose_point_transform(
                sdata, annotated, r, img_obj, img_path,
                conversion_args.point_transform, sdata_name
            )
            if (
                conversion_args.point_transform == "auto"
                and T is not None
                and _table_uses_global_spatial_coordinates(adata, annotated)
            ):
                from spatialdata.transformations import Identity
                T = Identity()
                transform_metadata.update(
                    {
                        "mode": "auto (identity-existing-coordinates)",
                        "transform_type": "Identity",
                        "coordinates_already_global": True,
                    }
                )
            if T is None and conversion_args.point_transform != "identity":
                continue
            
            ## TODO fix or simplify non-functional size-heuristic...
            # currently not expecting to do much with wh, and anticipating that this will be less relevant
            # once we use spatialdata.js
            
            # try to extract pixel size / extent if available
            # nb, this is wrong, it was written by an LLM.
            # not really used anyway so just putting some arbitrary defaults.
            # extent_px = getattr(img_obj, "shape", None)  # (C?, Y, X) or (Y, X)
            # if extent_px is not None:
            #     wh = (extent_px[-1], extent_px[-2])
            # else:
            #     print(f"WARNING: No extent found for image '{img_path}' - using default 1000x1000")
            #     print("This is only used for legacy reasons anyway and is unlikely to impact functionality.")
            #     wh = (1000, 1000)
            wh = (1000, 1000)

            # For identity mode, we still need a transform object for ImageEntry
            # but we'll handle it specially in _transform_table_coordinates
            if T is None:
                from spatialdata.transformations import Identity
                T = Identity()

            img_entries.append(ImageEntry(
                path=img_path,
                transform_to_image=T,
                extent_px=wh,
                is_primary=False,
                region_id=f"{sdata_name}_{r}"
            ))
            
            # Store metadata for the first viable transform (we'll use best_idx later)
            if best_transform_metadata is None:
                best_transform_metadata = transform_metadata
            
            # primary selection heuristic: first viable with largest area
            prev = img_entries[best_idx].extent_px
            if wh and prev and (wh[0]*wh[1] > prev[0]*prev[1]):
                best_idx = len(img_entries)-1
                best_transform_metadata = transform_metadata


        if not img_entries:
            # raise ValueError(f"No images found for region '{r}' in '{sdata_name}'")
            _emit(f"WARNING: No images found for region '{r}' in '{sdata_name}'")
            continue
        
        for j, entry in enumerate(img_entries):
            entry.is_primary = (j == best_idx)

        # todo - also add images that aren't the primary image...
        best_img = img_entries[best_idx]
        region_id = best_img.region_id
        
        # Store provenance metadata
        if best_transform_metadata:
            transform_provenance[region_id] = best_transform_metadata
            # Log the transform decision
            xenium_note = " (Xenium detected)" if best_transform_metadata.get("xenium_detected", False) else ""
            _emit(
                f"INFO: Table '{table_name}' region '{r}' using point_transform mode '{best_transform_metadata['mode']}'"
                f"{xenium_note}: {best_transform_metadata['source_element']} -> {best_transform_metadata['target_element']} "
                f"({best_transform_metadata['transform_type']})",
                verbose_only=True,
            )
        all_regions[region_id] = {
            "spatial": {
                "coordinate_system": cs,
                "file": sdata_name
            },
            "viv_image": {
                # relative to the "avivator" base set later
                "file": f"{sdata_name}/images/{best_img.path}"
            },
            "roi": {
                "min_x": 0,
                "min_y": 0,
                "max_x": best_img.extent_px[0],
                "max_y": best_img.extent_px[1],
            },
            "images": {},
        }
        _record_region_scale(
            all_regions[region_id],
            sdata.images[best_img.path],
            cs,
            coordinates_already_global=bool(
                best_transform_metadata and best_transform_metadata.get("coordinates_already_global")
            ),
        )

        # do we want to save geojson for this region?
        # nb this will be deprecated once we have spatialdata.js layers with shapes.
        if conversion_args.output_geojson:
            from geopandas import GeoDataFrame
            # xenium hack... we want cell_boundaries, not cell_circles which is the annotated element...
            if "cell_boundaries" in sdata.shapes:
                _emit(
                    f"INFO: Using cell_boundaries for geojson output for region '{r}' in '{sdata_name}'",
                    verbose_only=True,
                )
                annotated = sdata["cell_boundaries"]
            
            if isinstance(annotated, GeoDataFrame):
                geojson = _shape_to_geojson(annotated, best_img.transform_to_image)
                region_id = best_img.region_id
                # the name may be misleading in xenium case, but avoids other potential naming conflicts.
                name = f"{region_id}.geo.json"
                path = os.path.join(conversion_args.temp_folder, name)
                all_regions[region_id]["json"] = f"images/{name}"
                with open(path, "w") as f:
                    f.write(geojson)
                    _emit(f"Wrote geojson for region '{region_id}' to {path}", verbose_only=True)
            else:
                _emit(
                    f"INFO: No geojson output for region '{r}' in '{sdata_name}' because it is not a GeoDataFrame",
                    verbose_only=True,
                )
        
        region_to_image[r] = best_img

    # transform coordinates to image coordinates for each row in the table
    _transform_table_coordinates(adata, region_to_image)
    
    # Replace any regions left by an earlier conversion. The new dict carries the
    # pixel scale until _consume_region_scales reads it.
    _assign_resolved_regions(adata, all_regions, transform_provenance)




_REGION_SCALE_KEY = "_mdv_coordinate_scale"


def _image_pixel_scale(element: "SpatialElement", coordinate_system: str) -> float | None:
    """Isotropic x/y scale from image pixels into ``coordinate_system``.

    Returns None when that transform is not a pure scale, or x and y differ.
    Identity is a scale of 1.
    """
    from spatialdata.transformations import get_transformation

    transformations = get_transformation(element, get_all=True)
    if not isinstance(transformations, dict):
        return None
    transform = transformations.get(coordinate_system)
    if transform is None:
        return None
    try:
        matrix = np.asarray(
            transform.to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y")),
            dtype=np.float64,
        )
    except (TypeError, ValueError):
        return None
    if matrix.shape != (3, 3):
        return None
    if not np.allclose(matrix[2], [0.0, 0.0, 1.0]):
        return None
    if not np.allclose([matrix[0, 1], matrix[1, 0], matrix[0, 2], matrix[1, 2]], 0.0):
        return None
    scale_x = float(matrix[0, 0])
    scale_y = float(matrix[1, 1])
    if scale_x <= 0 or scale_y <= 0 or not np.isclose(scale_x, scale_y):
        return None
    return scale_x


def _record_region_scale(
    region: dict,
    image: "SpatialElement",
    coordinate_system: str,
    *,
    coordinates_already_global: bool,
) -> None:
    """Remember the scale that places this region's x/y on its image.

    Points already stored in the coordinate system need a scale of 1. Points
    written in image pixels need the image's pixel size.
    """
    if coordinates_already_global:
        region[_REGION_SCALE_KEY] = 1.0
        return
    scale = _image_pixel_scale(image, coordinate_system)
    if scale is not None:
        region[_REGION_SCALE_KEY] = scale


def _assign_resolved_regions(
    adata: "AnnData",
    regions: dict[str, dict],
    transform_provenance: dict[str, dict],
) -> None:
    """Store this conversion's region metadata, replacing a previous copy."""
    mdv = adata.uns.setdefault("mdv", {})
    mdv["regions"] = regions
    mdv["point_transform"] = transform_provenance


def _region_scale_token(region: object) -> tuple[bool, float] | None:
    if not isinstance(region, dict) or _REGION_SCALE_KEY not in region:
        return None
    return (True, float(region[_REGION_SCALE_KEY]))


def _regions_share_coordinate_basis(current: Mapping[str, dict], incoming: Mapping[str, object]) -> bool:
    """True when every shared region id has the same pixel scale."""
    for region_id, region in incoming.items():
        previous = current.get(region_id)
        if previous is None:
            continue
        old_scale = _region_scale_token(previous)
        new_scale = _region_scale_token(region)
        if old_scale is None and new_scale is None:
            continue
        if old_scale is None or new_scale is None or not np.isclose(old_scale[1], new_scale[1]):
            return False
    return True


def _refresh_regions(current: dict[str, dict], incoming: Mapping[str, object]) -> None:
    for region_id, region in incoming.items():
        if isinstance(region, dict):
            current[region_id] = region


def _partition_records(
    records: list[SpatialTableRecord],
) -> list[tuple[list[SpatialTableRecord], dict[str, dict]]]:
    """Split records whose shared region ids use different pixel scales.

    Placement follows table id, so the groups do not depend on input order.
    Records whose scales agree stay together and keep the newer region metadata.
    """
    partitions: list[list[SpatialTableRecord]] = []
    bases: list[dict[str, dict]] = []
    for record in sorted(records, key=lambda item: item.table_id):
        incoming = record.adata.uns.get("mdv", {}).get("regions", {})
        if not isinstance(incoming, dict):
            incoming = {}
        for index, basis in enumerate(bases):
            if _regions_share_coordinate_basis(basis, incoming):
                _refresh_regions(basis, incoming)
                partitions[index].append(record)
                break
        else:
            basis = {}
            _refresh_regions(basis, incoming)
            bases.append(basis)
            partitions.append([record])
    return list(zip(partitions, bases, strict=True))


def _groups_for_partitions(
    partitions: list[tuple[list[SpatialTableRecord], dict[str, dict]]],
    *,
    key: str,
    label: str,
    obs_basename: str,
    var_basename: str,
    suffix_var_with_obs: bool,
    used_names: set[str],
) -> list[SpatialTableGroup]:
    groups: list[SpatialTableGroup] = []
    for index, (partition, regions) in enumerate(partitions):
        group_label = label if index == 0 else f"{label}_{index + 1}"
        obs_source = obs_basename if index == 0 else f"{obs_basename}_{index + 1}"
        if suffix_var_with_obs:
            var_source = f"{obs_source}_{var_basename}"
        else:
            var_source = var_basename if index == 0 else f"{var_basename}_{index + 1}"
        groups.append(
            SpatialTableGroup(
                key=key if index == 0 else f"{key}:{index + 1}",
                label=group_label,
                obs_datasource_name=_allocate_datasource_name(obs_source, used_names),
                var_datasource_name=_allocate_datasource_name(var_source, used_names),
                records=partition,
                regions=regions,
            )
        )
    return groups


def _consume_region_scales(regions: dict[str, dict]) -> float:
    """Take the shared pixel scale off region dicts so it is not written out."""
    found: list[float] = []
    missing = False
    for region in regions.values():
        value = region.pop(_REGION_SCALE_KEY, None)
        if value is None:
            missing = True
            continue
        found.append(float(value))
    if not found:
        return 1.0
    agreed = all(np.isclose(value, found[0]) for value in found)
    if agreed and not missing:
        return found[0]
    values = ", ".join(f"{value:g}" for value in dict.fromkeys(found))
    _emit(
        f"WARNING: Spatial regions do not share one pixel scale ({values}). regions.scale is left at 1."
    )
    return 1.0


def _resolve_image_only_regions(sdata: "SpatialData", sdata_name: str) -> dict[str, dict]:
    all_regions: dict[str, dict] = {}

    for cs in sdata.coordinate_systems:
        img_candidates = [img for img in sdata.images.items() if cs in _get_transform_keys(img[1])]
        img_candidates.sort(key=lambda img: (0 if "morphology_focus" in str(img[0]) else 1, img[0]))
        if not img_candidates:
            continue

        img_path, img_obj = img_candidates[0]
        region_id = f"{sdata_name}_{cs}"
        all_regions[region_id] = {
            "spatial": {
                "coordinate_system": cs,
                "file": sdata_name,
            },
            "viv_image": {
                "file": f"{sdata_name}/images/{img_path}",
            },
            "roi": {
                "min_x": 0,
                "min_y": 0,
                "max_x": 1000,
                "max_y": 1000,
            },
            "images": {},
        }
        _record_region_scale(all_regions[region_id], img_obj, cs, coordinates_already_global=False)

    return all_regions


def _try_read_zarr(
    path: str,
    emit_warning: bool = True,
    raise_on_error: bool = False,
):# -> sd.SpatialData | None:
    """
    Attempts to read arbitrary path string as a SpatialData object, falling back to None if it fails.
    """
    try:
        import spatialdata as sd
        ome_logger = logging.getLogger("ome_zarr.reader")
        original_level = ome_logger.level
        if not _VERBOSE_OUTPUT:
            ome_logger.setLevel(logging.ERROR)

        try:
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore",
                    message="Variable names are not unique.*",
                    category=UserWarning,
                )
                return sd.read_zarr(path)
        finally:
            if not _VERBOSE_OUTPUT:
                ome_logger.setLevel(original_level)
    except Exception as e:
        if raise_on_error:
            raise
        if emit_warning:
            _emit(f"WARNING: Failed to read SpatialData object from {path}: '{e}'")
        return None

def _ensure_unique_var_names(adata: "AnnData", table_name: str, sdata_name: str) -> None:
    if adata.var_names.is_unique:
        return

    duplicate_count = int(adata.var_names.duplicated().sum())
    _emit(
        f"INFO: Table '{table_name}' in '{sdata_name}' has "
        f"{duplicate_count} duplicate var_names. Making them unique before concatenation.",
        verbose_only=True,
    )
    adata.var_names_make_unique()


def _concat_spatial_tables(adata_objects: list["AnnData"]) -> "AnnData":
    from anndata import concat as ad_concat

    # Tables from different technologies often have disjoint gene sets, so an
    # inner join can collapse the merged object down to zero genes.
    has_raw_flags = [adata.raw is not None for adata in adata_objects]
    if any(has_raw_flags) and not all(has_raw_flags):
        _emit(
            "INFO: Some input tables have .raw while others do not; merged .raw is omitted.",
            verbose_only=True,
        )

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r"Only some AnnData objects have `.raw` attribute, not concatenating `.raw` attributes\.",
            category=UserWarning,
        )
        return ad_concat(adata_objects, index_unique="_", join="outer", fill_value=0)


def _sanitize_table_prefix(table_name: str) -> str:
    sanitized = re.sub(r"[^0-9A-Za-z]+", "_", table_name).strip("_")
    return sanitized or "table"


def _allocate_table_prefix(table_name: str, used_prefixes: set[str]) -> str:
    base_prefix = _sanitize_table_prefix(table_name)
    prefix = base_prefix
    suffix = 2
    while prefix in used_prefixes:
        prefix = f"{base_prefix}_{suffix}"
        suffix += 1
    used_prefixes.add(prefix)
    return prefix


def _compute_table_x_umap_and_leiden(
    adata: "AnnData",
    leiden_resolution: float,
) -> str:
    from mdvtools.conversions import _prepare_x_umap_and_leiden

    existing_leiden_column = _find_case_insensitive_obs_column(adata, "leiden")
    if "X_umap" in adata.obsm and existing_leiden_column is not None:
        import pandas as pd

        adata.obs[existing_leiden_column] = pd.Categorical(
            adata.obs[existing_leiden_column].astype(str)
        )
        adata.uns.setdefault("mdv", {})
        adata.uns["mdv"]["compute_x_umap"] = {
            "umap_key": "X_umap",
            "leiden_column": existing_leiden_column,
            "leiden_resolution": leiden_resolution,
            "reused_existing": True,
        }
        return existing_leiden_column

    leiden_column = _allocate_case_safe_obs_column(adata, "leiden", fallback="computed_leiden")
    _prepare_x_umap_and_leiden(
        adata,
        compute_x_umap=True,
        leiden_resolution=leiden_resolution,
        leiden_column=leiden_column,
        umap_key="X_umap",
    )
    adata.uns.setdefault("mdv", {})
    adata.uns["mdv"]["compute_x_umap"] = {
        "umap_key": "X_umap",
        "leiden_column": leiden_column,
        "leiden_resolution": leiden_resolution,
        "reused_existing": False,
    }
    return leiden_column


def _find_case_insensitive_obs_column(adata: "AnnData", column: str) -> str | None:
    for existing_column in adata.obs.columns:
        if str(existing_column) == column:
            return str(existing_column)
    for existing_column in adata.obs.columns:
        if str(existing_column).lower() == column.lower():
            return str(existing_column)
    return None


def _allocate_case_safe_obs_column(
    adata: "AnnData",
    preferred: str,
    fallback: str,
) -> str:
    lower_existing = {str(column).lower() for column in adata.obs.columns}
    if preferred.lower() not in lower_existing:
        return preferred

    candidate = fallback
    suffix = 2
    while candidate.lower() in lower_existing:
        candidate = f"{fallback}_{suffix}"
        suffix += 1
    return candidate


def _materialize_obsm_columns(
    adata: "AnnData",
    obsm_key: str,
    max_dims: int = 3,
) -> list[str]:
    if obsm_key not in adata.obsm:
        return []

    data = np.asarray(adata.obsm[obsm_key])
    if data.ndim != 2:
        return []

    num_dims = min(max_dims, data.shape[1])
    columns: list[str] = []
    for dim_index in range(num_dims):
        column = f"{obsm_key}_{dim_index + 1}"
        adata.obs[column] = data[:, dim_index]
        columns.append(column)
    return columns


def _materialize_computed_spatial_table_columns(records: list[SpatialTableRecord]) -> None:
    for record in records:
        materialized_columns = _materialize_obsm_columns(record.adata, "X_umap")
        if not materialized_columns:
            continue

        record.adata.uns.setdefault("mdv", {})
        record.adata.uns["mdv"].setdefault("materialized_columns", {})
        record.adata.uns["mdv"]["materialized_columns"]["X_umap"] = materialized_columns


def _prefix_table_leiden_categories(
    adata: "AnnData",
    table_prefix: str,
    leiden_column: str = "leiden",
) -> None:
    import pandas as pd

    if leiden_column not in adata.obs.columns:
        return
    adata.obs[leiden_column] = pd.Categorical(
        [f"{table_prefix}__{value}" for value in adata.obs[leiden_column].astype(str)]
    )


def _build_gene_source_column(
    merged_adata: "AnnData",
    gene_sources: dict[str, set[str]],
    table_sources: dict[str, set[str]] | None = None,
) -> list[dict[str, str]]:
    merged_adata.var["object_source"] = [
        "|".join(sorted(gene_sources.get(str(gene_name), set())))
        for gene_name in merged_adata.var_names
    ]
    gene_columns = [
        {
            "name": "object_source",
            "datatype": "multitext",
            "delimiter": "|",
        }
    ]
    if table_sources is not None:
        merged_adata.var["table_source"] = [
            "|".join(sorted(table_sources.get(str(gene_name), set())))
            for gene_name in merged_adata.var_names
        ]
        gene_columns.append(
            {
                "name": "table_source",
                "datatype": "multitext",
                "delimiter": "|",
            }
        )
    return gene_columns


def _coerce_region_for_metadata(region: str | list[str] | None) -> str | list[str] | None:
    if isinstance(region, list):
        return [str(value) for value in region]
    if region is None:
        return None
    return str(region)


def _coerce_region_for_column(region: str | list[str] | None) -> str:
    if isinstance(region, list):
        return "|".join(str(value) for value in region)
    if region is None:
        return ""
    return str(region)


def _read_table_key_metadata(adata: "AnnData") -> tuple[str | list[str] | None, str | None, str | None]:
    try:
        from spatialdata.models import get_table_keys

        region, region_key, instance_key = get_table_keys(adata)
        return region, region_key, instance_key
    except Exception:
        spatialdata_attrs = adata.uns.get("spatialdata_attrs", {})
        if isinstance(spatialdata_attrs, dict):
            region = spatialdata_attrs.get("region")
            if isinstance(region, str) or isinstance(region, list):
                return (
                    region,
                    spatialdata_attrs.get("region_key"),
                    spatialdata_attrs.get("instance_key"),
                )
        return None, None, None


def _make_spatial_table_record(
    adata: "AnnData",
    sdata_name: str,
    sdata_path: str,
    table_name: str,
) -> SpatialTableRecord:
    region, region_key, instance_key = _read_table_key_metadata(adata)
    return SpatialTableRecord(
        adata=adata,
        sdata_name=sdata_name,
        sdata_path=sdata_path,
        table_name=table_name,
        region=region,
        region_key=region_key,
        instance_key=instance_key,
        is_spatial=bool(adata.uns.get("mdv", {}).get("is_spatial", False)),
        table_id=f"{sdata_name}/{table_name}",
    )


def _table_provenance_metadata(record: SpatialTableRecord) -> dict[str, object]:
    return {
        "spatialdata_name": record.sdata_name,
        "spatialdata_path": record.sdata_path,
        "table_name": record.table_name,
        "table_id": record.table_id,
        "region": _coerce_region_for_metadata(record.region),
        "region_key": record.region_key,
        "instance_key": record.instance_key,
        "is_spatial": record.is_spatial,
    }


def _apply_table_provenance(record: SpatialTableRecord) -> None:
    adata = record.adata
    adata.obs["spatialdata_path"] = record.sdata_path
    adata.obs["spatialdata_name"] = record.sdata_name
    adata.obs["table_name"] = record.table_name
    adata.obs["spatialdata_table_id"] = record.table_id
    adata.obs["spatialdata_region"] = _coerce_region_for_column(record.region)
    adata.obs["spatialdata_region_key"] = record.region_key or ""
    adata.obs["spatialdata_instance_key"] = record.instance_key or ""
    adata.uns.setdefault("mdv", {})
    adata.uns["mdv"]["table_provenance"] = _table_provenance_metadata(record)


def _region_group_key(record: SpatialTableRecord) -> str:
    if record.region is None:
        return f"nonspatial:{record.table_name}"
    regions = record.region if isinstance(record.region, list) else [record.region]
    region_part = "|".join(sorted(str(region) for region in regions))
    return (
        f"region:{region_part};"
        f"region_key:{record.region_key or ''};"
        f"instance_key:{record.instance_key or ''}"
    )


def _group_base_label(record: SpatialTableRecord, table_handling: str) -> str:
    if table_handling == "per-table":
        return record.table_name
    if table_handling == "by-region" and record.region is not None:
        regions = record.region if isinstance(record.region, list) else [record.region]
        return "_".join(str(region) for region in regions)
    return record.table_name


def _allocate_datasource_name(base_name: str, used_names: set[str]) -> str:
    return _allocate_table_prefix(base_name, used_names)


def _validate_table_handling(table_handling: str) -> None:
    if table_handling not in TABLE_HANDLING_CHOICES:
        raise ValueError(
            f"Unknown table handling policy '{table_handling}'. "
            f"Expected one of: {', '.join(TABLE_HANDLING_CHOICES)}"
        )


def _group_spatial_table_records(
    records: list[SpatialTableRecord],
    args: SpatialDataConversionArgs,
) -> list[SpatialTableGroup]:
    _validate_table_handling(args.table_handling)

    if args.table_handling == "merge":
        return _groups_for_partitions(
            _partition_records(records),
            key="merge",
            label="merge",
            obs_basename=args.obs_datasource_name,
            var_basename=args.var_datasource_name,
            suffix_var_with_obs=False,
            used_names=set(),
        )

    grouped_records: dict[str, list[SpatialTableRecord]] = {}
    group_order: list[str] = []
    for record in records:
        if args.table_handling == "per-table":
            key = f"table:{record.sdata_name}/{record.table_name}"
        else:
            key = _region_group_key(record)
        if key not in grouped_records:
            grouped_records[key] = []
            group_order.append(key)
        grouped_records[key].append(record)

    used_datasource_names: set[str] = set()
    groups: list[SpatialTableGroup] = []
    for key in group_order:
        group_records = grouped_records[key]
        label = _allocate_table_prefix(
            _group_base_label(group_records[0], args.table_handling),
            used_prefixes=set(group.label for group in groups),
        )
        groups.extend(
            _groups_for_partitions(
                _partition_records(group_records),
                key=key,
                label=label,
                obs_basename=label,
                var_basename=args.var_datasource_name,
                suffix_var_with_obs=True,
                used_names=used_datasource_names,
            )
        )

    return groups


def _build_group_gene_source_columns(
    group: SpatialTableGroup,
) -> tuple[list[dict[str, str]], "AnnData"]:
    gene_sources: dict[str, set[str]] = {}
    table_sources: dict[str, set[str]] = {}
    for record in group.records:
        for gene_name in record.adata.var_names:
            gene_key = str(gene_name)
            gene_sources.setdefault(gene_key, set()).add(record.sdata_name)
            table_sources.setdefault(gene_key, set()).add(record.table_id)
    merged_adata = group.records[0].adata if len(group.records) == 1 else _concat_spatial_tables(
        [record.adata for record in group.records]
    )
    return _build_gene_source_column(merged_adata, gene_sources, table_sources), merged_adata


def _attach_table_group_metadata(
    mdv: "MDVProject",
    group: SpatialTableGroup,
    table_handling: str,
) -> None:
    provenance = {
        "table_handling": table_handling,
        "group_key": group.key,
        "group_label": group.label,
        "tables": [_table_provenance_metadata(record) for record in group.records],
    }
    for datasource_name in (group.obs_datasource_name, group.var_datasource_name):
        ds_metadata = mdv.get_datasource_metadata(datasource_name)
        ds_metadata["spatialdata_tables"] = provenance
        mdv.set_datasource_metadata(ds_metadata)

def _convert_spatialdata_to_mdv(args: SpatialDataConversionArgs):
    # imports can be slow, so doing them here rather than at the top of the file
    from mdvtools.conversions import convert_scanpy_to_mdv
    from mdvtools.markdown_utils import create_project_markdown
    from mdvtools.build_info import get_build_info
    from mdvtools.spatial.mermaid import sdata_to_mermaid
    from mdvtools.spatial.project_helpers import (
        build_spatial_regions_metadata,
        create_empty_spatial_mdv_project,
        set_default_spatial_image_view,
    )

    _set_verbose_output(args.verbose)
    
    # Print version banner if build info is available
    build_info = get_build_info()
    if build_info["source"] != "unknown" and build_info["git_commit_hash"]:
        commit_short = build_info["git_commit_hash"][:8]
        date_str = build_info["git_commit_date"] or build_info["build_date"] or "unknown"
        _progress(f"MDV conversion (commit: {commit_short}, date: {date_str})")
    
    if args.link and args.browser_store.enabled:
        # Rewriting a linked store would modify the user's source data.
        raise ValueError(
            f"Browser store rewrites ({args.browser_store.describe()}) apply to the project's "
            "copy of the store and cannot be combined with --link."
        )
    _validate_spatial_url(args)
    check_browser_store_encoders(args.browser_store)
    sdata_paths = _discover_spatialdata_paths(args.spatialdata_path, batch=args.batch)
    single_source_input = _is_single_spatialdata_source(args.spatialdata_path, sdata_paths)
    _validate_table_handling(args.table_handling)

    _progress(
        f"Converting {len(sdata_paths)} SpatialData entr{'y' if len(sdata_paths) == 1 else 'ies'} "
        f"from '{args.spatialdata_path}' to '{args.output_folder}'"
    )
    
    sdata_objects: dict[str, SpatialData] = {}
    table_records: list[SpatialTableRecord] = []
    image_only_regions: dict[str, dict] = {}
    names: set[str] = set()
    used_table_prefixes: set[str] = set()
    table_leiden_labels: list[tuple[AnnData, str, str]] = []
    
    # Process each SpatialData object sequentially
    # Removed ProcessPoolExecutor to avoid pickling issues with lazy zarr arrays in SpatialData objects
    for index, sdata_path in enumerate(sdata_paths, start=1):
        sdata_name = os.path.basename(sdata_path)
        _progress(f"[{index}/{len(sdata_paths)}] Processing {sdata_name}")
        sdata = _try_read_zarr(sdata_path)
        if sdata is None:
            continue
        
        if sdata_name in names:
            raise ValueError(
                f"SpatialData object with name '{sdata_name}' already processed. Please ensure names are unique."
            )
        names.add(sdata_name)
        
        _emit(f"## SpatialData object representation:\n\n```\n{sdata}\n```\n", verbose_only=True)
        _emit(f"## Mermaid diagram:\n\n{sdata_to_mermaid(sdata)}\n", verbose_only=True)
        
        # Process tables and modify them in-place
        # These modifications will be:
        # - Included in the merged AnnData object (always)
        # - Written to the copied SpatialData objects (when args.link is False)
        # - NOT written to original files (when args.link is True, files are symlinked)
        for table_name, adata in sdata.tables.items():
            _resolve_regions_for_table(sdata, table_name, sdata_name, args)
            _ensure_unique_var_names(adata, table_name, sdata_name)
            if args.compute_x_umap:
                table_prefix = _allocate_table_prefix(table_name, used_prefixes=used_table_prefixes)
                _progress(
                    f"Computing per-table X UMAP/Leiden for '{table_name}' "
                    "into shared X_umap/leiden columns"
                )
                leiden_column = _compute_table_x_umap_and_leiden(
                    adata,
                    leiden_resolution=args.leiden_resolution,
                )
                table_leiden_labels.append((adata, table_prefix, leiden_column))
            record = _make_spatial_table_record(
                adata=adata,
                sdata_name=sdata_name,
                sdata_path=sdata_path,
                table_name=table_name,
            )
            _apply_table_provenance(record)
            table_records.append(record)
        
        # Store the (potentially modified) SpatialData object
        sdata_objects[sdata_name] = sdata

    if len(table_records) == 0:
        for sdata_name, sdata in sdata_objects.items():
            image_only_regions.update(_resolve_image_only_regions(sdata, sdata_name))
        if not image_only_regions:
            raise ValueError("No tables or image-backed regions found in any SpatialData objects.")
        _emit("INFO: No tables found. Creating an image-only project with empty datasources.")
        _progress("Writing MDV project")
        mdv = _call_with_optional_stdout_suppressed(
            create_empty_spatial_mdv_project,
            args.output_folder,
            delete_existing=not args.preserve_existing,
            region_field=REGION_FIELD,
            obs_datasource_name=args.obs_datasource_name,
            var_datasource_name=args.var_datasource_name,
        )
        converted_adatas: list[AnnData] = []
        primary_obs_datasource_name = args.obs_datasource_name
        primary_var_datasource_name = args.var_datasource_name
        primary_adata = None
        spatial_groups: list[SpatialTableGroup] = []
        has_spatial_tables = False
    else:
        # Check if we have at least one spatial table - maybe this is unnecessary noise?
        spatial_tables = [record for record in table_records if record.is_spatial]

        has_spatial_tables = len(spatial_tables) != 0

        if not has_spatial_tables:
            _emit(
                "INFO: No spatial tables found. Creating a merged project without spatial metadata or a default image view."
            )
        elif not any(record.adata.uns.get("mdv", {}).get("regions", {}) for record in table_records):
            raise ValueError("Spatial tables found but no regions could be resolved - this indicates a problem with the data")

        table_groups = _group_spatial_table_records(table_records, args)
        spatial_groups = [group for group in table_groups if group.regions]
        _progress(
            f"Writing {len(table_groups)} table group{'s' if len(table_groups) != 1 else ''} "
            f"using '{args.table_handling}' table handling"
        )

        mdv = None
        converted_adatas = []
        primary_obs_datasource_name = table_groups[0].obs_datasource_name
        primary_var_datasource_name = table_groups[0].var_datasource_name
        primary_adata = None
        leiden_prefixes_by_adata = {
            id(adata): (table_prefix, leiden_column)
            for adata, table_prefix, leiden_column in table_leiden_labels
        }

        for group_index, group in enumerate(table_groups):
            if args.compute_x_umap and len(group.records) > 1:
                for record in group.records:
                    leiden_prefix = leiden_prefixes_by_adata.get(id(record.adata))
                    if leiden_prefix is not None:
                        table_prefix, leiden_column = leiden_prefix
                        _prefix_table_leiden_categories(
                            record.adata,
                            table_prefix,
                            leiden_column=leiden_column,
                        )

            if len(group.records) == 1:
                _progress(
                    f"Writing table '{group.records[0].table_id}' "
                    f"to datasource '{group.obs_datasource_name}'"
                )
            else:
                _progress(
                    f"Merging {len(group.records)} table(s) into datasource "
                    f"'{group.obs_datasource_name}' with outer gene union"
                )
            gene_columns, group_adata = _build_group_gene_source_columns(group)
            converted_adatas.append(group_adata)
            if primary_adata is None:
                primary_adata = group_adata
            mdv = _call_with_optional_stdout_suppressed(
                convert_scanpy_to_mdv,
                args.output_folder,
                group_adata,
                delete_existing=(group_index == 0 and not args.preserve_existing),
                obs_datasource_name=group.obs_datasource_name,
                var_datasource_name=group.var_datasource_name,
                link_name_column=args.link_name_column,
                gene_columns=gene_columns,
                compute_x_umap=False,
                leiden_resolution=args.leiden_resolution,
            )
            _attach_table_group_metadata(mdv, group, args.table_handling)

            if group.regions:
                if args.spatial_url is not None:
                    _set_region_spatial_urls(group.regions, args.spatial_url)
                obs_md = mdv.get_datasource_metadata(group.obs_datasource_name)
                obs_md["regions"] = build_spatial_regions_metadata(
                    group.regions,
                    REGION_FIELD,
                    scale=_consume_region_scales(group.regions),
                )
                mdv.set_datasource_metadata(obs_md)

        if mdv is None:
            raise ValueError("No table groups were produced from SpatialData tables.")
    if args.link:
        if single_source_input:
            os.makedirs(os.path.join(mdv.dir, "spatial"), exist_ok=True)
            link_target = os.path.join(mdv.dir, "spatial", os.path.basename(sdata_paths[0]))
        else:
            link_target = os.path.join(mdv.dir, "spatial")
        if os.path.lexists(link_target):
            raise FileExistsError(
                f"Cannot create symlink at '{link_target}' because the path already exists."
            )
        _progress(f"Linking spatial inputs into '{link_target}'")
        _emit(
            "NOTE: Original SpatialData files are not modified. Table modifications exist only in the merged MDV project.",
            verbose_only=True,
        )
        os.symlink(
            os.path.abspath(args.spatialdata_path if not single_source_input else sdata_paths[0]),
            link_target,
            target_is_directory=True,
        )
    elif args.spatial_url is not None:
        _progress(f"Not copying the spatial input: the project reads it from '{args.spatial_url}'")
        _emit(
            "NOTE: The original SpatialData store is not modified. Table modifications exist only in the merged MDV project.",
            verbose_only=True,
        )
    else:
        _progress(f"Copying spatial inputs into '{mdv.dir}/spatial'")
        _emit(
            "NOTE: SpatialData objects are written with modified tables (added obs columns and uns metadata).",
            verbose_only=True,
        )
        if args.compute_x_umap:
            _materialize_computed_spatial_table_columns(table_records)
        os.makedirs(
            f"{mdv.dir}/spatial", exist_ok=True
        )  # pretty sure sdata.write will do this anyway
        for sdata_path, sdata in sdata_objects.items():
            sdata_name = os.path.basename(sdata_path)
            # pay attention to format specifier here?
            write_spatialdata_store(
                sdata,
                os.path.join(mdv.dir, "spatial", sdata_name),
                args.browser_store,
                _progress,
            )
    # move contents of temp_folder to output_folder/spatial
    # nb would probably rather avoid non spatialdata in spatial folder, 
    # especially if linking (should avoid side-effects in linked folder)
    if args.output_geojson:
        import shutil
        dest_dir = os.path.join(mdv.dir, "images")
        os.makedirs(dest_dir, exist_ok=True)
        geojson_files = [f for f in os.listdir(args.temp_folder) if f.endswith(".geo.json")]
        _progress(f"Writing {len(geojson_files)} GeoJSON file{'s' if len(geojson_files) != 1 else ''}")
        for f in geojson_files:
            shutil.move(os.path.join(args.temp_folder, f), os.path.join(dest_dir, f))

    mdv.set_editable()

    # these methods won't do what we actually want... this should be addressed.
    # mdv.set_region_data("cells", all_regions,
    #                     region_field="coordinate_system",
    #                     default_color="x", # todo: figure out a better way to determine this.
    #                     position_fields=["x", "y"])
    #
    # mdv.add_viv_viewer("cells", [])
    # viv_data = {
    #     "path": f"spatial/{sdata_path}/images/{main_image}",
    # }
    # mdv.add_viv_images("cells", viv_data, link_images=False)

    if image_only_regions:
        if args.spatial_url is not None:
            _set_region_spatial_urls(image_only_regions, args.spatial_url)
        obs_md = mdv.get_datasource_metadata(primary_obs_datasource_name)
        obs_md["regions"] = build_spatial_regions_metadata(
            image_only_regions,
            REGION_FIELD,
            scale=_consume_region_scales(image_only_regions),
        )
        mdv.set_datasource_metadata(obs_md)

    if image_only_regions:
        set_default_spatial_image_view(
            mdv,
            os.path.join(os.path.dirname(__file__), "spatial_view_template.json"),
            args.density,
            _emit,
            obs_datasource_name=primary_obs_datasource_name,
            var_datasource_name=primary_var_datasource_name,
        )
    else:
        for spatial_group_index, spatial_group in enumerate(spatial_groups):
            set_default_spatial_image_view(
                mdv,
                os.path.join(os.path.dirname(__file__), "spatial_view_template.json"),
                args.density,
                _emit,
                obs_datasource_name=spatial_group.obs_datasource_name,
                var_datasource_name=spatial_group.var_datasource_name,
                view_name="default" if spatial_group_index == 0 else f"spatial {spatial_group.obs_datasource_name}",
                make_default=spatial_group_index == 0,
            )
    if converted_adatas:
        for group_adata in converted_adatas:
            _emit(f"## Converted AnnData object representation:\n\n```\n{group_adata}\n```\n", verbose_only=True)
    _emit(f"## Project markdown:\n\n{create_project_markdown(mdv, False)}\n\n---", verbose_only=True)
    readme_args = SpatialDataConversionArgs(
        spatialdata_path=args.spatialdata_path,
        output_folder=args.output_folder,
        temp_folder=args.temp_folder,
        batch=args.batch,
        preserve_existing=args.preserve_existing,
        output_geojson=args.output_geojson,
        serve=args.serve,
        link=args.link,
        density=args.density,
        point_transform=args.point_transform,
        verbose=args.verbose,
        obs_datasource_name=primary_obs_datasource_name,
        var_datasource_name=primary_var_datasource_name,
        link_name_column=args.link_name_column,
        compute_x_umap=args.compute_x_umap,
        leiden_resolution=args.leiden_resolution,
        table_handling=args.table_handling,
        browser_store=args.browser_store,
        spatial_url=args.spatial_url,
    )
    add_readme_to_project(mdv, primary_adata, readme_args)
    return mdv


def convert_spatialdata_to_mdv(args: SpatialDataConversionArgs):
    """
    Convert all SpatialData objects in a folder to MDV format.
    
    Args:
        spatialdata_path: Path to the folder containing the SpatialData objects
        output_folder: Path to the output folder for the MDV project
        preserve_existing: Whether to preserve existing project data in output folder
        serve: Whether to serve the project after conversion
    
    Returns:
        MDVProject: The MDV project object
    
    Raises:
        ValueError: If the SpatialData objects cannot be found or the project cannot be created
        Exception: For other unexpected errors during conversion
    
    Note on modifications:
        This function modifies the AnnData tables in-place by adding:
        - obs columns: "spatialdata_path", "spatialdata_name", "table_name",
          "spatialdata_table_id", "spatialdata_region",
          "spatialdata_region_key", "spatialdata_instance_key", "x", "y",
          "spatial_region"
        - uns["mdv"] metadata: regions, point_transform, is_spatial
        
        When args.link is True:
            - Original SpatialData files are NOT modified (symlinked)
            - Table modifications exist only in the merged AnnData object written to MDV
        
        When args.spatial_url is set:
            - SpatialData objects are neither copied nor linked; each region's
              spatial.url says where the viewer loads its store from
            - Table modifications exist only in the merged AnnData object written to MDV
        
        When args.link is False and args.spatial_url is not set:
            - SpatialData objects are copied and written with modified tables
            - The written SpatialData objects contain the modified tables
            - With compute_x_umap, copied tables also contain materialized
              X_umap_1/X_umap_2 obs columns and mdv materialization metadata
    """
    with operation("mdv.convert_spatialdata"):
        mdv = _convert_spatialdata_to_mdv(args)
    if args.serve:
        _progress(f"Serving project at {args.output_folder}")
        serve_project(mdv)
    else:
        _progress(f"Project saved to {args.output_folder}")

    return mdv
if __name__ == "__main__":
    # take an array of spatialdata objects from a folder and convert them to mdv.
    parser = argparse.ArgumentParser(description="Convert SpatialData to MDV format")
    parser.add_argument(
        "spatialdata_path",
        type=str,
        help="Path to a SpatialData store, or with --batch a directory containing multiple SpatialData stores",
    )
    parser.add_argument("output_folder", type=str, help="Output folder for MDV project")
    parser.add_argument("--batch", action="store_true", help="Convert all child SpatialData stores in the given directory")
    parser.add_argument("--link", action="store_true", help="Symlink the original SpatialData inputs into the project instead of copying them")
    parser.add_argument("--preserve-existing", action="store_true", help="Preserve existing project data in the output folder instead of recreating it")
    parser.add_argument(
        "--output_geojson",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Write transformed GeoJSON region files into the project images directory",
    )
    parser.add_argument("--density", action="store_true", help="Include density fields for gene expression in the default spatial view")
    parser.add_argument("--serve", action="store_true", help="Serve the generated project after conversion")
    parser.add_argument("--obs-datasource-name", default="cells", help="Datasource name for observations")
    parser.add_argument("--var-datasource-name", default="genes", help="Datasource name for variables")
    parser.add_argument("--link-name-column", default=None, help="Variable datasource column used as the rows_as_columns name_column")
    parser.add_argument(
        "--compute-x-umap",
        action="store_true",
        help=(
            "Compute neighbors, UMAP, and Leiden clusters separately for each source table "
            "from that table's adata.X before merge. These per-table helper embeddings are "
            "not globally comparable across tables."
        ),
    )
    parser.add_argument("--leiden-resolution", type=float, default=1.0, help="Leiden resolution used with --compute-x-umap")
    parser.add_argument(
        "--table-handling",
        type=str,
        default=DEFAULT_TABLE_HANDLING,
        choices=list(TABLE_HANDLING_CHOICES),
        help=(
            "How SpatialData tables become MDV datasource pairs: "
            "'merge' keeps the legacy single outer concat, "
            "'by-region' merges compatible tables by annotated region/keys, "
            "and 'per-table' writes one datasource pair per source table."
        ),
    )
    parser.add_argument("--verbose", action="store_true", help="Show detailed per-dataset conversion output, transform decisions, and merged summaries")
    parser.add_argument(
        "--point-transform",
        type=str,
        default=DEFAULT_POINT_TRANSFORM,
        choices=list(POINT_TRANSFORM_CHOICES),
        help=(
            "Strategy for transforming point coordinates in tables to image coordinates. "
            "Options: 'image' (use annotated element to image transform), "
            "'auto' (detect Xenium and use shape-based transform, else fallback to 'image'), "
            "'xenium' (explicitly treat as Xenium, error if not found), "
            "'identity' (no transform, copy coordinates directly), "
            "'annotated-element' (use transformation from annotated element itself)."
        )
    )
    args = parser.parse_args()
    import tempfile
    with tempfile.TemporaryDirectory() as temp_folder:
        args.temp_folder = temp_folder
        convert_spatialdata_to_mdv(args) # type: ignore argparse->SpatialDataConversionArgs
        
